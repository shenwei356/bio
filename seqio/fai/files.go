package fai

import (
	"crypto/rand"
	"encoding/binary"
	"errors"
	"fmt"
	"io"
	"os"
	"path/filepath"
	"runtime"

	"github.com/shenwei356/bgzip"
)

// openFile detects gzip by content. The BGZF decoder checks the block headers.
func openFile(path string) (*os.File, bool, error) {
	info, err := os.Stat(path)
	if err != nil {
		return nil, false, err
	}
	if !info.Mode().IsRegular() {
		return nil, false, fmt.Errorf("expected a regular sequence file: %s", path)
	}
	f, err := os.Open(path)
	if err != nil {
		return nil, false, err
	}
	bgzf, gzip, err := detect(f)
	if err == nil && gzip && !bgzf {
		err = fmt.Errorf("%s: ordinary gzip not supported for random access; recompress with bgzip (BGZF)", path)
	}
	if err != nil {
		f.Close()
		return nil, false, err
	}
	return f, bgzf, nil
}

// ProbeCompression identifies BGZF by its BC extra subfield, independently of filename.
func ProbeCompression(path string) (bgzf, gzip bool, err error) {
	info, err := os.Stat(path)
	if err != nil || !info.Mode().IsRegular() {
		return false, false, err
	}
	f, err := os.Open(path)
	if err != nil {
		return false, false, err
	}
	defer f.Close()
	return detect(f)
}

func detect(f *os.File) (bool, bool, error) {
	var h [12]byte
	n, err := f.ReadAt(h[:], 0)
	if err != nil && err != io.EOF {
		return false, false, err
	}
	if h[0] != 31 || h[1] != 139 {
		return false, false, nil
	}
	if n < 12 || h[2] != 8 || h[3]&4 == 0 {
		return false, true, nil
	}
	extra := make([]byte, binary.LittleEndian.Uint16(h[10:]))
	if _, err := f.ReadAt(extra, 12); err != nil {
		return false, true, err
	}
	for len(extra) >= 4 {
		n := int(binary.LittleEndian.Uint16(extra[2:])) + 4
		if n > len(extra) {
			break
		}
		if extra[0] == 'B' && extra[1] == 'C' && n == 6 {
			return true, true, nil
		}
		extra = extra[n:]
	}
	return false, true, nil
}

// indexDir preserves symlink/.. components so validation, temporary files
// and the final rename all address the same directory.
func indexDir(path string) string {
	dir, _ := filepath.Split(path)
	if dir == "" {
		return "."
	}
	return dir
}

// checkOutput rejects input aliases, special files and colliding sidecar paths
// before creating either temporary file.
func checkOutput(f *os.File, fileFai string, compressed bool) error {
	input, err := f.Stat()
	if err != nil {
		return err
	}
	paths := []string{fileFai}
	if compressed {
		paths = append(paths, f.Name()+".gzi")
	}
	var firstDir os.FileInfo
	for i, path := range paths {
		dir, err := os.Stat(indexDir(path))
		if err != nil {
			return err
		}
		if !dir.IsDir() || filepath.Base(path) == "." || filepath.Base(path) == ".." {
			return fmt.Errorf("invalid index path: %s", path)
		}
		if i == 0 {
			firstDir = dir
		} else if filepath.Base(fileFai) == filepath.Base(path) && os.SameFile(firstDir, dir) {
			return fmt.Errorf("sequence and BGZF index paths coincide: %s", path)
		}
		info, err := os.Lstat(path)
		if errors.Is(err, os.ErrNotExist) {
			continue
		}
		if err != nil {
			return err
		}
		if !info.Mode().IsRegular() || os.SameFile(input, info) {
			return fmt.Errorf("unsafe index path: %s", path)
		}
	}
	return nil
}

// writeIndex keeps any existing index intact on parse, write or close errors.
func writeIndex(path string, write func(io.Writer) error) error {
	// Match os.Create for new indexes. The OS applies the caller's umask.
	perm := os.FileMode(0666)
	dir, _ := filepath.Split(path)
	// Never grant broader permissions when replacing an existing index.
	if old, err := os.Stat(path); err == nil {
		perm &= old.Mode().Perm()
	}
	tmp, err := os.OpenFile(dir+".fastidx-"+rand.Text(), os.O_WRONLY|os.O_CREATE|os.O_EXCL, perm)
	if err != nil {
		return err
	}
	defer os.Remove(tmp.Name())
	err = write(tmp)
	if err = errors.Join(err, tmp.Close()); err != nil {
		return err
	}
	return os.Rename(tmp.Name(), path)
}

// scan streams plain chunks or decoded blocks and optionally collects a GZI.
func scan(f *os.File, compressed bool, gzi *bgzip.Index, chunk func([]byte, uint64) (int, error)) error {
	w := blockWriter{gzi: gzi, chunk: chunk}
	if !compressed {
		_, err := io.Copy(&w, f)
		return err
	}
	r, err := bgzip.NewReader(f, runtime.GOMAXPROCS(0))
	if err != nil {
		return err
	}
	defer r.Close()
	w.reader = r
	_, err = r.WriteTo(&w)
	return err
}

// blockWriter observes a block before the BGZF cursor advances.
type blockWriter struct {
	reader *bgzip.Reader
	gzi    *bgzip.Index
	offset uint64 // uncompressed position
	chunk  func([]byte, uint64) (int, error)
}

// Write reports a physical or virtual position at the beginning of p.
func (w *blockWriter) Write(p []byte) (int, error) {
	pos := w.offset
	if w.reader != nil {
		pos = uint64(w.reader.Tell())
		if w.gzi != nil && w.offset > 0 && uint16(pos) == 0 {
			w.gzi.Entries = append(w.gzi.Entries, bgzip.Entry{Compressed: pos >> 16, Uncompressed: w.offset})
		}
	}
	w.offset += uint64(len(p))
	return w.chunk(p, pos)
}

// writeGZI publishes an HTSlib block index alongside the compressed input.
func writeGZI(path string, idx *bgzip.Index) error {
	return writeIndex(path+".gzi", func(w io.Writer) error {
		_, err := idx.WriteTo(w)
		return err
	})
}

// loadGZI also supports a pre-existing .fai with a missing .gzi.
func loadGZI(f *os.File) (*bgzip.Index, error) {
	path := f.Name() + ".gzi"
	// Only rebuild an absent directory entry. Opening a dangling symlink
	// also returns ENOENT, but rebuilding would replace the link itself.
	if _, err := os.Lstat(path); errors.Is(err, os.ErrNotExist) {
		idx, err := bgzip.BuildIndexWithThreads(f, runtime.GOMAXPROCS(0))
		if err != nil {
			return nil, err
		}
		return idx, writeGZI(f.Name(), idx)
	} else if err != nil {
		return nil, err
	}
	sidecar, err := os.Open(path)
	if err != nil {
		return nil, err
	}
	defer sidecar.Close()
	return bgzip.ReadIndex(sidecar)
}
