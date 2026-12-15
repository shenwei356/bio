package fqi

import (
	"errors"
	"fmt"
	"io"
	"os"
	"path/filepath"
	"runtime"

	"github.com/shenwei356/bgzip"
)

// openFASTQ detects gzip by content. The BGZF decoder checks the block headers.
func openFASTQ(path string) (*os.File, bool, error) {
	info, err := os.Stat(path)
	if err != nil {
		return nil, false, err
	}
	if !info.Mode().IsRegular() {
		return nil, false, fmt.Errorf("expected a regular FASTQ file: %s", path)
	}
	f, err := os.Open(path)
	if err != nil {
		return nil, false, err
	}
	var magic [4]byte
	n, err := f.ReadAt(magic[:], 0)
	if err != nil && err != io.EOF {
		f.Close()
		return nil, false, err
	}
	gzip := magic[0] == 0x1f && magic[1] == 0x8b
	if gzip && (n < 4 || magic[3]&4 == 0) { // BGZF requires the gzip FEXTRA flag.
		f.Close()
		return nil, false, fmt.Errorf("%s: random access requires BGZF, please recompress with bgzip", path)
	}
	return f, gzip, nil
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
			return fmt.Errorf("FASTQ and BGZF index paths coincide: %s", path)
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
	tmp, err := os.CreateTemp(indexDir(path), ".fqi-*")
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

// scanBGZF collects .gzi entries while indexing the decoded FASTQ in one pass.
func (b *builder) scanBGZF(f *os.File) error {
	r, err := bgzip.NewReader(f, runtime.GOMAXPROCS(0))
	if err != nil {
		return err
	}
	defer r.Close()
	_, err = r.WriteTo(&blockWriter{reader: r, builder: b})
	return err
}

// blockWriter observes each decoded block before WriteTo advances the cursor.
type blockWriter struct {
	reader  *bgzip.Reader
	builder *builder
	offset  uint64 // uncompressed start of the next block
}

// Write records the actual block address, skipping empty members and the
// implicit first entry. A partial FASTQ line can span any number of blocks.
func (w *blockWriter) Write(p []byte) (int, error) {
	vo := uint64(w.reader.Tell())
	if w.builder.emit == nil && w.offset > 0 && uint16(vo) == 0 {
		idx := &w.builder.gzi
		idx.Entries = append(idx.Entries, bgzip.Entry{Compressed: vo >> 16, Uncompressed: w.offset})
	}
	w.offset += uint64(len(p))
	return w.builder.writeChunk(p, vo)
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
	sidecar, err := os.Open(f.Name() + ".gzi")
	if errors.Is(err, os.ErrNotExist) {
		idx, err := bgzip.BuildIndexWithThreads(f, runtime.GOMAXPROCS(0))
		if err != nil {
			return nil, err
		}
		return idx, writeGZI(f.Name(), idx)
	}
	if err != nil {
		return nil, err
	}
	defer sidecar.Close()
	return bgzip.ReadIndex(sidecar)
}
