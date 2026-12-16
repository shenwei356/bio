package fai

import (
	"bufio"
	"bytes"
	"crypto/sha256"
	"encoding/binary"
	"errors"
	"fmt"
	"hash/crc32"
	"io"
	"iter"
	"math"
	"os"
	"sort"
	"strings"
	"sync"

	"github.com/shenwei356/bgzip"
)

// Version 1 stores sorted little-endian rows followed by a sparse directory.
// Each directory entry bounds one page by its last hash and covers it by CRC.
const (
	magicFASTA = "FAI\x01" // versioned file signatures
	magicFASTQ = "FQI\x01"
	CompactExt = ".fai.bin" // shared filename suffix
	headerSize = 32         // magic, encoding, source size, source mtime, row count
	rowSize    = 20         // ID hash, byte or virtual offset, uncompressed record length
	pageRows   = 204        // A full page occupies 4080 bytes.
	dirSize    = 12         // last hash and CRC-32 per page
	runRows    = 1 << 20    // at most 24 MiB of rows per in-memory sort
)

// idHash uses a stable digest across Go versions and machine architectures.
// Matching hashes are only candidates. The read ID is checked in the input.
func idHash(id string) uint64 {
	digest := sha256.Sum256([]byte(id))
	return binary.LittleEndian.Uint64(digest[:8])
}

// compactRow points to a complete record, including the header and line breaks.
type compactRow struct {
	hash   uint64
	pos    uint64
	length uint32
}

// appendTo encodes the row without Go struct padding.
func (r compactRow) appendTo(p []byte) []byte {
	p = binary.LittleEndian.AppendUint64(p, r.hash)
	p = binary.LittleEndian.AppendUint64(p, r.pos)
	return binary.LittleEndian.AppendUint32(p, r.length)
}

// decodeRow decodes one complete on-disk row.
func decodeRow(p []byte) compactRow {
	return compactRow{binary.LittleEndian.Uint64(p), binary.LittleEndian.Uint64(p[8:]), binary.LittleEndian.Uint32(p[16:])}
}

// sourceHeader binds the offsets to the original file and encoding.
func sourceHeader(magic string, info os.FileInfo, compressed bool) []byte {
	h := make([]byte, headerSize)
	copy(h, magic)
	if compressed {
		h[4] = 1
	}
	binary.LittleEndian.PutUint64(h[8:], uint64(info.Size()))
	binary.LittleEndian.PutUint64(h[16:], uint64(info.ModTime().UnixNano()))
	return h
}

// createCompact builds an externally sorted index using the selected record grammar.
func createCompact(fileSeq, fileIndex string, format Format, limit int) error {
	if !strings.HasSuffix(fileIndex, CompactExt) {
		return errors.New("a compact sequence index must use the .fai.bin extension")
	}
	f, compressed, err := openFile(fileSeq)
	if err != nil {
		return err
	}
	defer f.Close()
	if err := checkOutput(f, fileIndex, false); err != nil {
		return err
	}
	info, err := f.Stat()
	if err != nil {
		return err
	}
	return writeIndex(fileIndex, 0600, func(out io.Writer) error {
		s := rowSorter{dir: indexDir(fileIndex), limit: limit}
		defer s.close()
		emit := func(r Entry, pos uint64, size int64) error { return s.add(r.Name, pos, size) }
		if err := scanRecords(f, compressed, nil, format, nil, emit); err != nil {
			return err
		}
		after, err := f.Stat()
		if err != nil {
			return err
		}
		if info.Size() != after.Size() || !info.ModTime().Equal(after.ModTime()) {
			return fmt.Errorf("%s changed while building the index", fileSeq)
		}
		header := sourceHeader(format.magic(), info, compressed)
		binary.LittleEndian.PutUint64(header[24:], s.count)
		return s.writeIndex(out, header)
	})
}

// writeIndex appends page boundaries and checksums without seeking back.
func (s *rowSorter) writeIndex(out io.Writer, header []byte) error {
	w := bufio.NewWriterSize(out, 256<<10)
	if _, err := w.Write(header); err != nil {
		return err
	}
	var directory []byte
	page := make([]byte, 0, pageRows*rowSize)
	var last uint64
	flush := func() error {
		directory = binary.LittleEndian.AppendUint64(directory, last)
		directory = binary.LittleEndian.AppendUint32(directory, crc32.ChecksumIEEE(page))
		_, err := w.Write(page)
		page = page[:0]
		return err
	}
	err := s.merge(func(row compactRow) error {
		page = row.appendTo(page)
		last = row.hash
		if len(page) == cap(page) {
			return flush()
		}
		return nil
	})
	if err != nil {
		return err
	}
	if len(page) != 0 {
		if err := flush(); err != nil {
			return err
		}
	}
	checksum := crc32.Update(crc32.ChecksumIEEE(header), crc32.IEEETable, directory)
	if _, err := w.Write(binary.LittleEndian.AppendUint32(directory, checksum)); err != nil {
		return err
	}
	return w.Flush()
}

// compactIndex retains only the sparse directory. Each query reads the
// relevant page from disk, including neighbors for equal hashes if needed.
type compactIndex struct {
	file      *os.File
	count     int64
	directory []byte
}

// openCompact binds an index to a source without loading or creating a GZI.
func openCompact(path, indexPath, magic string) (*source, error) {
	src, err := newSource(path, false, true)
	if err != nil {
		return nil, err
	}
	info, err := src.file.Stat()
	if err == nil {
		var index *os.File
		index, err = os.Open(indexPath)
		if err == nil {
			src.compact, err = loadCompact(index, magic, info, src.bgzf != nil)
			if err != nil {
				index.Close()
			}
		}
	}
	if err != nil {
		src.Close()
		return nil, fmt.Errorf("open %s: %w", indexPath, err)
	}
	return src, nil
}

// loadCompact validates the header and directory before serving queries.
func loadCompact(index *os.File, magic string, source os.FileInfo, compressed bool) (*compactIndex, error) {
	info, err := index.Stat()
	if err != nil {
		return nil, err
	}
	var h [headerSize]byte
	if _, err := index.ReadAt(h[:], 0); err != nil {
		return nil, err
	}
	if string(h[:4]) != magic {
		return nil, errors.New("wrong compact index type or version")
	}
	expected := sourceHeader(magic, source, compressed)
	if !bytes.Equal(h[4:8], expected[4:8]) {
		return nil, errors.New("source compression does not match the compact index")
	}
	if stored := binary.LittleEndian.Uint64(h[8:]); stored != uint64(source.Size()) {
		return nil, fmt.Errorf("source file size changed from %d to %d bytes", stored, source.Size())
	}
	n := int64(binary.LittleEndian.Uint64(h[24:]))
	if n < 0 || n > info.Size()/rowSize {
		return nil, errors.New("invalid compact sequence index row count")
	}
	size := (n+pageRows-1)/pageRows*dirSize + 4
	if size > math.MaxInt || info.Size()-headerSize-n*rowSize != size {
		return nil, errors.New("invalid compact sequence index size")
	}
	d := make([]byte, size)
	if _, err := index.ReadAt(d, headerSize+n*rowSize); err != nil {
		return nil, err
	}
	dir := d[:len(d)-4]
	if crc32.Update(crc32.ChecksumIEEE(h[:]), crc32.IEEETable, dir) != binary.LittleEndian.Uint32(d[len(dir):]) {
		return nil, errors.New("invalid compact sequence index header or directory checksum")
	}
	// Copies can lose timestamp precision. Trust the stored time only after checking the CRC.
	if !bytes.Equal(h[16:24], expected[16:24]) {
		fmt.Fprintf(os.Stderr, "[fai warning] %s: source modification time changed but file size matches. Using the index. Rebuild if the content changed.\n", index.Name())
	}
	return &compactIndex{index, n, dir}, nil
}

// Only the page scratch space is shared. Returned records own their bytes.
var compactPages = sync.Pool{New: func() any { return new([pageRows * rowSize]byte) }}

// candidates yields independently owned records with the requested hash.
// Equal hashes can span pages. Stop immediately when the caller has enough.
func (f *source) candidates(hash uint64) iter.Seq2[[]byte, error] {
	return func(yield func([]byte, error) bool) {
		idx := f.compact
		pages := len(idx.directory) / dirSize
		i := sort.Search(pages, func(i int) bool {
			return binary.LittleEndian.Uint64(idx.directory[i*dirSize:]) >= hash
		})
		if i == pages {
			return
		}
		buf := compactPages.Get().(*[pageRows * rowSize]byte)
		defer compactPages.Put(buf)
		for ; i < pages; i++ {
			first := int64(i) * pageRows
			page := buf[:min(pageRows, idx.count-first)*rowSize]
			if _, err := idx.file.ReadAt(page, headerSize+first*rowSize); err != nil {
				yield(nil, err)
				return
			}
			meta := idx.directory[i*dirSize:]
			if crc32.ChecksumIEEE(page) != binary.LittleEndian.Uint32(meta[8:]) {
				yield(nil, fmt.Errorf("invalid compact sequence index checksum on page %d", i))
				return
			}
			j := sort.Search(len(page)/rowSize, func(j int) bool {
				return binary.LittleEndian.Uint64(page[j*rowSize:]) >= hash
			})
			for ; j < len(page)/rowSize; j++ {
				row := decodeRow(page[j*rowSize:])
				if row.hash != hash {
					return
				}
				data, err := f.readRecord(row)
				if !yield(data, err) || err != nil {
					return
				}
			}
		}
	}
}

// readRecord reads exactly one complete record including its header.
func (f *source) readRecord(row compactRow) ([]byte, error) {
	length := uint64(row.length)
	if length == 0 || length > math.MaxInt ||
		(f.bgzf == nil && (row.pos >= uint64(f.Limit) || length > uint64(f.Limit)-row.pos)) ||
		(f.bgzf != nil && row.pos>>16 >= uint64(f.Limit)) {
		return nil, errors.New("invalid compact sequence index record extent")
	}
	data := make([]byte, length)
	var err error
	if f.bgzf != nil {
		_, err = f.bgzf.ReadAtVirtual(data, bgzip.VirtualOffset(row.pos))
	} else {
		_, err = f.Reader.ReadAt(data, int64(row.pos))
	}
	if err != nil {
		return nil, err
	}
	return data, nil
}
