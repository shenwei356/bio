package fqi

import (
	"bufio"
	"crypto/sha256"
	"encoding/binary"
	"errors"
	"fmt"
	"hash/crc32"
	"io"
	"math"
	"os"
	"path/filepath"
	"runtime"
	"sort"

	"github.com/shenwei356/bgzip"
)

// Version 1 stores sorted little-endian rows followed by a sparse directory.
// Each directory entry bounds one page by its last hash and covers it by CRC.
const (
	compactMagic = "FQI\x01"
	headerSize   = 32      // magic, encoding, source size, source mtime, row count
	rowSize      = 20      // ID hash, byte or virtual offset, uncompressed record length
	pageRows     = 204     // A full page occupies 4080 bytes.
	dirSize      = 12      // last hash and CRC-32 per page
	runRows      = 1 << 20 // at most 24 MiB of rows per in-memory sort
)

// idHash uses a stable digest across Go versions and machine architectures.
// Matching hashes are only candidates. The read ID is checked in the FASTQ.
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
func sourceHeader(info os.FileInfo, compressed bool) []byte {
	h := make([]byte, headerSize)
	copy(h, compactMagic)
	if compressed {
		h[4] = 1
	}
	binary.LittleEndian.PutUint64(h[8:], uint64(info.Size()))
	binary.LittleEndian.PutUint64(h[16:], uint64(info.ModTime().UnixNano()))
	return h
}

// CreateCompact builds a disk-based .fqi keyed by the first word of the
// FASTQ header. It needs no .gzi. Rebuild after editing or recompressing.
func CreateCompact(fileSeq, fileFqi string) error {
	return createCompact(fileSeq, fileFqi, runRows)
}

// createCompact limits sorting memory independently of the number of IDs.
func createCompact(fileSeq, fileFqi string, limit int) error {
	if filepath.Ext(fileFqi) != ".fqi" {
		return errors.New("a compact FASTQ index must use the .fqi extension")
	}
	f, compressed, err := openFASTQ(fileSeq)
	if err != nil {
		return err
	}
	defer f.Close()
	if err := checkOutput(f, fileFqi, false); err != nil {
		return err
	}
	info, err := f.Stat()
	if err != nil {
		return err
	}
	return writeIndex(fileFqi, func(out io.Writer) error {
		s := rowSorter{dir: indexDir(fileFqi), limit: limit}
		defer s.close()
		b := builder{emit: s.add}
		if err := b.scan(f, compressed); err != nil {
			return err
		}
		after, err := f.Stat()
		if err != nil {
			return err
		}
		if info.Size() != after.Size() || !info.ModTime().Equal(after.ModTime()) {
			return fmt.Errorf("%s changed while building the index", fileSeq)
		}
		header := sourceHeader(info, compressed)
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

// openCompact opens both files without building or loading any .gzi.
func openCompact(fileSeq, fileFqi string) (*Fqidx, error) {
	source, compressed, err := openFASTQ(fileSeq)
	if err != nil {
		return nil, err
	}
	f := &Fqidx{file: source, reader: source}
	info, err := source.Stat()
	if err != nil {
		f.Close()
		return nil, err
	}
	f.limit = info.Size()
	index, err := os.Open(fileFqi)
	if err != nil {
		f.Close()
		return nil, err
	}
	f.compact, err = loadCompact(index, info, compressed)
	if err != nil {
		index.Close()
		f.Close()
		return nil, fmt.Errorf("open %s: %w", fileFqi, err)
	}
	if compressed {
		f.bgzf, err = bgzip.NewReader(source, runtime.GOMAXPROCS(0))
		if err != nil {
			f.Close()
			return nil, err
		}
	}
	return f, nil
}

// loadCompact validates the header and directory before serving queries.
func loadCompact(index *os.File, source os.FileInfo, compressed bool) (*compactIndex, error) {
	info, err := index.Stat()
	if err != nil {
		return nil, err
	}
	var h [headerSize]byte
	if _, err := index.ReadAt(h[:], 0); err != nil {
		return nil, err
	}
	if string(h[:4]) != compactMagic {
		return nil, errors.New("expected a binary .fqi version 1")
	}
	if string(h[:24]) != string(sourceHeader(source, compressed)[:24]) {
		return nil, errors.New("FASTQ has changed or the .fqi belongs to another file")
	}
	n := int64(binary.LittleEndian.Uint64(h[24:]))
	if n < 0 || n > info.Size()/rowSize {
		return nil, errors.New("invalid .fqi row count")
	}
	size := (n+pageRows-1)/pageRows*dirSize + 4
	if size > math.MaxInt || info.Size()-headerSize-n*rowSize != size {
		return nil, errors.New("invalid .fqi size")
	}
	d := make([]byte, size)
	if _, err := index.ReadAt(d, headerSize+n*rowSize); err != nil {
		return nil, err
	}
	dir := d[:len(d)-4]
	if crc32.Update(crc32.ChecksumIEEE(h[:]), crc32.IEEETable, dir) != binary.LittleEndian.Uint32(d[len(dir):]) {
		return nil, errors.New("invalid .fqi header or directory checksum")
	}
	return &compactIndex{index, n, dir}, nil
}

// lookup checks the original ID for every candidate, including hash
// collisions and duplicates split across pages. Earliest file position wins.
func (f *Fqidx) lookup(id string, hash uint64) (Record, []byte, error) {
	idx := f.compact
	pages := len(idx.directory) / dirSize
	i := sort.Search(pages, func(i int) bool {
		return binary.LittleEndian.Uint64(idx.directory[i*dirSize:]) >= hash
	})
	var buf [pageRows * rowSize]byte
	for ; i < pages; i++ {
		first := int64(i) * pageRows
		page := buf[:min(pageRows, idx.count-first)*rowSize]
		if _, err := idx.file.ReadAt(page, headerSize+first*rowSize); err != nil {
			return Record{}, nil, err
		}
		meta := idx.directory[i*dirSize:]
		if crc32.ChecksumIEEE(page) != binary.LittleEndian.Uint32(meta[8:]) {
			return Record{}, nil, fmt.Errorf("invalid .fqi checksum on page %d", i)
		}
		j := sort.Search(len(page)/rowSize, func(j int) bool {
			return binary.LittleEndian.Uint64(page[j*rowSize:]) >= hash
		})
		for ; j < len(page)/rowSize; j++ {
			row := decodeRow(page[j*rowSize:])
			if row.hash != hash {
				return Record{}, nil, ErrSeqNotExists
			}
			r, data, err := f.readRecord(row)
			if err != nil {
				return Record{}, nil, err
			}
			if r.Name == id {
				return r, data, nil
			}
		}
	}
	return Record{}, nil, ErrSeqNotExists
}

// readRecord reads one complete FASTQ record, then uses the same parser as
// indexing to recover relative sequence and quality offsets for subranges.
func (f *Fqidx) readRecord(row compactRow) (Record, []byte, error) {
	length := uint64(row.length)
	if length < 8 || length > math.MaxInt ||
		(f.bgzf == nil && (row.pos >= uint64(f.limit) || length > uint64(f.limit)-row.pos)) ||
		(f.bgzf != nil && row.pos>>16 >= uint64(f.limit)) {
		return Record{}, nil, errors.New("invalid .fqi record extent")
	}
	data := make([]byte, length)
	var err error
	if f.bgzf != nil {
		_, err = f.bgzf.ReadAtVirtual(data, bgzip.VirtualOffset(row.pos))
	} else {
		_, err = f.reader.ReadAt(data, int64(row.pos))
	}
	if err != nil {
		return Record{}, nil, err
	}
	b := builder{emit: func(_ Record, _ uint64, size int64) error {
		if size != int64(length) {
			return errors.New("inconsistent .fqi record length")
		}
		return nil
	}}
	if _, err := b.Write(data); err != nil {
		return Record{}, nil, err
	}
	if err := b.finish(); err != nil {
		return Record{}, nil, err
	}
	if !b.record.valid() {
		return Record{}, nil, errors.New("invalid indexed FASTQ record")
	}
	return b.record, data, nil
}
