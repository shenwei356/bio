package fqi

import (
	"bytes"
	"errors"
	"fmt"
	"io"
	"math"
	"os"
	"path/filepath"
	"runtime"

	"github.com/edsrzf/mmap-go"
	"github.com/shenwei356/bgzip"
	"github.com/shenwei356/bio/seqio/fai"
)

// MapWholeFile enables memory mapping for plain FASTQ files. Set it before
// opening readers. BGZF queries always use indexed block reads.
var MapWholeFile = true

// ErrSeqNotExists indicates an unknown ID.
var ErrSeqNotExists = fai.ErrSeqNotExists

// ErrPositionOutOfRange indicates a base outside the read.
var ErrPositionOutOfRange = fai.ErrPositionOutOfRange

// Fqidx provides concurrent random access to a FASTQ file. Keep Index and
// the file unchanged until all queries have finished and Close is called.
type Fqidx struct {
	Index   Index         // Read metadata for .fai. Nil when using .fqi.
	compact *compactIndex // Disk-backed lookup for .fqi.
	file    *os.File
	reader  io.ReaderAt // Positions in the uncompressed stream.
	limit   int64       // Source bytes for .fqi, uncompressed upper bound for .fai.
	mapped  mmap.MMap
	bgzf    *bgzip.Reader
}

// New prefers an existing .fqi, then opens or creates the standard .fai.
// An invalid preferred index is an error, never a silent fallback.
func New(fileSeq string) (*Fqidx, error) {
	path := fileSeq + ".fqi"
	if _, err := os.Lstat(path); err == nil {
		return openCompact(fileSeq, path)
	} else if !errors.Is(err, os.ErrNotExist) {
		return nil, err
	}
	return NewWithCustomExt(fileSeq, fileSeq+".fai")
}

// NewWithCustomExt opens or creates a binary index for a .fqi path and
// a six-column text index otherwise.
func NewWithCustomExt(fileSeq, fileFai string) (*Fqidx, error) {
	if filepath.Ext(fileFai) == ".fqi" {
		if _, err := os.Lstat(fileFai); errors.Is(err, os.ErrNotExist) {
			if err := CreateCompact(fileSeq, fileFai); err != nil {
				return nil, err
			}
		} else if err != nil {
			return nil, err
		}
		return openCompact(fileSeq, fileFai)
	}
	idx, err := Read(fileFai)
	if errors.Is(err, os.ErrNotExist) {
		idx, err = Create(fileSeq, fileFai)
	}
	if err != nil {
		return nil, err
	}
	return NewWithIndex(fileSeq, idx)
}

// IsCompact reports whether the reader uses a disk-backed .fqi.
func (f *Fqidx) IsCompact() bool { return f.compact != nil }

// NewWithIndex uses an existing index. For BGZF, a missing .gzi is rebuilt.
func NewWithIndex(fileSeq string, index Index) (*Fqidx, error) {
	file, compressed, err := openFASTQ(fileSeq)
	if err != nil {
		return nil, err
	}
	f := &Fqidx{Index: index, file: file, reader: file}
	if err = f.init(compressed); err != nil {
		f.Close()
		return nil, err
	}
	return f, nil
}

// init selects a positional reader once, independently of later settings.
func (f *Fqidx) init(compressed bool) error {
	if compressed {
		idx, err := loadGZI(f.file)
		if err != nil {
			return fmt.Errorf("load %s.gzi: %w", f.file.Name(), err)
		}
		f.bgzf, err = bgzip.NewReader(f.file, runtime.GOMAXPROCS(0))
		if err != nil {
			return err
		}
		// The final data block contains at most 64 KiB.
		f.limit = 1 << 16
		if n := len(idx.Entries); n > 0 {
			f.limit += int64(idx.Entries[n-1].Uncompressed)
		}
		f.reader, err = f.bgzf.ReaderAt(idx)
		return err
	}
	info, err := f.file.Stat()
	if err != nil {
		return err
	}
	f.limit = info.Size()
	if MapWholeFile && len(f.Index) > 0 && f.limit > 0 {
		f.mapped, err = mmap.Map(f.file, mmap.RDONLY, 0)
		if err != nil {
			return err
		}
		f.reader = bytes.NewReader(f.mapped)
	}
	return nil
}

// Seq returns the full sequence and its ASCII quality scores.
func (f *Fqidx) Seq(id string) (seq, qual []byte, err error) {
	return f.SubSeq(id, 1, -1)
}

// SubSeq returns caller-owned bases and ASCII qualities for a 1-based,
// inclusive interval. Negative coordinates count from the end as in fai.
// Results are in input order. Reverse the qualities when reverse-complementing.
func (f *Fqidx) SubSeq(id string, start, end int) (seq, qual []byte, err error) {
	return f.subSeq(id, start, end, true)
}

// SeqNotCleaned returns the full read with internal line breaks preserved.
func (f *Fqidx) SeqNotCleaned(id string) (seq, qual []byte, err error) {
	return f.SubSeqNotCleaned(id, 1, -1)
}

// SubSeqNotCleaned preserves line breaks between the requested positions,
// excluding any newline after the final position.
func (f *Fqidx) SubSeqNotCleaned(id string, start, end int) (seq, qual []byte, err error) {
	return f.subSeq(id, start, end, false)
}

// subSeq reads matching byte spans and checks the requested base count
// before returning unwrapped results.
func (f *Fqidx) subSeq(id string, start, end int, unwrap bool) (seq, qual []byte, err error) {
	if f.reader == nil {
		return nil, nil, os.ErrClosed
	}
	var r Record
	var data []byte
	var ok bool
	if f.compact != nil {
		r, data, err = f.lookup(id, idHash(id))
		if err != nil {
			return nil, nil, err
		}
	} else {
		r, ok = f.Index[id]
		if !ok {
			return nil, nil, ErrSeqNotExists
		}
		if !r.valid() {
			return nil, nil, fmt.Errorf("invalid FASTQ index record for %q", id)
		}
	}
	start, end, ok = fai.SubLocation(r.Length, start, end)
	if !ok || start < 1 || end < start {
		return []byte{}, []byte{}, nil
	}

	// Both fields have identical wrapping. Stop *on* the final character,
	// even if the last quality line has no terminating newline.
	first, last := r.position(start-1), r.position(end-1)
	if data != nil {
		// The verified compact record is already owned by this query.
		s, q := r.Start+last+1, r.QualStart+last+1
		seq = data[r.Start+first : s : s]
		qual = data[r.QualStart+first : q : q]
	} else {
		if r.QualStart+last >= f.limit || last-first >= math.MaxInt/2 {
			return nil, nil, fmt.Errorf("read %q: %w", id, io.ErrUnexpectedEOF)
		}
		size := int(last-first) + 1
		// Share one allocation, with independent capacities for in-place edits.
		buf := make([]byte, 2*size)
		seq, qual = buf[:size:size], buf[size:]
		if _, err = f.reader.ReadAt(seq, r.Start+first); err != nil {
			return nil, nil, fmt.Errorf("read sequence %q: %w", id, err)
		}
		if _, err = f.reader.ReadAt(qual, r.QualStart+first); err != nil {
			return nil, nil, fmt.Errorf("read qualities %q: %w", id, err)
		}
	}
	if unwrap {
		seq, qual = clean(seq), clean(qual)
		if len(seq) != end-start+1 || len(qual) != len(seq) {
			return nil, nil, fmt.Errorf("FASTQ index does not match the file for %q", id)
		}
	}
	return seq, qual, nil
}

// position converts a zero-based base position to a relative byte offset.
func (r Record) position(pos int) int64 {
	return int64(pos) + int64(pos/r.BasesPerLine)*int64(r.BytesPerLine-r.BasesPerLine)
}

// clean removes internal line breaks in place.
func clean(data []byte) []byte {
	i := bytes.IndexAny(data, "\r\n")
	if i < 0 {
		return data
	}
	for _, c := range data[i:] {
		if c != '\r' && c != '\n' {
			data[i] = c
			i++
		}
	}
	return data[:i]
}

// Base returns the base and ASCII quality at pos, counting from one or
// backwards from -1 at the end of the read.
func (f *Fqidx) Base(id string, pos int) (base, qual byte, err error) {
	if pos == 0 {
		return 0, 0, ErrPositionOutOfRange
	}
	s, q, err := f.SubSeq(id, pos, pos)
	if err != nil {
		return 0, 0, err
	}
	if len(s) != 1 || len(q) != 1 {
		return 0, 0, ErrPositionOutOfRange
	}
	return s[0], q[0], nil
}

// Close releases the file, mapping and decoders. It may be called repeatedly.
func (f *Fqidx) Close() error {
	if f.file == nil {
		return nil
	}
	var err error
	if f.mapped != nil {
		err = f.mapped.Unmap()
		f.mapped = nil
	}
	if f.bgzf != nil {
		err = f.bgzf.Close()
		f.bgzf = nil
	}
	if f.compact != nil {
		err = errors.Join(err, f.compact.file.Close())
		f.compact = nil
	}
	err = errors.Join(err, f.file.Close())
	f.reader, f.file = nil, nil
	return err
}
