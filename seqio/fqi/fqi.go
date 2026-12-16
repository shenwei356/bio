// Package fqi provides compatibility with the original FASTQ index API.
//
// Deprecated: use github.com/shenwei356/bio/seqio/fai.Open and
// (*fai.Faidx).SubSeqWithQual for FASTA and FASTQ.
package fqi

import (
	"errors"
	"io"
	"os"

	"github.com/shenwei356/bio/seqio/fai"
)

// Record is a six-column FASTQ row.
type Record = fai.Entry

// Index holds the first occurrence of each read name.
type Index = fai.FastqIndex

// CompactExt selects compact storage.
const CompactExt = fai.CompactExt

// MapWholeFile controls plain-file mapping for legacy readers only.
var MapWholeFile = true

// Keep error identity across both packages.
var (
	ErrSeqNotExists       = fai.ErrSeqNotExists
	ErrPositionOutOfRange = fai.ErrPositionOutOfRange
)

// Create writes a text index using first-word keys.
func Create(fileSeq, fileFai string) (Index, error) { return fai.CreateFastq(fileSeq, fileFai, "") }

// CreateWithFullHead writes a text index using full headers.
func CreateWithFullHead(fileSeq, fileFai string) (Index, error) {
	return fai.CreateFastq(fileSeq, fileFai, `^(.+)$`)
}

// CreateWithIDRegexp uses the first capturing group for each key.
func CreateWithIDRegexp(fileSeq, fileFai, idRegexp string) (Index, error) {
	return fai.CreateFastq(fileSeq, fileFai, idRegexp)
}

// CreateCompact writes a compact index.
func CreateCompact(fileSeq, fileFqi string) error { return fai.CreateCompactFastq(fileSeq, fileFqi) }

// Read loads a six-column text index.
func Read(fileFai string) (Index, error) { return fai.ReadFastq(fileFai) }

// Fqidx retains the FASTQ-specific method signatures.
type Fqidx struct {
	Index  Index // nil for compact indexes
	reader *fai.Faidx
}

// New retains the legacy preference for an existing compact index, then .fai.
func New(path string) (*Fqidx, error) {
	index := path + CompactExt
	if _, err := os.Lstat(index); errors.Is(err, os.ErrNotExist) {
		index = path + ".fai"
	}
	return NewWithCustomExt(path, index)
}

// NewWithCustomExt opens or creates the specified index.
func NewWithCustomExt(path, index string) (*Fqidx, error) {
	return wrap(fai.Open(path, fai.Options{Format: fai.FASTQ, IndexFile: index, NoMmap: !MapWholeFile}))
}

// NewWithIndex uses existing FASTQ metadata.
func NewWithIndex(path string, index Index) (*Fqidx, error) {
	return wrap(fai.NewWithFastqIndex(path, index, MapWholeFile))
}

// wrap shares the map without copying its entries.
func wrap(r *fai.Faidx, err error) (*Fqidx, error) {
	if err != nil {
		return nil, err
	}
	return &Fqidx{Index: r.FastqIndex, reader: r}, nil
}

// IsCompact reports whether the reader uses a binary index.
func (f *Fqidx) IsCompact() bool { return f.reader != nil && f.reader.IsCompact() }

// Stream exposes uncompressed text for text indexes.
func (f *Fqidx) Stream() *io.SectionReader {
	if f.reader == nil {
		return nil
	}
	return f.reader.Stream()
}

// SetCacheSize configures the BGZF cache in bytes.
func (f *Fqidx) SetCacheSize(size int) error {
	if f.reader == nil {
		return os.ErrClosed
	}
	return f.reader.SetCacheSize(size)
}

// Seq retrieves a complete read and its quality scores.
func (f *Fqidx) Seq(id string) ([]byte, []byte, error) { return f.SubSeq(id, 1, -1) }

// SubSeq retrieves an inclusive interval and matching quality scores.
func (f *Fqidx) SubSeq(id string, start, end int) ([]byte, []byte, error) {
	if f.reader == nil {
		return nil, nil, os.ErrClosed
	}
	return f.reader.SubSeqWithQual(id, start, end)
}

// SeqNotCleaned retrieves a complete read with internal line breaks.
func (f *Fqidx) SeqNotCleaned(id string) ([]byte, []byte, error) {
	return f.SubSeqNotCleaned(id, 1, -1)
}

// SubSeqNotCleaned preserves internal line breaks.
func (f *Fqidx) SubSeqNotCleaned(id string, start, end int) ([]byte, []byte, error) {
	if f.reader == nil {
		return nil, nil, os.ErrClosed
	}
	return f.reader.SubSeqWithQualNotCleaned(id, start, end)
}

// Base returns one base and its ASCII quality.
func (f *Fqidx) Base(id string, pos int) (byte, byte, error) {
	if pos == 0 {
		return 0, 0, ErrPositionOutOfRange
	}
	s, q, err := f.SubSeq(id, pos, pos)
	if err != nil {
		return 0, 0, err
	}
	if len(s) != 1 {
		return 0, 0, ErrPositionOutOfRange
	}
	return s[0], q[0], nil
}

// Close releases the reader.
func (f *Fqidx) Close() error {
	if f.reader == nil {
		return nil
	}
	return f.reader.Close()
}
