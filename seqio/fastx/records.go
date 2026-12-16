package fastx

import (
	"bytes"
	"fmt"
	"io"

	"github.com/shenwei356/bio/seq"
	"github.com/shenwei356/bio/seqio/internal/linewrap"
	"github.com/shenwei356/xopen"
)

// Record is a struct for FASTA/Q
type Record struct {
	ID   []byte   // id
	Name []byte   // full name
	Desc []byte   // Description
	Seq  *seq.Seq // seq
}

// Clone of a Record
func (record *Record) Clone() *Record {
	return &Record{
		append([]byte(nil), record.ID...),
		append([]byte(nil), record.Name...),
		append([]byte(nil), record.Desc...),
		record.Seq.Clone(),
	}
}

func (record *Record) String() string {
	return string(record.Format(60))
}

// NewRecord is constructor of type Record for FASTA
func NewRecord(t *seq.Alphabet, id, name, desc, s []byte) (*Record, error) {
	seq, err := seq.NewSeq(t, s)
	if err != nil {
		return nil, fmt.Errorf("error when parsing seq: %s (%s)", id, err)
	}
	return &Record{id, name, desc, seq}, nil
}

// NewRecordWithoutValidation is constructor of type Record for FASTA
// without validation of the sequence
func NewRecordWithoutValidation(t *seq.Alphabet, id, name, desc, s []byte) (*Record, error) {
	seq, err := seq.NewSeqWithoutValidation(t, s)
	if err != nil {
		return nil, err
	}
	return &Record{id, name, desc, seq}, nil
}

// NewRecordWithSeq is constructor of type Record
// for FASTA with a existed seq.Seq object
func NewRecordWithSeq(id, name, desc []byte, s *seq.Seq) (*Record, error) {
	return &Record{id, name, desc, s}, nil
}

// NewRecordWithQual is constructor of type Record for FASTQ
func NewRecordWithQual(t *seq.Alphabet, id, name, desc, s, q []byte) (*Record, error) {
	seq, err := seq.NewSeqWithQual(t, s, q)
	if err != nil {
		return nil, fmt.Errorf("error when parsing seq: %s (%s)", id, err)
	}
	return &Record{id, name, desc, seq}, nil
}

// NewRecordWithQualWithoutValidation is constructor of type Record for FASTQ
func NewRecordWithQualWithoutValidation(t *seq.Alphabet, id, name, desc, s, q []byte) (*Record, error) {
	seq, err := seq.NewSeqWithQualWithoutValidation(t, s, q)
	if err != nil {
		return nil, err
	}
	return &Record{id, name, desc, seq}, nil
}

// ForcelyOutputFastq means outputing record as fastq even if it has no quality (zero-length fastq)
var ForcelyOutputFastq bool

// Format returns a complete record. Historically only FASTA is wrapped here.
func (record *Record) Format(width int) []byte {
	var buf bytes.Buffer
	// Reserve the result once, even when writing many short lines.
	n := len(record.Seq.Seq)
	size := len(record.Name) + n + 3 // marker and two newlines
	if len(record.Seq.Qual) > 0 || ForcelyOutputFastq {
		size += 3 + len(record.Seq.Qual)
		width = 0
	} else if width > 0 && n > 0 {
		size += (n - 1) / width
	}
	buf.Grow(size)
	record.formatTo(&buf, width)
	return buf.Bytes()
}

// FormatToWriter writes a record directly, wrapping FASTQ bases and qualities
// at the same width. Check the buffered writer for errors on Flush or Close.
func (record *Record) FormatToWriter(outfh *xopen.Writer, width int) {
	record.formatTo(outfh.Writer, width)
}

// formatTo writes to a bytes.Buffer or a buffered writer with sticky errors.
func (record *Record) formatTo(w io.Writer, width int) {
	fastq := len(record.Seq.Qual) > 0 || ForcelyOutputFastq
	if fastq {
		w.Write(_mark_fastq)
	} else {
		w.Write(_mark_fasta)
	}
	w.Write(record.Name)
	w.Write(_mark_newline)
	WriteWrapped(w, record.Seq.Seq, width)
	if fastq {
		w.Write(_mark_newline_plus_newline)
		WriteWrapped(w, record.Seq.Qual, width)
	}
	w.Write(_mark_newline)
}

// WriteWrapped writes one sequence or quality string without a trailing newline.
// A nonpositive width disables wrapping. Use a buffered writer for files.
func WriteWrapped(w io.Writer, data []byte, width int) error {
	if width <= 0 || len(data) <= width {
		return linewrap.Write(w, data)
	}
	field := linewrap.Field{Width: width}
	return field.Append(w, data)
}

var _mark_fasta = []byte{'>'}
var _mark_fastq = []byte{'@'}
var _mark_newline_plus_newline = []byte{'\n', '+', '\n'}
var _mark_newline = []byte{'\n'}
