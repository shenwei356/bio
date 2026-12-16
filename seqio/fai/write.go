package fai

import (
	"fmt"
	"io"
	"os"

	"github.com/shenwei356/bio/seqio/internal/linewrap"
)

const (
	streamThreshold  = 1 << 20   // bases per requested text-index interval
	streamBufferSize = 256 << 10 // raw bytes, reused for quality scores
)

var (
	fastaMarker = []byte{'>'}
	fastqMarker = []byte{'@'}
	lineEnd     = []byte{'\n'}
	plusLine    = []byte{'+', '\n'}
)

// WriteRecord writes the first matching FASTA or FASTQ record using id as
// the header. A nonpositive width disables wrapping. Use a buffered writer
// for files. The caller is responsible for flushing it.
func (f *Faidx) WriteRecord(w io.Writer, id string, width int) error {
	return f.WriteSubSeq(w, id, 1, -1, width)
}

// WriteSubSeq writes a record with the header id and the inclusive interval
// specified as in SubSeq. An empty interval produces empty fields. Text
// indexes stream long spans. Compact lookups decode the complete record.
func (f *Faidx) WriteSubSeq(w io.Writer, id string, start, end, width int) error {
	return f.WriteSubSeqAs(w, id, id, start, end, width)
}

// WriteSubSeqAs is like WriteSubSeq with a caller-supplied header (without
// the FASTA or FASTQ marker). This allows region names to differ from keys.
func (f *Faidx) WriteSubSeqAs(w io.Writer, id, header string, start, end, width int) error {
	if f.source == nil || f.source.Reader == nil {
		return os.ErrClosed
	}
	var bases, qual []byte
	var err error
	if f.IsCompact() {
		bases, qual, err = f.SubSeqWithQual(id, start, end)
	} else {
		r, lookupErr := f.textEntry(id)
		if lookupErr != nil {
			return lookupErr
		}
		if r.Length > streamThreshold {
			left, right, ok := SubLocation(r.Length, start, end)
			if ok && right-left >= streamThreshold {
				return f.writeLong(w, header, r, left, right, width)
			}
		}
		bases, qual, err = f.readSpan(r, nil, start, end, true, true)
	}
	if err != nil {
		return err
	}
	if err = f.writeHeader(w, header); err != nil {
		return err
	}
	if err = writeField(w, bases, width); err != nil || !f.IsFastq() {
		return err
	}
	if err = linewrap.Write(w, plusLine); err != nil {
		return err
	}
	return writeField(w, qual, width)
}

// writeHeader avoids converting every short read ID to a byte slice.
func (f *Faidx) writeHeader(w io.Writer, id string) error {
	marker := fastaMarker
	if f.IsFastq() {
		marker = fastqMarker
	}
	if err := linewrap.Write(w, marker); err != nil {
		return err
	}
	if n, err := io.WriteString(w, id); err != nil {
		return err
	} else if n != len(id) {
		return io.ErrShortWrite
	}
	return linewrap.Write(w, lineEnd)
}

// writeField starts a fresh output line for each field.
func writeField(w io.Writer, data []byte, width int) error {
	field := linewrap.Field{Width: width}
	if err := field.Append(w, data); err != nil {
		return err
	}
	return linewrap.Write(w, lineEnd)
}

// writeLong uses independent positional reads for concurrent callers.
func (f *Faidx) writeLong(w io.Writer, header string, r Entry, start, end, width int) error {
	first, size, err := f.textSpan(r, start, end, f.IsFastq())
	if err != nil {
		return err
	}
	if err = f.writeHeader(w, header); err != nil {
		return err
	}
	buf := make([]byte, streamBufferSize)
	length := end - start + 1
	if err = streamField(w, f.source.Reader, buf, r.Start+first, size, length, width); err != nil || !f.IsFastq() {
		return err
	}
	if err = linewrap.Write(w, plusLine); err != nil {
		return err
	}
	return streamField(w, f.source.Reader, buf, r.QualStart+first, size, length, width)
}

// streamField removes line endings in place, including CRLF split across reads.
func streamField(w io.Writer, src io.ReaderAt, buf []byte, offset, size int64, length, width int) error {
	field := linewrap.Field{Width: width}
	for size > 0 {
		part := buf[:min(size, int64(len(buf)))]
		n, err := src.ReadAt(part, offset)
		if err != nil && !(err == io.EOF && n == len(part)) {
			return err
		}
		if n != len(part) {
			return io.ErrUnexpectedEOF
		}
		offset += int64(n)
		size -= int64(n)
		data := cleanSeq(part)
		length -= len(data)
		if length < 0 || size == 0 && length != 0 {
			return fmt.Errorf("index does not match the file at byte %d", offset)
		}
		if err = field.Append(w, data); err != nil {
			return err
		}
	}
	return linewrap.Write(w, lineEnd)
}
