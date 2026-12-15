// Package fqi builds and queries FASTQ indexes. The samtools-compatible
// .fai uses uncompressed offsets and a .gzi for BGZF. The binary .fqi
// uses a disk-based ID index and addresses BGZF records directly.
package fqi

import (
	"bufio"
	"bytes"
	"errors"
	"fmt"
	"io"
	"math"
	"os"
	"path/filepath"
	"regexp"
	"strconv"
	"strings"

	"github.com/shenwei356/bgzip"
)

// Record describes one FASTQ entry. Sequence and quality use the same wrapping.
type Record struct {
	Name         string // Indexed read ID.
	Length       int    // Number of bases.
	Start        int64  // Zero-based byte offset of the first base.
	BasesPerLine int    // Bases per complete line.
	BytesPerLine int    // Bytes per complete line, including LF or CRLF.
	QualStart    int64  // Zero-based byte offset of the first quality score.
}

// Index maps each ID to its first occurrence.
type Index map[string]Record

// valid checks the layout before any offset arithmetic or allocation.
func (r Record) valid() bool {
	if r.Name == "" || r.Length <= 0 || r.Start < 3 || r.QualStart <= r.Start || r.BasesPerLine <= 0 ||
		r.BasesPerLine > r.Length || r.BytesPerLine <= r.BasesPerLine {
		return false
	}
	newline := r.BytesPerLine - r.BasesPerLine
	if newline > 2 {
		return false
	}
	// Both spans must fit, with at least "\n+\n" between them.
	lines := int64((r.Length - 1) / r.BasesPerLine)
	if lines > (math.MaxInt64-int64(r.Length))/int64(newline) {
		return false
	}
	span := int64(r.Length) + lines*int64(newline)
	return span <= r.QualStart-r.Start-3 && span <= math.MaxInt64-r.QualStart
}

// Read loads a six-column FASTQ .fai file.
func Read(fileFai string) (Index, error) {
	if filepath.Ext(fileFai) == ".fqi" {
		return nil, errors.New("use NewWithCustomExt to open a binary .fqi")
	}
	f, err := os.Open(fileFai)
	if err != nil {
		return nil, err
	}
	defer f.Close()

	index := make(Index)
	scanner := bufio.NewScanner(f)
	scanner.Buffer(nil, math.MaxInt)
	for line := 1; scanner.Scan(); line++ {
		row := scanner.Bytes()
		if len(row) == 0 {
			continue
		}
		r, ok := parseRecord(row)
		if !ok {
			return nil, fmt.Errorf("%s:%d: invalid FASTQ index record", fileFai, line)
		}
		if _, exists := index[r.Name]; !exists {
			index[r.Name] = r
		}
	}
	if err := scanner.Err(); err != nil {
		return nil, fmt.Errorf("read %s: %w", fileFai, err)
	}
	return index, nil
}

// parseRecord copies only the ID out of the scanner's reusable buffer.
func parseRecord(row []byte) (Record, bool) {
	name, rest, ok := bytes.Cut(row, []byte{'\t'})
	if !ok {
		return Record{}, false
	}
	var fields [5]int64
	for i := range fields {
		field, tail, more := bytes.Cut(rest, []byte{'\t'})
		n, err := strconv.ParseInt(string(field), 10, 64)
		if err != nil || n < 0 || more != (i < len(fields)-1) {
			return Record{}, false
		}
		fields[i], rest = n, tail
	}
	if fields[0] > math.MaxInt || fields[2] > math.MaxInt || fields[3] > math.MaxInt {
		return Record{}, false
	}
	r := Record{string(name), int(fields[0]), fields[1], int(fields[2]), int(fields[3]), fields[4]}
	return r, r.valid()
}

// Create indexes a plain or BGZF FASTQ by the first word of each header.
// For BGZF it also writes fileSeq + ".gzi".
func Create(fileSeq, fileFai string) (Index, error) {
	return create(fileSeq, fileFai, nil)
}

// CreateWithFullHead uses the whole FASTQ header after '@' as the key.
func CreateWithFullHead(fileSeq, fileFai string) (Index, error) {
	return CreateWithIDRegexp(fileSeq, fileFai, "^(.+)$")
}

// CreateWithIDRegexp uses the first capture group as the key. As in fai,
// an unmatched expression falls back to the full header.
func CreateWithIDRegexp(fileSeq, fileFai, idRegexp string) (Index, error) {
	if idRegexp == "" || idRegexp == `^(\S+)\s?` {
		return Create(fileSeq, fileFai)
	}
	re, err := regexp.Compile(idRegexp)
	if err != nil {
		return nil, fmt.Errorf("compile ID regexp: %w", err)
	}
	if re.NumSubexp() == 0 {
		return nil, errors.New("ID regexp must contain a capturing group")
	}
	return create(fileSeq, fileFai, re)
}

// create streams rows in input order and publishes the index only after EOF.
func create(fileSeq, fileFai string, re *regexp.Regexp) (Index, error) {
	if filepath.Ext(fileFai) == ".fqi" {
		return nil, errors.New("use CreateCompact to write a binary .fqi")
	}
	f, compressed, err := openFASTQ(fileSeq)
	if err != nil {
		return nil, err
	}
	defer f.Close()
	if err := checkOutput(f, fileFai, compressed); err != nil {
		return nil, err
	}

	b := builder{index: make(Index), idRegexp: re}
	err = writeIndex(fileFai, func(out io.Writer) error {
		b.out = bufio.NewWriterSize(out, 64<<10)
		if err := b.scan(f, compressed); err != nil {
			return err
		}
		if err := b.out.Flush(); err != nil {
			return err
		}
		if compressed {
			return writeGZI(fileSeq, &b.gzi)
		}
		return nil
	})
	if err != nil {
		return nil, err
	}
	return b.index, nil
}

// A quality line can start with '@' or '+'. Only its length ends a record.
const (
	header = iota
	sequence
	quality
)

// builder consumes plain chunks or decoded BGZF blocks without buffering records.
type builder struct {
	index    Index
	idRegexp *regexp.Regexp // nil selects the first word
	out      *bufio.Writer
	gzi      bgzip.Index
	partial  []byte // unfinished line crossing a chunk boundary
	offset   int64  // uncompressed offset of the current line
	state    int
	record   Record
	remain   int // quality characters still required
	// A compact index needs the start of the header, even when the header
	// itself spans blocks. Keep its physical position separate from offset.
	linePos     uint64                            // plain or virtual position at the start of the line
	recordPos   uint64                            // plain or virtual position of the current header
	recordStart int64                             // uncompressed header offset for measuring the record
	emit        func(Record, uint64, int64) error // replaces .fai output for compact records
}

// scan feeds plain chunks or decoded blocks to the same FASTQ parser.
func (b *builder) scan(f *os.File, compressed bool) error {
	var err error
	if compressed {
		err = b.scanBGZF(f)
	} else {
		_, err = io.Copy(b, f)
	}
	if err == nil {
		err = b.finish()
	}
	if err != nil {
		return fmt.Errorf("index %s: %w", f.Name(), err)
	}
	return nil
}

// finish accepts an unterminated final quality line.
func (b *builder) finish() error {
	if len(b.partial) != 0 {
		if err := b.line(b.partial); err != nil {
			return err
		}
	}
	if b.state != header {
		return fmt.Errorf("incomplete FASTQ record %q: %w", b.record.Name, io.ErrUnexpectedEOF)
	}
	return nil
}

// Write feeds the next uncompressed chunk.
func (b *builder) Write(p []byte) (int, error) {
	return b.writeChunk(p, uint64(b.offset)+uint64(len(b.partial)))
}

// writeChunk receives at most one block, so adding an in-block displacement
// to pos never crosses a virtual-offset boundary.
func (b *builder) writeChunk(p []byte, pos uint64) (int, error) {
	n := len(p)
	for len(p) > 0 {
		if len(b.partial) == 0 {
			b.linePos = pos + uint64(n-len(p))
		}
		i := bytes.IndexByte(p, '\n')
		if i < 0 {
			b.partial = append(b.partial, p...)
			break
		}
		line := p[:i+1]
		if len(b.partial) > 0 {
			line = append(b.partial, line...)
			b.partial = line[:0]
		}
		if err := b.line(line); err != nil {
			return n - len(p), err
		}
		p = p[i+1:]
	}
	return n, nil
}

// line counts original bytes, including the BOM and line endings.
func (b *builder) line(raw []byte) error {
	offset := b.offset
	b.offset += int64(len(raw))
	line := raw
	if offset == 0 {
		line = bytes.TrimPrefix(line, []byte("\xef\xbb\xbf"))
	}
	if len(line) > 0 && line[len(line)-1] == '\n' {
		line = bytes.TrimSuffix(line[:len(line)-1], []byte{'\r'})
	}
	r := &b.record
	switch b.state {
	case header:
		if len(line) == 0 {
			return nil
		}
		if line[0] != '@' {
			return fmt.Errorf("expected FASTQ header at byte %d", offset)
		}
		id := b.id(line[1:])
		if id == "" {
			return fmt.Errorf("empty FASTQ ID at byte %d", offset)
		}
		*r = Record{Name: id, Start: b.offset}
		b.recordPos, b.recordStart = b.linePos, offset
		b.state = sequence
		return nil
	case sequence:
		if len(line) > 0 && line[0] == '+' {
			if r.Length == 0 {
				return fmt.Errorf("empty FASTQ sequence %q", r.Name)
			}
			r.QualStart = b.offset
			b.state, b.remain = quality, r.Length
			return nil
		}
	}

	// Whitespace and control bytes cannot occupy a base or quality position.
	for _, c := range line {
		if c < '!' || c > '~' {
			return fmt.Errorf("invalid FASTQ character in %q at line offset %d", r.Name, offset)
		}
	}
	if b.state == sequence {
		if len(line) == 0 || len(line) > math.MaxInt-r.Length {
			return fmt.Errorf("invalid sequence length in %q at byte %d", r.Name, offset)
		}
		if r.Length == 0 {
			r.BasesPerLine, r.BytesPerLine = len(line), len(raw)
		} else if r.Length%r.BasesPerLine != 0 || len(line) > r.BasesPerLine ||
			len(raw) > r.BytesPerLine || offset-r.Start != r.position(r.Length) {
			// Only nonfinal line endings determine the next base offset.
			return fmt.Errorf("inconsistent sequence wrapping in %q at byte %d", r.Name, offset)
		}
		r.Length += len(line)
		return nil
	}

	if len(line) != min(b.remain, r.BasesPerLine) || len(raw) > r.BytesPerLine ||
		(b.remain > len(line) && len(raw) != r.BytesPerLine) {
		return fmt.Errorf("quality length or wrapping mismatch in %q at byte %d", r.Name, offset)
	}
	b.remain -= len(line)
	if b.remain > 0 {
		return nil
	}
	b.state = header
	if b.emit != nil {
		return b.emit(*r, b.recordPos, b.offset-b.recordStart)
	}
	return b.writeRecord()
}

// writeRecord writes each ID once, in FASTQ order.
func (b *builder) writeRecord() error {
	r := &b.record
	if _, duplicate := b.index[r.Name]; duplicate {
		fmt.Fprintf(os.Stderr, "[fqi warning] ignoring duplicate sequence %q at byte offset %d\n", r.Name, r.Start)
		return nil
	}
	b.index[r.Name] = *r
	row := append(b.out.AvailableBuffer(), r.Name...)
	for _, n := range [...]int64{int64(r.Length), r.Start, int64(r.BasesPerLine), int64(r.BytesPerLine), r.QualStart} {
		row = strconv.AppendInt(append(row, '\t'), n, 10)
	}
	_, err := b.out.Write(append(row, '\n'))
	return err
}

// id keeps keys representable in a tab-delimited index.
func (b *builder) id(head []byte) string {
	if b.idRegexp == nil {
		head = bytes.TrimLeft(head, " \t\v\f\r")
		if i := bytes.IndexAny(head, " \t\v\f\r"); i >= 0 {
			head = head[:i]
		}
		return string(head)
	}
	if m := b.idRegexp.FindSubmatch(head); m != nil {
		head = m[1]
	}
	return strings.ReplaceAll(string(head), "\t", " ")
}
