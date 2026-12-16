package fai

import (
	"bytes"
	"errors"
	"fmt"
	"io"
	"math"
	"regexp"
	"strings"
)

// A quality line can start with '@' or '+'. Only its length ends a record.
const (
	header = iota
	sequence
	quality
)

// fastqBuilder consumes plain chunks or decoded BGZF blocks without buffering records.
type fastqBuilder struct {
	idRegexp *regexp.Regexp // nil selects the first word
	partial  []byte         // unfinished line crossing a chunk boundary
	offset   int64          // uncompressed offset of the current line
	state    int
	record   Entry
	remain   int // quality characters still required
	// A compact index needs the start of the header, even when the header
	// itself spans blocks. Keep its physical position separate from offset.
	linePos     uint64     // plain or virtual position at the start of the line
	recordPos   uint64     // plain or virtual position of the current header
	recordStart int64      // uncompressed header offset for measuring the record
	emit        emitRecord // emit complete records, including the quality extent
}

// finish accepts an unterminated final quality line.
func (b *fastqBuilder) finish() error {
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

// writeChunk receives at most one block, so adding an in-block displacement
// to pos never crosses a virtual-offset boundary.
func (b *fastqBuilder) writeChunk(p []byte, pos uint64) (int, error) {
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
func (b *fastqBuilder) line(raw []byte) error {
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
		*r = Entry{Name: id, Start: b.offset}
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
	return b.emit(*r, b.recordPos, b.offset-b.recordStart)
}

// id keeps keys representable in a tab-delimited index.
func (b *fastqBuilder) id(head []byte) string {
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

// compactFastq reuses the FASTQ parser to recover offsets within one candidate.
func compactFastq(data []byte) (Entry, error) {
	length := len(data)
	b := fastqBuilder{emit: func(_ Entry, _ uint64, size int64) error {
		if size != int64(length) {
			return errors.New("inconsistent .fai.bin record length")
		}
		return nil
	}}
	if _, err := b.writeChunk(data, 0); err != nil {
		return Entry{}, err
	}
	if err := b.finish(); err != nil {
		return Entry{}, err
	}
	if !b.record.validFastq() {
		return Entry{}, errors.New("invalid indexed FASTQ record")
	}
	return b.record, nil
}
