package fai

import (
	"bytes"
	"errors"
	"fmt"
	"os"
	"regexp"
	"strings"
)

// fastaBuilder keeps only header fragments and line widths across block boundaries.
type fastaBuilder struct {
	id          *regexp.Regexp
	emit        emitRecord // one callback for both index formats
	compact     bool       // skip line width checks for whole-record lookups
	state       faiSequenceState
	tail        int // unterminated sequence line
	active      bool
	linePos     uint64 // byte or virtual offset of the current line
	recordPos   uint64 // physical or virtual offset of the header
	recordStart int64  // logical offset for measuring record length
	offset      int64  // uncompressed start of the next line
	partial     []byte // header or preamble split across input blocks
	seqWidth    int    // sequence bytes before the current block
	lastCR      bool   // split CRLF terminator
}

// finishInput consumes any remaining header or unterminated sequence line.
func (b *fastaBuilder) finishInput() error {
	var err error
	if len(b.partial) > 0 {
		err = b.header(b.partial)
	} else if b.seqWidth > 0 {
		err = b.sequence(nil, false)
	}
	if err != nil {
		return err
	}
	return b.finish(b.offset)
}

// chunk receives one decoded block or a plain input buffer.
func (b *fastaBuilder) chunk(p []byte, base uint64) (int, error) {
	size := len(p)
	for len(p) > 0 {
		// Only add offsets within the current block. A split header
		// retains the position of its first byte in the previous block.
		if len(b.partial) == 0 && b.seqWidth == 0 {
			b.linePos = base + uint64(size-len(p))
		}
		part, rest, lf := bytes.Cut(p, []byte{'\n'})
		var err error
		if b.active && len(b.partial) == 0 && (b.seqWidth != 0 || p[0] != '>') {
			err = b.sequence(part, lf)
		} else if !lf {
			b.partial = append(b.partial, part...)
		} else {
			line := p[:len(part)+1]
			if len(b.partial) > 0 {
				line = append(b.partial, line...)
				b.partial = line[:0]
			}
			err = b.header(line)
		}
		if err != nil {
			return size - len(p), err
		}
		p = rest
	}
	return size, nil
}

// header handles a complete header or a line before the first record.
func (b *fastaBuilder) header(line []byte) error {
	start := b.offset
	b.offset += int64(len(line))
	if start == 0 {
		line = bytes.TrimPrefix(line, []byte("\xef\xbb\xbf"))
	}

	if len(line) == 0 || bytes.Equal(line, []byte{'\n'}) || line[0] == ';' {
		return nil
	}
	if line[0] == '@' {
		return errors.New("FASTQ format not supported")
	}
	if line[0] != '>' {
		return fmt.Errorf("invalid fasta file at byte %d", start)
	}
	if err := b.finish(start); err != nil {
		return err
	}
	b.recordStart, b.recordPos = start, b.linePos
	name := dropCR(bytes.TrimSuffix(line[1:], []byte{'\n'}))
	b.state.reset(parseHeadID(b.id, name), b.offset)
	b.active = true
	return nil
}

// sequence counts bases without retaining unwrapped chromosome-sized lines.
// A nil part without LF finalizes the last line at EOF.
func (b *fastaBuilder) sequence(part []byte, lf bool) error {
	b.seqWidth += len(part)
	if len(part) > 0 {
		b.lastCR = part[len(part)-1] == '\r'
	}
	if !lf && part != nil {
		return nil
	}
	bases, width := b.seqWidth, b.seqWidth
	if b.lastCR {
		bases--
	}
	if lf {
		width++
	}
	b.seqWidth, b.lastCR = 0, false
	b.offset += int64(width)

	if !b.compact {
		if lf {
			b.state.addLine(bases, width)
		} else {
			b.tail = bases
		}
	}
	return nil
}

// finish measures each record through the byte preceding the next header.
func (b *fastaBuilder) finish(end int64) error {
	if !b.active {
		return nil
	}
	if b.compact {
		return b.emit(Entry{Name: b.state.name}, b.recordPos, end-b.recordStart)
	}
	return b.state.finish(b.emit, b.tail)
}

// faiSequenceState tracks the fixed stride represented by a text index.
type faiSequenceState struct {
	name          string // owned ID, independent of the input buffer
	start         int64  // first base offset
	length        int    // accumulated bases
	firstSeqWidth int    // bases per complete line
	firstWidth    int    // bytes per complete line including its terminator
	hasLine       bool
	final         bool // a shorter line or different terminator must end the sequence
	invalid       bool // the record cannot be represented by a fixed stride
}

func (s *faiSequenceState) reset(name []byte, start int64) {
	s.name = string(name)
	s.start, s.length = start, 0
	// Empty records retain the preceding widths for .fai compatibility.
	s.hasLine, s.final, s.invalid = false, false, false
}

// addLine permits trailing blank lines and an optional shorter final line.
func (s *faiSequenceState) addLine(bases, width int) {
	if !s.hasLine {
		s.firstSeqWidth, s.firstWidth = bases, width
		s.hasLine = true
	} else if bases > s.firstSeqWidth || s.final && bases != 0 {
		s.invalid = true
	}
	s.length += bases
	s.final = bases != s.firstSeqWidth || width != s.firstWidth
}

// finish validates and writes a sequence, including an optional unterminated tail.
func (s *faiSequenceState) finish(emit emitRecord, tail int) error {
	id := s.name
	if strings.Contains(id, "\t") {
		id = reTabs.ReplaceAllString(id, " ")
	}
	if tail > 0 {
		s.addLine(tail, tail)
	}
	if s.invalid {
		return fmt.Errorf("different line lengths in sequence %q. Rewrap the sequence or use a compact index", id)
	}
	if tail > 0 {
		fmt.Fprintln(os.Stderr, `[WARNING]: newline character ('\n') not detected at end of file, truncated file?`)
	}

	return emit(Entry{Name: id, Length: s.length, Start: s.start, BasesPerLine: s.firstSeqWidth, BytesPerLine: s.firstWidth}, 0, 0)
}

var defaultIDRegexp = `^(\S+)\s?`

var reTabs = regexp.MustCompile(`\t+`)

// IDRegexp is regexp for parsing record id
var IDRegexp = regexp.MustCompile(defaultIDRegexp)

// parseHeadID uses the first word unless the caller selected a custom key.
func parseHeadID(idRegexp *regexp.Regexp, head []byte) []byte {
	if idRegexp == nil {
		if i := bytes.IndexAny(head, " \t\r\n\v\f"); i >= 0 {
			return head[:i]
		}
		return head
	}

	found := idRegexp.FindSubmatch(head)
	if len(found) < 2 { // not match or no capturing group
		return head
	}
	return found[1]
}

func dropCR(data []byte) []byte {
	if len(data) > 0 && data[len(data)-1] == '\r' {
		return data[0 : len(data)-1]
	}
	return data
}
