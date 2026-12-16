package fai

import (
	"bytes"
	"errors"
	"fmt"
	"io"
	"iter"
	"math"
	"os"
)

// MapWholeFile enables mmap for plain text indexes. Set before opening readers.
var MapWholeFile = true

// Faidx provides concurrent reads. Keep the index and input unchanged until Close.
type Faidx struct {
	Index      Index      // original five-column FASTA map, nil for FASTQ or compact indexes
	FastqIndex FastqIndex // six-column FASTQ map, nil for FASTA or compact indexes
	format     Format
	source     *source
}

// IsFastq reports whether queries can return qualities.
func (f *Faidx) IsFastq() bool { return f.format == FASTQ }

// Entry returns metadata for a text index, without copying the whole map.
func (f *Faidx) Entry(id string) (Entry, bool) {
	if f.IsFastq() {
		r, ok := f.FastqIndex[id]
		return r, ok
	}
	r, ok := f.Index[id]
	return r.entry(), ok
}

// entry expands a legacy FASTA row only for the duration of a lookup.
func (r Record) entry() Entry {
	return Entry{r.Name, r.Length, r.Start, r.BasesPerLine, r.BytesPerLine, 0}
}

// Entries iterates text index entries in unspecified order. Compact indexes
// store only hashes and cannot enumerate names.
func (f *Faidx) Entries() iter.Seq2[string, Entry] {
	return func(yield func(string, Entry) bool) {
		for name, r := range f.Index {
			if !yield(name, r.entry()) {
				return
			}
		}
		for name, r := range f.FastqIndex {
			if !yield(name, r) {
				return
			}
		}
	}
}

// IsCompact reports whether lookups use the binary index.
func (f *Faidx) IsCompact() bool { return f.source != nil && f.source.IsCompact() }

// Stream returns a seekable view of the uncompressed text for a text index.
// Size is an upper bound for BGZF. Compact and closed readers return nil.
func (f *Faidx) Stream() *io.SectionReader {
	if f.source == nil || f.source.Reader == nil || f.IsCompact() {
		return nil
	}
	return io.NewSectionReader(f.source.Reader, 0, f.source.Limit)
}

// SetCacheSize configures decoded BGZF cache bytes before queries. Zero disables it.
func (f *Faidx) SetCacheSize(bytes int) error {
	if f.source == nil || f.source.Reader == nil {
		return os.ErrClosed
	}
	return f.source.SetCacheSize(bytes)
}

// ErrPositionOutOfRange means that a requested base is outside the sequence.
var ErrPositionOutOfRange = errors.New("position out of range")

// SubSeq reads just the bases in a 1-based inclusive interval.
func (f *Faidx) SubSeq(id string, start, end int) ([]byte, error) {
	bases, _, err := f.read(id, start, end, true, false)
	return bases, err
}

// SubSeqNotCleaned retains line breaks, including the terminator of a
// complete line for legacy FASTA text indexes.
func (f *Faidx) SubSeqNotCleaned(id string, start, end int) ([]byte, error) {
	bases, _, err := f.read(id, start, end, false, false)
	return bases, err
}

// SubSeqWithQual reads bases and matching ASCII quality scores in one lookup.
// FASTA returns nil qualities. Negative coordinates count from the end.
func (f *Faidx) SubSeqWithQual(id string, start, end int) ([]byte, []byte, error) {
	return f.read(id, start, end, true, true)
}

// SubSeqWithQualNotCleaned also retains the original line breaks.
func (f *Faidx) SubSeqWithQualNotCleaned(id string, start, end int) ([]byte, []byte, error) {
	return f.read(id, start, end, false, true)
}

// Match holds one caller-owned interval in input orientation.
type Match struct {
	Seq  []byte // Unwrapped bases.
	Qual []byte // Corresponding ASCII scores, nil for FASTA.
}

// Matches yields every indexed occurrence of id in input order. Compact
// indexes retain duplicates, text indexes retain only the first record.
// Coordinates follow SubSeqWithQual and apply independently to each record.
// An absent ID yields nothing. A read error ends iteration after yielding
// the error. Finish iterating before closing the reader.
func (f *Faidx) Matches(id string, start, end int) iter.Seq2[Match, error] {
	return f.matches(id, start, end, true, true)
}

// read preserves the first-match behavior of the single-record methods.
func (f *Faidx) read(id string, start, end int, unwrap, withQual bool) ([]byte, []byte, error) {
	for m, err := range f.matches(id, start, end, unwrap, withQual) {
		return m.Seq, m.Qual, err
	}
	return nil, nil, ErrSeqNotExists
}

// textEntry validates the row before either reading or streaming it.
func (f *Faidx) textEntry(id string) (Entry, error) {
	r, ok := f.Entry(id)
	if !ok {
		return Entry{}, ErrSeqNotExists
	}
	if r.Length < 0 || f.IsFastq() && !r.validFastq() {
		return Entry{}, fmt.Errorf("invalid index record for %q", id)
	}
	return r, nil
}

// matches verifies original IDs before slicing any hash candidates.
func (f *Faidx) matches(id string, start, end int, unwrap, withQual bool) iter.Seq2[Match, error] {
	return func(yield func(Match, error) bool) {
		// A zero-value legacy Faidx behaves like an empty index.
		if f.source == nil {
			return
		}
		if f.source.Reader == nil {
			yield(Match{}, os.ErrClosed)
			return
		}
		if !f.IsCompact() {
			r, err := f.textEntry(id)
			if err != nil {
				if err != ErrSeqNotExists {
					yield(Match{}, err)
				}
				return
			}
			b, q, err := f.readSpan(r, nil, start, end, unwrap, withQual)
			yield(Match{b, q}, err)
			return
		}
		for data, err := range f.source.candidates(idHash(id)) {
			if err != nil {
				yield(Match{}, err)
				return
			}
			var m Match
			if f.IsFastq() {
				var r Entry
				r, err = compactFastq(data)
				if err == nil {
					if r.Name != id {
						continue
					}
					m.Seq, m.Qual, err = f.readSpan(r, data, start, end, unwrap, withQual)
				}
			} else {
				head, body, _ := bytes.Cut(bytes.TrimPrefix(data, []byte("\xef\xbb\xbf")), []byte{'\n'})
				if len(head) == 0 || head[0] != '>' {
					yield(Match{}, errors.New("invalid indexed FASTA record"))
					return
				}
				if string(parseHeadID(nil, head[1:])) != id {
					continue
				}
				m.Seq, err = compactSeq(body, start, end, unwrap)
			}
			if !yield(m, err) || err != nil {
				return
			}
		}
	}
}

// readSpan uses text offsets or offsets relative to a decoded FASTQ record.
func (f *Faidx) readSpan(r Entry, data []byte, start, end int, unwrap, withQual bool) (bases, qual []byte, err error) {
	id := r.Name
	start, end, ok := SubLocation(r.Length, start, end)
	if !ok || end < start {
		if withQual && f.IsFastq() {
			return []byte{}, []byte{}, nil
		}
		return []byte{}, nil, nil
	}
	withQual = withQual && f.IsFastq()
	if data != nil {
		first, last := r.position(start-1), r.position(end-1)
		stop := r.Start + last + 1
		bases = data[r.Start+first : stop : stop]
		if withQual {
			stop = r.QualStart + last + 1
			qual = data[r.QualStart+first : stop : stop]
		}
	} else {
		first, length, err := f.textSpan(r, start, end, withQual)
		if err != nil {
			return nil, nil, err
		}
		if length > math.MaxInt || withQual && length > math.MaxInt/2 {
			return nil, nil, fmt.Errorf("read %q: %w", id, io.ErrUnexpectedEOF)
		}
		size := int(length)
		extra := 0
		if !unwrap && !f.IsFastq() && end%r.BasesPerLine == 0 {
			extra = r.BytesPerLine - r.BasesPerLine
			// The last complete line may have a different terminator.
			if end == r.Length && extra > 0 && extra <= 2 {
				extra = 2
			}
			if extra > 2 || size > math.MaxInt-extra {
				return nil, nil, fmt.Errorf("invalid FASTA line width for %s", id)
			}
		}
		if withQual {
			buf := make([]byte, 2*size)
			bases, qual = buf[:size:size], buf[size:]
		} else {
			bases = make([]byte, size+extra)
		}
		n, err := f.source.Reader.ReadAt(bases, r.Start+first)
		if err != nil && !(err == io.EOF && n >= size) {
			return nil, nil, err
		}
		bases = bases[:n]
		if extra > 0 && end == r.Length {
			// Keep only the current line ending, never the next header.
			if size < n && bases[size] == '\r' {
				size++
			}
			if size < n && bases[size] == '\n' {
				size++
			}
			bases = bases[:size:size]
		}
		if withQual {
			if _, err = f.source.Reader.ReadAt(qual, r.QualStart+first); err != nil {
				return nil, nil, fmt.Errorf("read qualities %q: %w", id, err)
			}
		}
	}
	if unwrap {
		bases, qual = cleanSeq(bases), cleanSeq(qual)
		if len(bases) != end-start+1 || withQual && len(qual) != len(bases) {
			return nil, nil, fmt.Errorf("index does not match the file for %q", id)
		}
	}
	return bases, qual, nil
}

// textSpan checks line geometry before multiplying offsets. The returned
// relative offset and byte count include internal line breaks only.
func (f *Faidx) textSpan(r Entry, start, end int, withQual bool) (int64, int64, error) {
	limit := f.source.Limit
	if r.BasesPerLine <= 0 || r.BytesPerLine < r.BasesPerLine || r.Start < 0 || r.Start >= limit ||
		int64((end-1)/r.BasesPerLine) > (limit-r.Start-1)/int64(r.BytesPerLine) {
		return 0, 0, fmt.Errorf("invalid index for %q", r.Name)
	}
	first, last := r.position(start-1), r.position(end-1)
	if last < first || last >= limit-r.Start || withQual && last >= limit-r.QualStart {
		return 0, 0, fmt.Errorf("read %q: %w", r.Name, io.ErrUnexpectedEOF)
	}
	return first, last - first + 1, nil
}

// position converts a zero-based base position to a relative byte offset.
func (r Entry) position(pos int) int64 {
	return int64(pos) + int64(pos/r.BasesPerLine)*int64(r.BytesPerLine-r.BasesPerLine)
}

// cleanSeq removes internal line breaks in place.
func cleanSeq(data []byte) []byte {
	return stripByte(stripByte(data, '\n'), '\r')
}

// stripByte copies runs between delimiters and avoids writes on unwrapped input.
func stripByte(data []byte, delim byte) []byte {
	i := bytes.IndexByte(data, delim)
	if i < 0 {
		return data
	}
	out := data[:i]
	for rest := data[i+1:]; ; {
		n := bytes.IndexByte(rest, delim)
		if n < 0 {
			return append(out, rest...)
		}
		out = append(out, rest[:n]...)
		rest = rest[n+1:]
	}
}

// compactSeq clips a FASTA body with potentially irregular line wrapping.
func compactSeq(seq []byte, start, end int, clean bool) ([]byte, error) {
	if clean {
		seq = cleanSeq(seq)
	}
	n := len(seq)
	if !clean {
		n -= bytes.Count(seq, []byte{'\n'}) + bytes.Count(seq, []byte{'\r'})
	}
	start, end, ok := SubLocation(n, start, end)
	if !ok || end < start {
		return []byte{}, nil
	}
	if clean {
		return seq[start-1 : end], nil
	}
	first, pos := 0, 0
	for i, c := range seq {
		if c == '\n' || c == '\r' {
			continue
		}
		pos++
		if pos == start {
			first = i
		}
		if pos == end {
			return seq[first : i+1], nil
		}
	}
	return nil, errors.New("invalid FASTA record length")
}

// Seq retrieves the entire unwrapped sequence.
func (f *Faidx) Seq(chr string) ([]byte, error) { return f.SubSeq(chr, 1, -1) }

// SeqNotCleaned preserves internal line endings.
func (f *Faidx) SeqNotCleaned(chr string) ([]byte, error) { return f.SubSeqNotCleaned(chr, 1, -1) }

// Base returns a single base at a 1-based position. Negative positions count from the end.
func (f *Faidx) Base(chr string, pos int) (byte, error) {
	if pos == 0 {
		return ' ', ErrPositionOutOfRange
	}
	sequence, err := f.SubSeqNotCleaned(chr, pos, pos)
	if err != nil {
		return ' ', err
	}
	if len(sequence) == 0 {
		return ' ', ErrPositionOutOfRange
	}
	return sequence[0], nil
}

// Close releases all backing resources and is safe to call repeatedly.
func (f *Faidx) Close() error { return f.source.Close() }

/*
SubLocation is my sublocation strategy,
start, end and returned start and end are all 1-based

	1-based index    1 2 3 4 5 6 7 8 9 10

negative index    0-9-8-7-6-5-4-3-2-1

	   seq    A C G T N a c g t n
	   1:1    A
	   2:4      C G T
	 -4:-2                c g t
	 -4:-1                c g t n
	 -1:-1                      n
	  2:-2      C G T N a c g t
	  1:-1    A C G T N a c g t n
	  1:12    A C G T N a c g t n
	-12:-1    A C G T N a c g t n
*/
func SubLocation(length, start, end int) (int, int, bool) {
	if length == 0 {
		return 0, 0, false
	}
	if start < 1 {
		if start == 0 {
			start = 1
		} else if start < 0 {
			if end < 0 && start > end {
				return start, end, false
			}

			if start < -length {
				return start, end, false
			}
			start = length + start + 1
		}
	}
	if start > length {
		return start, end, false
	}

	if end > length {
		end = length
	}
	if end < 1 {
		if end == 0 {
			end = -1
		}
		end = length + end + 1
	}

	if start-1 > end {
		return start - 1, end, false
	}
	return start, end, true
}
