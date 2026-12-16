package fai

import (
	"bufio"
	"bytes"
	"errors"
	"fmt"
	"io"
	"math"
	"os"
	"regexp"
	"strconv"
	"strings"

	"github.com/shenwei356/bgzip"
)

const faiReaderSize = 64 << 10 // text index buffer size

// Record describes one five-column text index row.
type Record struct {
	Name         string // ID or full header used as key
	Length       int    // total number of bases
	Start        int64  // zero-based uncompressed offset of the first base
	BasesPerLine int    // bases per complete line
	BytesPerLine int    // bytes per complete line including line endings
}

// Index is FASTA index
type Index map[string]Record

// Entry is the common view of a text row. FASTA has no quality offset.
type Entry struct {
	Name         string // Indexed read ID.
	Length       int    // Number of bases.
	Start        int64  // Zero-based byte offset of the first base.
	BasesPerLine int    // Bases per complete line.
	BytesPerLine int    // Bytes per complete line, including LF or CRLF.
	QualStart    int64  // Zero-based byte offset of the first quality score.
}

// FastqIndex holds six-column rows. FASTA keeps its original smaller Record type.
type FastqIndex map[string]Entry

// validFastq checks the layout before any offset arithmetic or allocation.
func (r Entry) validFastq() bool {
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

// record projects an entry onto the five standard FASTA fields.
func (r Entry) record() Record {
	return Record{r.Name, r.Length, r.Start, r.BasesPerLine, r.BytesPerLine}
}

// Read loads a five-column FASTA index.
func Read(path string) (Index, error) {
	fa, _, err := readText(path, FASTA)
	return fa, err
}

// ReadFastq loads a six-column FASTQ index.
func ReadFastq(path string) (FastqIndex, error) {
	_, fq, err := readText(path, FASTQ)
	return fq, err
}

// readText enforces one row format throughout the index.
func readText(path string, format Format) (Index, FastqIndex, error) {
	if strings.HasSuffix(path, CompactExt) {
		return nil, nil, errors.New("use Open for compact indexes")
	}
	file, err := os.Open(path)
	if err != nil {
		return nil, nil, err
	}
	defer file.Close()
	// Estimate the number of rows from a bounded sample to avoid repeated
	// map growth. Cap the hint for files with highly variable header sizes.
	const sampleSize = 4 << 10
	const maxHint = 1 << 18 // at most 262,144 rows before observing actual names
	reader := bufio.NewReaderSize(file, sampleSize)
	hint := 0
	if info, err := file.Stat(); err == nil && info.Size() >= sampleSize {
		sample, err := reader.Peek(sampleSize)
		if err != nil && err != io.EOF {
			return nil, nil, fmt.Errorf("read %s: %w", path, err)
		}
		rows := bytes.Count(sample, []byte{'\n'})
		// Early offsets often have fewer digits. Reserve conservatively to
		// avoid overallocating the table, especially with two FASTQ offsets.
		estimate := info.Size() / sampleSize * int64(rows)
		hint = int(min(maxHint, estimate-estimate/4))
	}
	fa, fq := newMaps(format, hint)
	scanner := bufio.NewScanner(reader)
	scanner.Buffer(nil, math.MaxInt)
	for line := 1; scanner.Scan(); line++ {
		row := scanner.Bytes()
		if len(row) == 0 {
			continue
		}
		r, ok := parseRecord(row, format)
		if !ok {
			return nil, nil, fmt.Errorf("%s:%d: invalid %s index record", path, line, format)
		}
		if format == FASTQ {
			if _, exists := fq[r.Name]; !exists {
				fq[r.Name] = r
			}
		} else if _, exists := fa[r.Name]; !exists {
			fa[r.Name] = r.record()
		}
	}
	if err = scanner.Err(); err != nil {
		return nil, nil, fmt.Errorf("read %s: %w", path, err)
	}
	return fa, fq, nil
}

// parseRecord copies only the ID out of the scanner's reusable buffer.
func parseRecord(row []byte, format Format) (Entry, bool) {
	name, rest, ok := bytes.Cut(row, []byte{'\t'})
	if !ok {
		return Entry{}, false
	}
	var fields [5]int64
	nfields := 4
	if format == FASTQ {
		nfields++
	}
	for i := range nfields {
		field, tail, more := bytes.Cut(rest, []byte{'\t'})
		n, err := strconv.ParseInt(string(field), 10, 64)
		if err != nil || n < 0 || more != (i < nfields-1) {
			return Entry{}, false
		}
		fields[i], rest = n, tail
	}
	if fields[0] > math.MaxInt || fields[2] > math.MaxInt || fields[3] > math.MaxInt {
		return Entry{}, false
	}
	r := Entry{string(name), int(fields[0]), fields[1], int(fields[2]), int(fields[3]), fields[4]}
	return r, format == FASTA || r.validFastq()
}

// newMaps allocates only the table for the selected format.
func newMaps(format Format, hint int) (Index, FastqIndex) {
	if format == FASTQ {
		return nil, make(FastqIndex, hint)
	}
	return make(Index, hint), nil
}

// Create indexes FASTA with IDRegexp, retaining the original public API.
func Create(fileSeq, fileFai string) (Index, error) {
	re := IDRegexp
	if re != nil && re.String() == defaultIDRegexp {
		re = nil
	}
	idx, _, err := createText(fileSeq, fileFai, FASTA, re)
	return idx, err
}

// CreateWithFullHead uses complete FASTA headers as keys.
func CreateWithFullHead(fileSeq, fileFai string) (Index, error) {
	return CreateWithIDRegexp(fileSeq, fileFai, `^(.+)$`)
}

// CreateWithIDRegexp uses the first capturing group as the FASTA key.
func CreateWithIDRegexp(fileSeq, fileFai, pattern string) (Index, error) {
	re, err := compileID(pattern)
	if err != nil {
		return nil, err
	}
	idx, _, err := createText(fileSeq, fileFai, FASTA, re)
	return idx, err
}

// CreateFastq writes a FASTQ text index. An empty pattern selects the first word.
func CreateFastq(fileSeq, fileFai, pattern string) (FastqIndex, error) {
	if pattern == "" {
		pattern = defaultIDRegexp
	}
	re, err := compileID(pattern)
	if err != nil {
		return nil, err
	}
	_, idx, err := createText(fileSeq, fileFai, FASTQ, re)
	return idx, err
}

// compileID uses nil for fast first-word parsing.
func compileID(pattern string) (*regexp.Regexp, error) {
	if pattern == defaultIDRegexp {
		return nil, nil
	}
	re, err := regexp.Compile(pattern)
	if err != nil {
		return nil, fmt.Errorf("fail to compile idRegexp %q: %w", pattern, err)
	}
	if re.NumSubexp() == 0 {
		return nil, fmt.Errorf("regular expression must contain a capturing group for the ID; default: %s", defaultIDRegexp)
	}
	return re, nil
}

// emitRecord receives one complete record and its physical or virtual extent.
type emitRecord func(Entry, uint64, int64) error

// scanRecords shares block decoding and offsets while retaining the two grammars.
func scanRecords(f *os.File, compressed bool, blocks *bgzip.Index, format Format, re *regexp.Regexp, emit emitRecord) error {
	if format == FASTQ {
		b := fastqBuilder{idRegexp: re, emit: emit}
		if err := scan(f, compressed, blocks, b.writeChunk); err != nil {
			return err
		}
		return b.finish()
	}
	b := fastaBuilder{id: re, compact: blocks == nil, emit: emit}
	if err := scan(f, compressed, blocks, b.chunk); err != nil {
		return err
	}
	return b.finishInput()
}

// createText publishes rows and BGZF block boundaries after a successful scan.
func createText(fileSeq, path string, format Format, re *regexp.Regexp) (Index, FastqIndex, error) {
	if strings.HasSuffix(path, CompactExt) {
		return nil, nil, errors.New("use a text index path without .fai.bin")
	}
	f, compressed, err := openFile(fileSeq)
	if err != nil {
		return nil, nil, err
	}
	defer f.Close()
	if err = checkOutput(f, path, compressed); err != nil {
		return nil, nil, err
	}
	fa, fq := newMaps(format, 0)
	perm := os.FileMode(0666)
	if format == FASTQ {
		perm = 0600
	}
	var skipped uint64
	err = writeIndex(path, perm, func(w io.Writer) error {
		out := bufio.NewWriterSize(w, faiReaderSize)
		var blocks bgzip.Index
		emit := func(r Entry, _ uint64, _ int64) error {
			var duplicate bool
			if format == FASTQ {
				_, duplicate = fq[r.Name]
				if !duplicate {
					fq[r.Name] = r
				}
			} else {
				_, duplicate = fa[r.Name]
				if !duplicate {
					fa[r.Name] = r.record()
				}
			}
			if duplicate {
				skipped++
				if skipped == 1 {
					fmt.Fprintf(os.Stderr, "[fai warning] duplicate ID %q, keeping the first record\n", r.Name)
				}
				return nil
			}
			row := append(out.AvailableBuffer(), r.Name...)
			for _, n := range [...]int64{int64(r.Length), r.Start, int64(r.BasesPerLine), int64(r.BytesPerLine)} {
				row = strconv.AppendInt(append(row, '\t'), n, 10)
			}
			if format == FASTQ {
				row = strconv.AppendInt(append(row, '\t'), r.QualStart, 10)
			}
			_, err := out.Write(append(row, '\n'))
			return err
		}
		if err := scanRecords(f, compressed, &blocks, format, re, emit); err != nil {
			return err
		}
		if err := out.Flush(); err != nil {
			return err
		}
		if compressed {
			return writeGZI(fileSeq, &blocks)
		}
		return nil
	})
	if err != nil {
		return nil, nil, err
	}
	if skipped > 0 {
		fmt.Fprintf(os.Stderr, "[fai warning] skipped duplicate records: %d\n", skipped)
	}
	return fa, fq, nil
}

// CreateCompact builds a compact FASTA index.
func CreateCompact(fileSeq, path string) error { return createCompact(fileSeq, path, FASTA, runRows) }

// CreateCompactFastq builds a compact FASTQ index.
func CreateCompactFastq(fileSeq, path string) error {
	return createCompact(fileSeq, path, FASTQ, runRows)
}
