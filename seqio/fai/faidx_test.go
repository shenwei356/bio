package fai

import (
	"bytes"
	"errors"
	"fmt"
	"math"
	"os"
	"path/filepath"
	"reflect"
	"strings"
	"testing"

	"github.com/shenwei356/bio/seq"
	"github.com/shenwei356/bio/seqio/fastx"
)

func TestFastaReader(t *testing.T) {
	file := "seq.fa"
	idx, err := New(file)
	if err != nil {
		t.Errorf("failed to create faidx for %s: %s", file, err)
		return
	}

	// all sequences
	seqs, err := fastx.GetSeqs(file, nil, 4, 10, fastx.DefaultIDRegexp)
	if err != nil {
		t.Errorf("failed to read seqs: %v", err)
	}
	for _, rec := range seqs {
		seq, err := idx.Seq(string(rec.ID))
		checkErr(t, err)

		if !bytes.Equal(seq, rec.Seq.Seq) {
			t.Errorf("unmatched sequences %s: %s", rec.ID, seq)
		}
	}

	//

	chr := "cel-let-7"
	s, err := idx.Base(chr, 1)
	checkErr(t, err)
	if s != 'U' {
		t.Errorf("unmatched sequences %s: %s", chr, []byte{s})
	}

	chr = "blank"
	seq, err := idx.Seq(chr)
	checkErr(t, err)
	if string(seq) != "" {
		t.Errorf("unmatched sequences %s: %s", chr, seq)
	}

	chr = "cel-mir-2"
	seq, err = idx.Seq(chr)
	checkErr(t, err)
	if string(seq) != "UAAACAGUAUACAGAAAGCCAUCAAAGC" {
		t.Errorf("unmatched sequences %s: %s", chr, seq)
	}

	start, end := 15, 19
	seq, err = idx.SubSeq(chr, start, end)
	checkErr(t, err)
	if string(seq) != "AAAGC" {
		t.Errorf("unmatched sequences %s from %d to %d: %s", chr, start, end, seq)
	}

	start, end = -3, -1
	seq, err = idx.SubSeq(chr, start, end)
	checkErr(t, err)
	if string(seq) != "AGC" {
		t.Errorf("unmatched sequences %s from %d to %d: %s", chr, start, end, seq)
	}

	start, end = 1, -1
	seq, err = idx.SubSeq(chr, start, end)
	checkErr(t, err)
	if string(seq) != "UAAACAGUAUACAGAAAGCCAUCAAAGC" {
		t.Errorf("unmatched sequences %s from %d to %d: %s", chr, start, end, seq)
	}

	start, end = 2, -2
	seq, err = idx.SubSeq(chr, start, end)
	checkErr(t, err)
	if string(seq) != "AAACAGUAUACAGAAAGCCAUCAAAG" {
		t.Errorf("unmatched sequences %s from %d to %d: %s", chr, start, end, seq)
	}

	start, end = 20, -2
	seq, err = idx.SubSeq(chr, start, end)
	checkErr(t, err)
	if string(seq) != "CAUCAAAG" {
		t.Errorf("unmatched sequences %s from %d to %d: %s", chr, start, end, seq)
	}

	start, end = 50, -2
	seq, err = idx.SubSeq(chr, start, end)
	checkErr(t, err)
	if string(seq) != "" {
		t.Errorf("unmatched sequences %s from %d to %d: %s", chr, start, end, seq)
	}

	chr = "seq"
	seq, err = idx.Seq(chr)
	checkErr(t, err)
	if string(seq) != "ACTGACTG" {
		t.Errorf("unmatched sequences %s: %s", chr, seq)
	}

	err = idx.Close()
	if err != nil {
		t.Errorf("fail to close faidx: %v", err)
	}
}

func TestFastaReaderNotMapWholeFile(t *testing.T) {
	MapWholeFile = false
	TestFastaReader(t)
	MapWholeFile = true
}

func TestFastaReader2NotMapWholeFile(t *testing.T) {
	MapWholeFile = false
	TestFastaReader2(t)
	MapWholeFile = true
}

func checkErr(t *testing.T, err error) {
	if err != nil {
		t.Error(err)
	}
}

func TestFastaReader2(t *testing.T) {
	file := "seq2.fa"
	idx, err := New(file)
	if err != nil {
		t.Errorf("failed to create faidx for %s: %s", file, err)
		return
	}

	seqs, err := fastx.GetSeqs(file, nil, 4, 10, fastx.DefaultIDRegexp)
	if err != nil {
		t.Errorf("failed to read seqs: %v", err)
	}
	for _, rec := range seqs {
		seq, err := idx.Seq(string(rec.ID))
		checkErr(t, err)

		if !bytes.Equal(seq, rec.Seq.Seq) {
			t.Errorf("unmatched sequences %s: %s", rec.ID, seq)
		}
	}

	err = idx.Close()
	if err != nil {
		t.Errorf("fail to close faidx: %v", err)
	}
}

func TestBaseOutOfRangeReturnsError(t *testing.T) {
	idx, err := New("seq.fa")
	if err != nil {
		t.Fatal(err)
	}
	defer idx.Close()

	for _, pos := range []int{0, 1 << 20} {
		if _, err := idx.Base("cel-let-7", pos); !errors.Is(err, ErrPositionOutOfRange) {
			t.Fatalf("Base(%d) returned %v, want ErrPositionOutOfRange", pos, err)
		}
	}
}

func TestCloseIsIdempotent(t *testing.T) {
	idx, err := New("seq.fa")
	if err != nil {
		t.Fatal(err)
	}
	if err := idx.Close(); err != nil {
		t.Fatal(err)
	}
	if err := idx.Close(); err != nil {
		t.Fatalf("second Close returned %v", err)
	}
}

func TestFaidxKeepsItsConfiguredAccessMode(t *testing.T) {
	previous := MapWholeFile
	MapWholeFile = false
	idx, err := New("seq.fa")
	MapWholeFile = true
	defer func() { MapWholeFile = previous }()
	if err != nil {
		t.Fatal(err)
	}
	defer idx.Close()

	base, err := idx.Base("cel-let-7", 1)
	if err != nil {
		t.Fatal(err)
	}
	if base != 'U' {
		t.Fatalf("Base returned %q, want U", base)
	}
}

func TestCreateWithIDRegexpDoesNotChangeDefault(t *testing.T) {
	tmpDir := t.TempDir()
	fasta := filepath.Join(tmpDir, "input.fa")
	if err := os.WriteFile(fasta, []byte(">id description\nACGT\n"), 0o600); err != nil {
		t.Fatal(err)
	}

	custom, err := CreateWithFullHead(fasta, filepath.Join(tmpDir, "custom.fai"))
	if err != nil {
		t.Fatal(err)
	}
	if _, ok := custom["id description"]; !ok {
		t.Fatalf("custom index did not contain the full header: %v", custom)
	}

	standard, err := Create(fasta, filepath.Join(tmpDir, "standard.fai"))
	if err != nil {
		t.Fatal(err)
	}
	if _, ok := standard["id"]; !ok {
		t.Fatalf("custom regexp leaked into default Create: %v", standard)
	}
}

func TestCreateRejectsRegexpWithoutCapture(t *testing.T) {
	tmpDir := t.TempDir()
	fasta := filepath.Join(tmpDir, "input.fa")
	if err := os.WriteFile(fasta, []byte(">id\nACGT\n"), 0o600); err != nil {
		t.Fatal(err)
	}

	if _, err := CreateWithIDRegexp(fasta, filepath.Join(tmpDir, "input.fai"), `^\S+`); err == nil {
		t.Fatal("accepted ID regexp without a capturing group")
	}
}

// TestFaidxEmptyAndLeadingInput checks creation, index reloading, and sequence access.
func TestFaidxEmptyAndLeadingInput(t *testing.T) {
	previous := MapWholeFile
	defer func() { MapWholeFile = previous }()
	for _, test := range []struct {
		name, input, id, sequence string
		count                     int
		invalid                   bool
	}{
		{name: "zero bytes"},
		{name: "one newline", input: "\n"},
		{name: "multiple newlines", input: "\n\n\n"},
		{name: "newlines across buffers", input: strings.Repeat("\n", faiReaderSize+1)},
		{name: "space", input: " ", invalid: true},
		{name: "space and newline", input: " \n", invalid: true},
		{name: "tab", input: "\t", invalid: true},
		{name: "tab and newline", input: "\t\n", invalid: true},
		{name: "CRLF", input: "\r\n", invalid: true},
		{name: "carriage return", input: "\r", invalid: true},
		{name: "space after newlines", input: "\n\n \n", invalid: true},
		{name: "space across buffers", input: strings.Repeat("\n", faiReaderSize) + " ", invalid: true},
		{name: "sequence without header", input: "ACGT\n", invalid: true},
		{name: "BOM only", input: "\xef\xbb\xbf"},
		{name: "BOM and newlines", input: "\xef\xbb\xbf\n\n"},
		{name: "BOM and bare header", input: "\xef\xbb\xbf>", count: 1},
		{name: "BOM", input: "\xef\xbb\xbf>id\nACGT\n", id: "id", sequence: "ACGT", count: 1},
		{name: "BOM after newline", input: "\n\xef\xbb\xbf>id\nACGT\n", invalid: true},
		{name: "indented header", input: " >id\nACGT\n", invalid: true},
		{name: "CRLF before header", input: "\r\n>id\nACGT\n", invalid: true},
		{name: "FASTQ", input: "@id\nACGT\n+\n!!!!\n", invalid: true},
		{name: "FASTQ after newlines", input: "\n\n@id\nACGT\n+\n!!!!\n", invalid: true},
		{name: "bare header", input: ">", count: 1},
		{name: "empty record", input: ">\n", count: 1},
		{name: "duplicate empty IDs", input: ">\n>\n", count: 1},
		{name: "empty record after newlines", input: "\n\n>", count: 1},
		{name: "header without final newline", input: ">id", id: "id", count: 1},
		{name: "last header without final newline", input: ">first\nAA\n>id", id: "id", count: 2},
		{name: "empty sequence", input: ">id\n", id: "id", count: 1},
		{name: "empty ID", input: ">\nACGT\n", sequence: "ACGT", count: 1},
		{name: "leading newlines", input: "\n\n>id\nACGT\n", id: "id", sequence: "ACGT", count: 1},
		{name: "header across buffers", input: strings.Repeat("\n", faiReaderSize+1) + ">id\nACGT\n", id: "id", sequence: "ACGT", count: 1},
		{name: "sequence without final newline", input: ">id\nACGT", id: "id", sequence: "ACGT", count: 1},
		{name: "sequence ending in CR", input: ">id\nACGT\r", id: "id", sequence: "ACGT", count: 1},
		{name: "wrapped sequence without final newline", input: ">id\nAC\nGT", id: "id", sequence: "ACGT", count: 1},
		{name: "trailing empty lines", input: ">id\nACGT\n\n\n", id: "id", sequence: "ACGT", count: 1},
		{name: "CRLF record", input: ">id\r\nACGT\r\n", id: "id", sequence: "ACGT", count: 1},
		{name: "comment lines", input: ";comment\n;~key: value\n;\n>id\nACGT\n", id: "id", sequence: "ACGT", count: 1},
		{name: "comment lines and newlines", input: "\n;comment\n\n>id\nAC\nGT\n", id: "id", sequence: "ACGT", count: 1},
		{name: "comment across buffers", input: ";" + strings.Repeat("x", faiReaderSize+1) + "\n>id\nACGT\n", id: "id", sequence: "ACGT", count: 1},
		{name: "comment only", input: ";comment\n"},
		{name: "comment without final newline", input: ";comment"},
		{name: "comment before FASTQ", input: ";comment\n@id\nACGT\n+\n!!!!\n", invalid: true},
		{name: "record markers in comment", input: ";>@not-a-record\n>id\nACGT\n", id: "id", sequence: "ACGT", count: 1},
		{name: "BOM and CRLF comments", input: "\xef\xbb\xbf;comment\r\n;~key: value\r\n>id\r\nACGT\r\n", id: "id", sequence: "ACGT", count: 1},
		{name: "comment LF at buffer end", input: ";" + strings.Repeat("x", faiReaderSize-2) + "\n>id\nACGT\n", id: "id", sequence: "ACGT", count: 1},
		{name: "comment LF at buffer start", input: ";" + strings.Repeat("x", faiReaderSize-1) + "\n>id\nACGT\n", id: "id", sequence: "ACGT", count: 1},
		{name: "comment CRLF across buffers", input: ";" + strings.Repeat("x", faiReaderSize-2) + "\r\n>id\nACGT\n", id: "id", sequence: "ACGT", count: 1},
		{name: "indented comment", input: " ;comment\n>id\nACGT\n", invalid: true},
		{name: "tab after comment", input: ";comment\n\t>id\nACGT\n", invalid: true},
		{name: "CRLF blank after comment", input: ";comment\n\r\n>id\nACGT\n", invalid: true},
		{name: "comment after header is sequence", input: ">id\nACGT\n;mid\n", id: "id", sequence: "ACGT;mid", count: 1},
	} {
		t.Run(test.name, func(t *testing.T) {
			for _, mapWholeFile := range []bool{true, false} {
				MapWholeFile = mapWholeFile
				fasta := filepath.Join(t.TempDir(), "input.fa")
				if err := os.WriteFile(fasta, []byte(test.input), 0o600); err != nil {
					t.Fatal(err)
				}
				// The second New must behave the same when an index already exists.
				for attempt := 0; attempt < 2; attempt++ {
					idx, err := New(fasta)
					if test.invalid {
						if err == nil {
							idx.Close()
							t.Fatal("accepted invalid FASTA input")
						}
						if _, err := os.Stat(fasta + ".fai"); !os.IsNotExist(err) {
							t.Fatalf("failed creation left an index: %v", err)
						}
						continue
					}
					if err != nil {
						t.Fatal(err)
					}
					func() {
						defer idx.Close()
						if len(idx.Index) != test.count {
							t.Fatalf("got %d records, want %d", len(idx.Index), test.count)
						}
						reloaded, err := Read(fasta + ".fai")
						if err != nil {
							t.Fatal(err)
						}
						if !reflect.DeepEqual(idx.Index, reloaded) {
							t.Fatalf("reloaded index differs: %v != %v", reloaded, idx.Index)
						}
						if test.count == 0 {
							if _, err := idx.Seq("missing"); !errors.Is(err, ErrSeqNotExists) {
								t.Fatalf("empty index query returned %v", err)
							}
							return
						}
						sequence, err := idx.Seq(test.id)
						if err != nil || string(sequence) != test.sequence {
							t.Fatalf("got sequence=%q error=%v, want %q", sequence, err, test.sequence)
						}
						if idx.Index[test.id].Length != len(test.sequence) {
							t.Fatalf("incorrect sequence length: %+v", idx.Index[test.id])
						}
						if len(test.sequence) > 0 {
							base, err := idx.Base(test.id, 1)
							if err != nil || base != test.sequence[0] {
								t.Fatalf("got first base=%q error=%v", base, err)
							}
						}
					}()
				}
			}
		})
	}
}

// TestFaidxLeadingCommentOffsets checks absolute offsets and access across wrapped lines.
func TestFaidxLeadingCommentOffsets(t *testing.T) {
	previous := MapWholeFile
	defer func() { MapWholeFile = previous }()
	for _, mapWholeFile := range []bool{true, false} {
		MapWholeFile = mapWholeFile
		prefix := "\xef\xbb\xbf;~source: example\r\n;" + strings.Repeat("x", faiReaderSize) + "\r\n"
		first := ">id\r\nACGT\r\nTGCA\r\n"
		input := prefix + first + ">next\nTT\n"
		file := filepath.Join(t.TempDir(), "input.fa")
		if err := os.WriteFile(file, []byte(input), 0o600); err != nil {
			t.Fatal(err)
		}
		// Check both a new index and the same index loaded from disk.
		for attempt := 0; attempt < 2; attempt++ {
			idx, err := New(file)
			if err != nil {
				t.Fatal(err)
			}
			func() {
				defer idx.Close()
				want := Index{
					"id":   {Name: "id", Length: 8, Start: int64(len(prefix) + len(">id\r\n")), BasesPerLine: 4, BytesPerLine: 6},
					"next": {Name: "next", Length: 2, Start: int64(len(prefix) + len(first) + len(">next\n")), BasesPerLine: 2, BytesPerLine: 3},
				}
				if !reflect.DeepEqual(idx.Index, want) {
					t.Fatalf("mapWholeFile=%v attempt=%d: index = %+v, want %+v", mapWholeFile, attempt, idx.Index, want)
				}
				got, err := idx.SubSeq("id", 3, 6)
				if err != nil || string(got) != "GTTG" {
					t.Fatalf("cross-line subsequence = %q, error = %v", got, err)
				}
				got, err = idx.Seq("next")
				if err != nil || string(got) != "TT" {
					t.Fatalf("second sequence = %q, error = %v", got, err)
				}
			}()
		}
	}
}

func TestCreateHandlesCRLFAndTrailingEmptyLines(t *testing.T) {
	tmpDir := t.TempDir()
	fasta := filepath.Join(tmpDir, "input.fa")
	content := []byte(">id description\r\nACGT\r\nAC\r\n\r\n>next\nTT\n")
	if err := os.WriteFile(fasta, content, 0o600); err != nil {
		t.Fatal(err)
	}

	index, err := Create(fasta, filepath.Join(tmpDir, "input.fai"))
	if err != nil {
		t.Fatal(err)
	}
	record := index["id"]
	if record.Length != 6 || record.Start != 17 || record.BasesPerLine != 4 || record.BytesPerLine != 6 {
		t.Fatalf("unexpected CRLF index record: %+v", record)
	}
	next := index["next"]
	if next.Length != 2 || next.Start != 35 || next.BasesPerLine != 2 || next.BytesPerLine != 3 {
		t.Fatalf("unexpected second index record: %+v", next)
	}
}

func TestCreateKeepsBlankRecordLineWidthsCompatible(t *testing.T) {
	tmpDir := t.TempDir()
	fasta := filepath.Join(tmpDir, "input.fa")
	if err := os.WriteFile(fasta, []byte(">id\nACGT\n>blank\n"), 0o600); err != nil {
		t.Fatal(err)
	}

	index, err := Create(fasta, filepath.Join(tmpDir, "input.fai"))
	if err != nil {
		t.Fatal(err)
	}
	blank := index["blank"]
	if blank.Length != 0 || blank.BasesPerLine != 4 || blank.BytesPerLine != 5 {
		t.Fatalf("unexpected blank index record: %+v", blank)
	}
}

func TestCreateValidatesLineWidths(t *testing.T) {
	for _, test := range []struct {
		name    string
		content string
		valid   bool
	}{
		{"repeated short width", ">x\nACGT\nAA\nCG\n", false},
		{"unterminated short width after short line", ">x\nACGT\nAA\nCG", false},
		{"long unterminated tail", ">x\nAC\nGTT", false},
		{"same bytes but different base counts", ">x\nACGT\nAAC\r\nTG\n", false},
		{"internal blank", ">x\nACGT\n\nTG", false},
		{"short final width", ">x\nACGT\nAA", true},
		{"increasing width", ">id\nAA\nAAAA\n", false},
		{"two width transitions", ">id\nAAAA\nAA\nA\n", false},
		{"invalid width after a complete record", ">first\nAA\n>id\nAA\nAAAA\n", false},
		{"trailing empty lines", ">id\nAAAA\nAA\n\n\n", true},
	} {
		t.Run(test.name, func(t *testing.T) {
			tmpDir := t.TempDir()
			fasta := filepath.Join(tmpDir, "input.fa")
			if err := os.WriteFile(fasta, []byte(test.content), 0o600); err != nil {
				t.Fatal(err)
			}
			_, err := Create(fasta, filepath.Join(tmpDir, "input.fai"))
			if test.valid && err != nil {
				t.Fatalf("valid line widths returned %v", err)
			}
			if !test.valid && (err == nil || !strings.Contains(err.Error(), "different line length")) {
				t.Fatalf("invalid line widths returned %v", err)
			}
			if !test.valid {
				if _, err := os.Stat(filepath.Join(tmpDir, "input.fai")); !os.IsNotExist(err) {
					t.Fatalf("invalid line widths left an incomplete index: %v", err)
				}
			}
		})
	}
}

func TestCreateHandlesLinesLargerThanReaderBuffer(t *testing.T) {
	tmpDir := t.TempDir()
	fasta := filepath.Join(tmpDir, "input.fa")
	description := strings.Repeat("x", 70<<10)
	sequence := strings.Repeat("ACGT", 20<<10)
	header := ">id " + description + "\n"
	if err := os.WriteFile(fasta, []byte(header+sequence+"\nACGT\n"), 0o600); err != nil {
		t.Fatal(err)
	}

	index, err := Create(fasta, filepath.Join(tmpDir, "input.fai"))
	if err != nil {
		t.Fatal(err)
	}
	record := index["id"]
	if record.Length != len(sequence)+4 || record.Start != int64(len(header)) || record.BasesPerLine != len(sequence) || record.BytesPerLine != len(sequence)+1 {
		t.Fatalf("unexpected long-line index record: %+v", record)
	}
}

// Exercise the same boundaries with plain ReadAt, mmap and BGZF access.
func TestFastqRegions(t *testing.T) {
	const data = "@r\r\nACGT\r\nTGCA\r\nAA\r\n+r\r\n!+@2\r\n@345\r\n+7"
	for _, mode := range []string{"readat", "mmap", "bgzf", "plain-compact", "bgzf-compact"} {
		t.Run(mode, func(t *testing.T) {
			path := filepath.Join(t.TempDir(), "reads.fq")
			if mode == "bgzf" || mode == "bgzf-compact" {
				writeBGZF(t, path, data)
			} else {
				writeFile(t, path, data)
			}
			ext := ".fai"
			if mode == "plain-compact" || mode == "bgzf-compact" {
				ext = ".fai.bin"
			}
			f, err := Open(path, Options{IndexFile: path + ext, NoMmap: mode != "mmap"})
			if err != nil {
				t.Fatal(err)
			}
			defer f.Close()
			for _, tc := range []struct {
				start, end   int
				bases, quals string
			}{
				{1, -1, "ACGTTGCAAA", "!+@2@345+7"},
				{4, 5, "TT", "2@"}, {2, 8, "CGTTGCA", "+@2@345"},
				{0, 0, "ACGTTGCAAA", "!+@2@345+7"}, {-4, -2, "CAA", "45+"},
				{8, 20, "AAA", "5+7"}, {2, -3, "CGTTGCA", "+@2@345"},
				{11, 14, "", ""}, {-11, -1, "", ""}, {2, 1, "", ""}, {math.MinInt, -1, "", ""},
			} {
				s, q, err := f.SubSeqWithQual("r", tc.start, tc.end)
				if err != nil || string(s) != tc.bases || string(q) != tc.quals {
					t.Errorf("%d:%d = %q %q %v", tc.start, tc.end, s, q, err)
				}
			}
			s, q, err := f.SubSeqWithQualNotCleaned("r", 4, 8)
			if err != nil || string(s) != "T\r\nTGCA" || string(q) != "2\r\n@345" {
				t.Fatalf("raw: %q %q %v", s, q, err)
			}
			if _, _, err := f.SubSeqWithQual("unknown", 1, -1); !errors.Is(err, ErrSeqNotExists) {
				t.Fatalf("unknown read: %v", err)
			}
			if s, q, err := f.SubSeqWithQual("r", -1, -1); err != nil || string(s) != "A" || string(q) != "7" {
				t.Fatalf("last base: %q %q %v", s, q, err)
			}
			// The caller can reverse-complement in place without changing future reads.
			s, q, err = f.SubSeqWithQual("r", 2, 6)
			if err != nil {
				t.Fatal(err)
			}
			read := (&seq.Seq{Alphabet: seq.DNA, Seq: s, Qual: q}).RevComInplace()
			if string(read.Seq) != "CAACG" || string(read.Qual) != "3@2@+" {
				t.Fatalf("reverse complement: %q %q", read.Seq, read.Qual)
			}
			if s, q, err := f.SubSeqWithQual("r", 1, -1); err != nil || string(s) != "ACGTTGCAAA" || string(q) != "!+@2@345+7" {
				t.Fatalf("re-read: %q %q %v", s, q, err)
			}
			if err := f.Close(); err != nil {
				t.Fatal(err)
			}
			if err := f.Close(); err != nil {
				t.Fatal(err)
			}
			if _, _, err := f.SubSeqWithQual("r", 1, -1); !errors.Is(err, os.ErrClosed) {
				t.Fatalf("closed reader: %v", err)
			}
		})
	}
}

func TestFastqStaleIndex(t *testing.T) {
	for _, data := range []string{"@r\nAC\n+\n!", "@r\nAC\n+r\n!!\n"} {
		path := filepath.Join(t.TempDir(), "reads.fq")
		writeFile(t, path, data)
		writeFile(t, path+".fai", "r\t2\t3\t2\t3\t8\n")
		f, err := Open(path, Options{Format: FASTQ, IndexFile: path + ".fai"})
		if err != nil {
			t.Fatal(err)
		}
		if s, q, err := f.SubSeqWithQual("r", 1, -1); err == nil || s != nil || q != nil {
			t.Fatalf("stale index: %q %q %v", s, q, err)
		}
		f.Close()
	}
}

func TestFastqEmpty(t *testing.T) {
	path := filepath.Join(t.TempDir(), "empty.fq")
	writeFile(t, path, "")
	f, err := Open(path, Options{Format: FASTQ, IndexFile: path + ".fai"})
	if err != nil {
		t.Fatal(err)
	}
	defer f.Close()
	if !f.IsFastq() || f.FastqIndex == nil || len(f.FastqIndex) != 0 || readFile(t, path+".fai") != "" {
		t.Fatal("expected an empty index")
	}
}

// TestMatches checks per-record coordinates, reusable iterators and legacy first-match access.
func TestMatches(t *testing.T) {
	path := filepath.Join(t.TempDir(), "reads.fa")
	writeFile(t, path, ">r\nAC\nGT\n>s\nA\n>r\nCA\n")
	for _, ext := range []string{".fai", CompactExt} {
		f, err := Open(path, Options{IndexFile: path + ext})
		if err != nil {
			t.Fatal(err)
		}
		if b, err := f.SubSeq("r", -2, -1); err != nil || string(b) != "GT" {
			t.Fatalf("first: %q %v", b, err)
		}
		matches := f.Matches("r", -2, -1)
		for range 2 {
			var got []string
			for m, err := range matches {
				if err != nil || m.Qual != nil {
					t.Fatalf("FASTA match: %v %v", m, err)
				}
				got = append(got, string(m.Seq))
				m.Seq[0] = 'N'
			}
			want := []string{"GT"}
			if f.IsCompact() {
				want = append(want, "CA")
			}
			if !reflect.DeepEqual(got, want) {
				t.Fatalf("%s: %v, want %v", ext, got, want)
			}
		}
		if err := f.Close(); err != nil {
			t.Fatal(err)
		}
		var closed []error
		for _, err := range matches {
			closed = append(closed, err)
		}
		if len(closed) != 1 || !errors.Is(closed[0], os.ErrClosed) {
			t.Fatalf("closed iterator: %v", closed)
		}
	}
}

// TestIrregularFASTA checks the last base that a constant-stride index would misplace.
func TestIrregularFASTA(t *testing.T) {
	path := filepath.Join(t.TempDir(), "ref.fa")
	writeBGZF(t, path, ">x\nACGT\nAA\nCG\n")
	if _, err := Create(path, path+".fai"); err == nil {
		t.Error("built a fixed-width index for irregular lines")
	}
	f, err := Open(path, Options{IndexFile: path + CompactExt})
	if err != nil {
		t.Fatal(err)
	}
	defer f.Close()
	if base, err := f.Base("x", -1); err != nil || base != 'G' {
		t.Fatalf("last base: %q %v", base, err)
	}
}

// TestRawFinalLine preserves the last terminator without including the next header.
func TestRawFinalLine(t *testing.T) {
	for _, eol := range []string{"\n", "\r\n"} {
		last := "\n"
		if eol == last {
			last = "\r\n"
		}
		path := filepath.Join(t.TempDir(), "ref.fa")
		want := "AC" + eol + "GT" + last
		writeFile(t, path, ">x\n"+want+">y\nT\n")
		f, err := New(path)
		if err != nil {
			t.Fatal(err)
		}
		got, err := f.SeqNotCleaned("x")
		f.Close()
		if err != nil || string(got) != want {
			t.Fatalf("raw length %d, want %d: %v", len(got), len(want), err)
		}
	}
}

// BenchmarkQueries retrieves 80 bases from 8,192 records in a fixed, nonsequential order.
func BenchmarkQueries(b *testing.B) {
	for _, compact := range []bool{false, true} {
		for _, fq := range []bool{false, true} {
			name := "FASTA"
			if fq {
				name = "FASTQ"
			}
			ext := ".fai"
			if compact {
				ext = CompactExt
			}
			b.Run(name+ext, func(b *testing.B) {
				const n = 8192
				ids := make([]string, n)
				seq := bytes.Repeat([]byte("ACGT"), 38)
				qual := bytes.Repeat([]byte("!@+#"), 38)
				var data bytes.Buffer
				for i := range ids {
					ids[i] = fmt.Sprintf("r%d", i)
					if fq {
						fmt.Fprintf(&data, "@%s\n%s\n+\n%s\n", ids[i], seq, qual)
					} else {
						fmt.Fprintf(&data, ">%s\n%s\n", ids[i], seq)
					}
				}
				path := filepath.Join(b.TempDir(), "input")
				if err := os.WriteFile(path, data.Bytes(), 0600); err != nil {
					b.Fatal(err)
				}
				f, err := Open(path, Options{IndexFile: path + ext})
				if err != nil {
					b.Fatal(err)
				}
				defer f.Close()
				b.ReportAllocs()
				i := 0
				for b.Loop() {
					i = (i + 2017) % n
					s, q, err := f.SubSeqWithQual(ids[i], 21, 100)
					if err != nil || !bytes.Equal(s, seq[20:100]) || (fq && !bytes.Equal(q, qual[20:100])) || (!fq && q != nil) {
						b.Fatal("incorrect interval", err)
					}
				}
			})
		}
	}
}

// BenchmarkWrappedFASTA reads 1,080,000 bases wrapped at 60 bases per line.
func BenchmarkWrappedFASTA(b *testing.B) {
	path := filepath.Join(b.TempDir(), "ref.fa")
	seq := bytes.Repeat([]byte("AGTC"), 15)
	raw := bytes.Repeat(append(seq, '\n'), 18000)
	if err := os.WriteFile(path, append([]byte(">x\n"), raw...), 0600); err != nil {
		b.Fatal(err)
	}
	f, err := Open(path, Options{})
	if err != nil {
		b.Fatal(err)
	}
	defer f.Close()
	want := bytes.Repeat(seq, 18000)
	b.SetBytes(int64(len(want)))
	b.ReportAllocs()
	for b.Loop() {
		s, err := f.Seq("x")
		if err != nil || !bytes.Equal(s, want) {
			b.Fatal("incorrect interval", err)
		}
	}
}

// TestZeroFaidx checks the original empty-index behavior before opening a source.
func TestZeroFaidx(t *testing.T) {
	var f Faidx
	if _, err := f.Seq("missing"); err != ErrSeqNotExists {
		t.Fatalf("zero reader: %v", err)
	}
	if f.IsCompact() || f.Stream() != nil || f.Close() != nil {
		t.Fatal("zero reader has a backing source")
	}
}

// TestEmptyInterval checks that valid empty results stay distinct from missing IDs.
func TestEmptyInterval(t *testing.T) {
	path := filepath.Join(t.TempDir(), "empty.fa")
	writeFile(t, path, ">empty\n>x\nAC\n")
	for _, ext := range []string{".fai", CompactExt} {
		f, err := Open(path, Options{IndexFile: path + ext})
		if err != nil {
			t.Fatal(err)
		}
		defer f.Close()
		for _, id := range []string{"empty", "x"} {
			s, err := f.SubSeq(id, 3, -1)
			if err != nil || s == nil || len(s) != 0 {
				t.Errorf("%s %s: expected non-nil empty sequence, got %#v, %v", ext, id, s, err)
			}
			raw, err := f.SubSeqNotCleaned(id, 3, -1)
			if err != nil || raw == nil || len(raw) != 0 {
				t.Errorf("%s %s: expected non-nil empty raw sequence, got %#v, %v", ext, id, raw, err)
			}
		}
	}
}
