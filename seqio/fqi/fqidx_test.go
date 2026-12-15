package fqi

import (
	"errors"
	"math"
	"os"
	"path/filepath"
	"testing"

	"github.com/shenwei356/bio/seq"
)

// Exercise the same boundaries with plain ReadAt, mmap and BGZF access.
func TestFqidxRegions(t *testing.T) {
	const data = "@r\r\nACGT\r\nTGCA\r\nAA\r\n+r\r\n!+@2\r\n@345\r\n+7"
	prev := MapWholeFile
	defer func() { MapWholeFile = prev }()
	for _, mode := range []string{"readat", "mmap", "bgzf", "plain-fqi", "bgzf-fqi"} {
		t.Run(mode, func(t *testing.T) {
			MapWholeFile = mode == "mmap"
			path := filepath.Join(t.TempDir(), "reads.fq")
			if mode == "bgzf" || mode == "bgzf-fqi" {
				writeBGZF(t, path, data)
			} else {
				writeFile(t, path, data)
			}
			ext := ".fai"
			if mode == "plain-fqi" || mode == "bgzf-fqi" {
				ext = ".fqi"
			}
			f, err := NewWithCustomExt(path, path+ext)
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
				s, q, err := f.SubSeq("r", tc.start, tc.end)
				if err != nil || string(s) != tc.bases || string(q) != tc.quals {
					t.Errorf("%d:%d = %q %q %v", tc.start, tc.end, s, q, err)
				}
			}
			s, q, err := f.SubSeqNotCleaned("r", 4, 8)
			if err != nil || string(s) != "T\r\nTGCA" || string(q) != "2\r\n@345" {
				t.Fatalf("raw: %q %q %v", s, q, err)
			}
			if _, _, err := f.Seq("unknown"); !errors.Is(err, ErrSeqNotExists) {
				t.Fatalf("unknown read: %v", err)
			}
			for _, pos := range []int{-11, 0, 11} {
				if _, _, err := f.Base("r", pos); !errors.Is(err, ErrPositionOutOfRange) {
					t.Fatalf("position %d: %v", pos, err)
				}
			}
			if s, q, err := f.Base("r", -1); err != nil || s != 'A' || q != '7' {
				t.Fatalf("last base: %c %c %v", s, q, err)
			}
			// The caller can reverse-complement in place without changing future reads.
			s, q, err = f.SubSeq("r", 2, 6)
			if err != nil {
				t.Fatal(err)
			}
			read := (&seq.Seq{Alphabet: seq.DNA, Seq: s, Qual: q}).RevComInplace()
			if string(read.Seq) != "CAACG" || string(read.Qual) != "3@2@+" {
				t.Fatalf("reverse complement: %q %q", read.Seq, read.Qual)
			}
			if s, q, err := f.Seq("r"); err != nil || string(s) != "ACGTTGCAAA" || string(q) != "!+@2@345+7" {
				t.Fatalf("re-read: %q %q %v", s, q, err)
			}
			if err := f.Close(); err != nil {
				t.Fatal(err)
			}
			if err := f.Close(); err != nil {
				t.Fatal(err)
			}
			if _, _, err := f.Seq("r"); !errors.Is(err, os.ErrClosed) {
				t.Fatalf("closed reader: %v", err)
			}
		})
	}
}

func TestFqidxStaleIndex(t *testing.T) {
	for _, data := range []string{"@r\nAC\n+\n!", "@r\nAC\n+r\n!!\n"} {
		path := filepath.Join(t.TempDir(), "reads.fq")
		writeFile(t, path, data)
		writeFile(t, path+".fai", "r\t2\t3\t2\t3\t8\n")
		f, err := New(path)
		if err != nil {
			t.Fatal(err)
		}
		if s, q, err := f.Seq("r"); err == nil || s != nil || q != nil {
			t.Fatalf("stale index: %q %q %v", s, q, err)
		}
		f.Close()
	}
}

func TestFqidxEmpty(t *testing.T) {
	path := filepath.Join(t.TempDir(), "empty.fq")
	writeFile(t, path, "")
	f, err := New(path)
	if err != nil {
		t.Fatal(err)
	}
	defer f.Close()
	if len(f.Index) != 0 || readFile(t, path+".fai") != "" {
		t.Fatal("expected an empty index")
	}
}
