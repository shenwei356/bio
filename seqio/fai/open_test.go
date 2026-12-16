package fai

import (
	"os"
	"path/filepath"
	"testing"
)

// TestOpen checks both layouts through the common API, including reopened indexes.
func TestOpen(t *testing.T) {
	for _, tc := range []struct{ data, quality, other string }{
		{"\ufeff>r\nACG\nTAC\n", "", CompactExt},
		{"@r\nACG\nTAC\n+\n123\n456\n", "345", ".fai"},
	} {
		file := filepath.Join(t.TempDir(), "input")
		if err := os.WriteFile(file, []byte(tc.data), 0600); err != nil {
			t.Fatal(err)
		}
		fastq := tc.quality != ""
		for _, index := range []string{"", file + tc.other, "", file + tc.other} {
			f, err := Open(file, Options{IndexFile: index})
			if err != nil {
				t.Fatal(err)
			}
			compact := fastq == (index == "")
			if f.IsFastq() != fastq || f.IsCompact() != compact || (f.Index != nil) != (!fastq && !compact) || (f.FastqIndex != nil) != (fastq && !compact) {
				t.Fatalf("wrong reader type for %s", index)
			}
			bases, qual, err := f.SubSeqWithQual("r", 3, -2)
			if err != nil || string(bases) != "GTA" || string(qual) != tc.quality || !fastq && qual != nil {
				t.Fatalf("got %q %q %v", bases, qual, err)
			}
			if seq, err := f.SubSeq("r", 3, -2); err != nil || string(seq) != "GTA" {
				t.Fatalf("bases: %q %v", seq, err)
			}
			if err := f.Close(); err != nil {
				t.Fatal(err)
			}
		}
		wrong := FASTQ
		if fastq {
			wrong = FASTA
		}
		for _, ext := range []string{".fai", CompactExt} {
			if f, err := Open(file, Options{Format: wrong, IndexFile: file + ext}); err == nil {
				f.Close()
				t.Fatalf("accepted %s as %s", ext, wrong)
			}
		}
	}
}

// TestOpenBasesOnly checks that a text query can omit the quality span entirely.
func TestOpenBasesOnly(t *testing.T) {
	file := filepath.Join(t.TempDir(), "reads")
	if err := os.WriteFile(file, []byte("@r\nACGT\n+\n1234\n"), 0600); err != nil {
		t.Fatal(err)
	}
	f, err := Open(file, Options{IndexFile: file + ".fai", NoMmap: true})
	if err != nil {
		t.Fatal(err)
	}
	defer f.Close()
	// Bound the available input just before the quality line.
	f.source.Limit = f.FastqIndex["r"].QualStart
	if bases, err := f.Seq("r"); err != nil || string(bases) != "ACGT" {
		t.Fatalf("bases: %q %v", bases, err)
	}
	if _, _, err := f.SubSeqWithQual("r", 1, -1); err == nil {
		t.Fatal("missing qualities accepted")
	}
}
