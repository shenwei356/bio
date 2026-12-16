package fai

import (
	"fmt"
	"os"
	"path/filepath"
	"strings"
	"testing"
)

func TestCompactMerge(t *testing.T) {
	dir := t.TempDir()
	path := filepath.Join(dir, "reads.fq")
	var data strings.Builder
	for i := range 529 {
		fmt.Fprintf(&data, "@id%d\nTG\n+\n?@\n", i)
	}
	data.WriteString("@id3\nCA\n+\n++\n")
	writeFile(t, path, data.String())
	out := path + ".fai.bin"
	if err := CreateCompactFastq(path, out); err != nil {
		t.Fatal(err)
	}
	want := readFile(t, out)
	if err := createCompact(path, out, FASTQ, 100); err != nil {
		t.Fatal(err)
	}
	if readFile(t, out) != want {
		t.Fatal("external sort changed the index")
	}
	f, err := Open(path, Options{})
	if err != nil {
		t.Fatal(err)
	}
	if s, _, err := f.SubSeqWithQual("id3", 1, -1); err != nil || string(s) != "TG" {
		t.Fatalf("duplicate: %q %v", s, err)
	}
	var matches strings.Builder
	for m, err := range f.Matches("id3", 1, -1) {
		if err != nil {
			t.Fatal(err)
		}
		matches.Write(m.Seq)
		matches.Write(m.Qual)
	}
	if matches.String() != "TG?@CA++" {
		t.Fatalf("merged duplicates: %q", matches.String())
	}
	f.Close()
	writeFile(t, path, data.String()+"@bad\nAC\n+\n!")
	if err := createCompact(path, out, FASTQ, 100); err == nil || readFile(t, out) != want {
		t.Fatal("failed build replaced the index")
	}
	if files, err := os.ReadDir(dir); err != nil || len(files) != 2 {
		t.Fatalf("leaked temporary files: %v %v", files, err)
	}
}
