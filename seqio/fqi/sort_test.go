package fqi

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
	out := path + ".fqi"
	if err := CreateCompact(path, out); err != nil {
		t.Fatal(err)
	}
	want := readFile(t, out)
	if err := createCompact(path, out, 100); err != nil {
		t.Fatal(err)
	}
	if readFile(t, out) != want {
		t.Fatal("external sort changed the index")
	}
	f, err := New(path)
	if err != nil {
		t.Fatal(err)
	}
	if s, _, err := f.Seq("id3"); err != nil || string(s) != "TG" {
		t.Fatalf("duplicate: %q %v", s, err)
	}
	f.Close()
	writeFile(t, path, data.String()+"@bad\nAC\n+\n!")
	if err := createCompact(path, out, 100); err == nil || readFile(t, out) != want {
		t.Fatal("failed build replaced the index")
	}
	if files, err := os.ReadDir(dir); err != nil || len(files) != 2 {
		t.Fatalf("leaked temporary files: %v %v", files, err)
	}
}
