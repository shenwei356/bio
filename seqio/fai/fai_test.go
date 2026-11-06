package fai

import (
	"os"
	"path/filepath"
	"reflect"
	"strings"
	"testing"
)

// TestReadLongIndexRows preserves records before and after a long identifier.
func TestReadLongIndexRows(t *testing.T) {
	for _, ending := range []string{"\n", "\r\n", ""} {
		dir := t.TempDir()
		input := filepath.Join(dir, "input.fa")
		index := input + ".fai"
		data := ">short1\nACGT\n>" + strings.Repeat("x", 70_001) + "\nCCCC\n>short2\nTGCA\n"
		if err := os.WriteFile(input, []byte(data), 0600); err != nil {
			t.Fatal(err)
		}
		want, err := CreateWithIDRegexp(input, index, defaultIDRegexp)
		if err != nil {
			t.Fatal(err)
		}
		text, err := os.ReadFile(index)
		if err != nil {
			t.Fatal(err)
		}
		if ending == "" {
			text = []byte(strings.TrimSuffix(string(text), "\n"))
		} else if ending == "\r\n" {
			text = []byte(strings.ReplaceAll(string(text), "\n", ending))
		}
		if err := os.WriteFile(index, text, 0600); err != nil {
			t.Fatal(err)
		}
		got, err := Read(index)
		if err != nil {
			t.Fatal(err)
		}
		if !reflect.DeepEqual(got, want) {
			t.Fatalf("ending=%q: index changed after reload: %d records, want %d", ending, len(got), len(want))
		}
	}
}

// TestReadReportsIOErrors rejects read failures instead of returning an empty index.
func TestReadReportsIOErrors(t *testing.T) {
	if _, err := Read(t.TempDir()); err == nil {
		t.Fatal("reading a directory as an index succeeded")
	}
}
