package fqi

import (
	"bytes"
	"compress/gzip"
	"os"
	"path/filepath"
	"strings"
	"sync"
	"testing"

	"github.com/shenwei356/bgzip"
)

// writeBGZF returns an independent .gzi from the compressor.
func writeBGZF(t *testing.T, path, data string) string {
	t.Helper()
	var buf, gzi bytes.Buffer
	w, err := bgzip.NewWriter(&buf, -1, 2)
	if err != nil {
		t.Fatal(err)
	}
	if err := w.EnableIndex(); err != nil {
		t.Fatal(err)
	}
	if _, err = w.Write([]byte(data)); err != nil {
		t.Fatal(err)
	}
	if err := w.Close(); err != nil {
		t.Fatal(err)
	}
	if _, err := w.Index().WriteTo(&gzi); err != nil {
		t.Fatal(err)
	}
	writeFile(t, path, buf.String())
	return gzi.String()
}

func TestBGZFIndexAndConcurrentReads(t *testing.T) {
	path := filepath.Join(t.TempDir(), "reads.gz")
	id := strings.Repeat("x", 70000)
	s := strings.Repeat("GATTC", 42000)
	q := strings.Repeat("!@+2", len(s)/4)
	data := "@" + id + "\n" + s + "\n+\n" + q + "\n@tail\nG\n+\n?"
	want := writeBGZF(t, path, data)
	idx, err := Create(path, path+".fai")
	if err != nil {
		t.Fatal(err)
	}
	if len(idx) != 2 || idx[id].Length != len(s) || readFile(t, path+".gzi") != want {
		t.Fatal("incorrect FASTQ or block index")
	}
	f, err := New(path)
	if err != nil {
		t.Fatal(err)
	}
	defer f.Close()
	var wg sync.WaitGroup
	for i := range 8 {
		wg.Go(func() {
			start := 1 + i*19003
			end := start + 56000
			got, qual, err := f.SubSeq(id, start, end)
			if err != nil || string(got) != s[start-1:end] || string(qual) != q[start-1:end] {
				t.Errorf("cross-block query %d:%d: %v", start, end, err)
			}
		})
	}
	wg.Wait()
	if err := f.Close(); err != nil {
		t.Fatal(err)
	}
	if err := os.Remove(path + ".gzi"); err != nil {
		t.Fatal(err)
	}
	f, err = NewWithIndex(path, idx)
	if err != nil {
		t.Fatal(err)
	}
	defer f.Close()
	if base, qual, err := f.Base("tail", 1); err != nil || base != 'G' || qual != '?' || readFile(t, path+".gzi") != want {
		t.Fatalf("rebuilt .gzi: %c %c %v", base, qual, err)
	}
}

func TestInvalidCompression(t *testing.T) {
	const data = "@r\nAC\n+\n!!\n"
	path := filepath.Join(t.TempDir(), "reads.fq")
	var buf bytes.Buffer
	w := gzip.NewWriter(&buf)
	if _, err := w.Write([]byte(data)); err != nil {
		t.Fatal(err)
	}
	if err := w.Close(); err != nil {
		t.Fatal(err)
	}
	writeFile(t, path, buf.String())
	if _, err := New(path); err == nil || !strings.Contains(err.Error(), "BGZF") {
		t.Fatalf("ordinary gzip: %v", err)
	}
	writeBGZF(t, path, data)
	compressed := readFile(t, path)
	writeFile(t, path, compressed[:len(compressed)-1])
	if _, err := New(path); err == nil {
		t.Fatal("accepted truncated BGZF")
	}
	for _, ext := range []string{".fai", ".gzi"} {
		if _, err := os.Stat(path + ext); !os.IsNotExist(err) {
			t.Fatalf("incomplete index %s: %v", ext, err)
		}
	}
	writeFile(t, path, compressed)
	if _, err := Create(path, path+".fai"); err != nil {
		t.Fatal(err)
	}
	writeFile(t, path+".gzi", "oops")
	if _, err := New(path); err == nil {
		t.Fatal("accepted invalid .gzi")
	}
}

func TestCreateProtectsInput(t *testing.T) {
	dir := t.TempDir()
	path := filepath.Join(dir, "reads.fq")
	writeBGZF(t, path, "@r\nAC\n+\n!!\n")
	original := readFile(t, path)
	for _, out := range []string{path, dir, path + ".gzi"} {
		if _, err := Create(path, out); err == nil {
			t.Errorf("accepted unsafe output %q", out)
		}
	}
	if readFile(t, path) != original {
		t.Fatal("overwrote the input")
	}
}

// A symlink followed by ".." can refer to a different directory after Clean.
func TestCreateRejectsAliasedGZI(t *testing.T) {
	root := t.TempDir()
	dir := filepath.Join(root, "actual")
	child := filepath.Join(dir, "sub")
	if err := os.MkdirAll(child, 0700); err != nil {
		t.Fatal(err)
	}
	link := filepath.Join(root, "link")
	if err := os.Symlink(child, link); err != nil {
		t.Skipf("symlinks unavailable: %v", err)
	}
	// Joining the components with filepath.Join would remove "link/..".
	parent := link + string(os.PathSeparator) + ".."
	a, err := os.Stat(parent)
	if err != nil {
		t.Fatal(err)
	}
	d, err := os.Stat(dir)
	if err != nil {
		t.Fatal(err)
	}
	if !os.SameFile(a, d) {
		t.Skip("platform resolves .. before following symlinks")
	}
	path := filepath.Join(dir, "r.gz")
	writeBGZF(t, path, "@r\nACGT\n+\n!!!!\n")
	alias := parent + string(os.PathSeparator) + "r.gz.gzi"
	if _, err := Create(path, alias); err == nil {
		t.Fatal("accepted a FASTQ index path that aliases the block index")
	}
	if _, err := os.Stat(path + ".gzi"); !os.IsNotExist(err) {
		t.Fatalf("unexpected block index after rejection: %v", err)
	}
	if _, err := Create(path, path+".fai"); err != nil {
		t.Fatal(err)
	}
	want := readFile(t, path+".gzi")
	if _, err := Create(path, alias); err == nil || readFile(t, path+".gzi") != want {
		t.Fatal("failed to protect an existing block index")
	}
}
