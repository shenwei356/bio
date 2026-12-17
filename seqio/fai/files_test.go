package fai

import (
	"bytes"
	"compress/gzip"
	"os"
	"path/filepath"
	"runtime"
	"strings"
	"testing"

	"github.com/shenwei356/bgzip"
)

func writeFile(t *testing.T, path, data string) {
	t.Helper()
	if err := os.WriteFile(path, []byte(data), 0600); err != nil {
		t.Fatal(err)
	}
}

func readFile(t *testing.T, path string) string {
	t.Helper()
	data, err := os.ReadFile(path)
	if err != nil {
		t.Fatal(err)
	}
	return string(data)
}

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
	if _, err := Open(path, Options{Format: FASTQ, IndexFile: path + ".fai"}); err == nil || !strings.Contains(err.Error(), "BGZF") {
		t.Fatalf("ordinary gzip: %v", err)
	}
	writeBGZF(t, path, data)
	compressed := readFile(t, path)
	writeFile(t, path, compressed[:len(compressed)-1])
	if _, err := Open(path, Options{Format: FASTQ, IndexFile: path + ".fai"}); err == nil {
		t.Fatal("accepted truncated BGZF")
	}
	for _, ext := range []string{".fai", ".gzi"} {
		if _, err := os.Stat(path + ext); !os.IsNotExist(err) {
			t.Fatalf("incomplete index %s: %v", ext, err)
		}
	}
	writeFile(t, path, compressed)
	if _, err := CreateFastq(path, path+".fai", ""); err != nil {
		t.Fatal(err)
	}
	writeFile(t, path+".gzi", "oops")
	if _, err := Open(path, Options{Format: FASTQ, IndexFile: path + ".fai"}); err == nil {
		t.Fatal("accepted invalid .gzi")
	}
}

func TestCreateProtectsInput(t *testing.T) {
	dir := t.TempDir()
	path := filepath.Join(dir, "reads.fq")
	writeBGZF(t, path, "@r\nAC\n+\n!!\n")
	original := readFile(t, path)
	for _, out := range []string{path, dir, path + ".gzi"} {
		if _, err := CreateFastq(path, out, ""); err == nil {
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
	if _, err := CreateFastq(path, alias, ""); err == nil {
		t.Fatal("accepted a FASTQ index path that aliases the block index")
	}
	if _, err := os.Stat(path + ".gzi"); !os.IsNotExist(err) {
		t.Fatalf("unexpected block index after rejection: %v", err)
	}
	if _, err := CreateFastq(path, path+".fai", ""); err != nil {
		t.Fatal(err)
	}
	want := readFile(t, path+".gzi")
	if _, err := CreateFastq(path, alias, ""); err == nil || readFile(t, path+".gzi") != want {
		t.Fatal("failed to protect an existing block index")
	}
}

// TestOpenPreservesGZILink distinguishes a missing index from a missing link target.
func TestOpenPreservesGZILink(t *testing.T) {
	path := filepath.Join(t.TempDir(), "reads.fq.gz")
	gzi := writeBGZF(t, path, "@r\nAC\n+\n!!\n")
	writeFile(t, path+".fai", "r\t2\t3\t2\t3\t8\n")
	link, target := path+".gzi", path+".elsewhere"
	if err := os.Symlink(target, link); err != nil {
		t.Skipf("symlinks unavailable: %v", err)
	}
	opts := Options{IndexFile: path + ".fai"}
	if f, err := Open(path, opts); err == nil {
		f.Close()
		t.Error("rebuilt a dangling .gzi link")
	}
	if dest, err := os.Readlink(link); err != nil || dest != target {
		t.Fatalf("changed .gzi link: %q, %v", dest, err)
	}
	writeFile(t, target, gzi)
	f, err := Open(path, opts)
	if err != nil {
		t.Fatal(err)
	}
	defer f.Close()
	if s, err := f.Seq("r"); err != nil || string(s) != "AC" {
		t.Fatalf("linked .gzi: %q, %v", s, err)
	}
}

// TestIndexPermissions compares with os.Create without changing the process umask.
func TestIndexPermissions(t *testing.T) {
	if runtime.GOOS == "windows" {
		t.Skip("Unix file permissions")
	}
	dir := t.TempDir()
	mode := func(path string) os.FileMode {
		t.Helper()
		info, err := os.Stat(path)
		if err != nil {
			t.Fatal(err)
		}
		return info.Mode().Perm()
	}
	control, err := os.Create(filepath.Join(dir, "control"))
	if err != nil {
		t.Fatal(err)
	}
	if err := control.Close(); err != nil {
		t.Fatal(err)
	}
	want := mode(control.Name())
	for name, data := range map[string]string{"r.fa.gz": ">r\nAC\n", "r.fq.gz": "@r\nAC\n+\n12\n"} {
		path := filepath.Join(dir, name)
		writeBGZF(t, path, data)
		for _, ext := range []string{".fai", CompactExt} {
			index := path + ext
			paths := []string{index}
			if ext == ".fai" {
				paths = append(paths, path+".gzi")
			}
			for _, rebuild := range []bool{false, true} {
				expected := want
				if rebuild {
					expected &= 0600
					for _, p := range paths {
						if err := os.Chmod(p, 0600); err != nil {
							t.Fatal(err)
						}
					}
				}
				f, err := Open(path, Options{IndexFile: index, Rebuild: rebuild})
				if err != nil {
					t.Fatal(err)
				}
				if err := f.Close(); err != nil {
					t.Fatal(err)
				}
				for _, p := range paths {
					if got := mode(p); got != expected {
						t.Errorf("%s rebuild=%t: mode %04o, want %04o", filepath.Base(p), rebuild, got, expected)
					}
				}
			}
		}
	}
}
