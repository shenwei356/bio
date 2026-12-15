package fqi

import (
	"encoding/binary"
	"errors"
	"fmt"
	"math"
	"os"
	"path/filepath"
	"strings"
	"sync"
	"testing"
)

func TestCompactPreferenceAndValidation(t *testing.T) {
	path := filepath.Join(t.TempDir(), "reads.fq.gz")
	const data = "@r\nAC\n+\n!!\n"
	writeBGZF(t, path, data)
	if err := CreateCompact(path, path+".fqi"); err != nil {
		t.Fatal(err)
	}
	checkRead := func(compact bool) {
		t.Helper()
		f, err := New(path)
		if err != nil {
			t.Fatal(err)
		}
		defer f.Close()
		if f.IsCompact() != compact || (f.Index == nil) != compact {
			t.Fatal("unexpected index selection")
		}
		if s, q, err := f.Seq("r"); err != nil || string(s) != "AC" || string(q) != "!!" {
			t.Fatalf("query = %q %q %v", s, q, err)
		}
	}
	checkRead(true)
	for _, ext := range []string{".fai", ".gzi"} {
		if _, err := os.Stat(path + ext); !errors.Is(err, os.ErrNotExist) {
			t.Fatalf("unexpected %s sidecar: %v", ext, err)
		}
	}
	if _, err := Create(path, path+".fai"); err != nil {
		t.Fatal(err)
	}
	checkRead(true)
	original := readFile(t, path+".fqi")
	if _, err := Create(path, path+".fqi"); err == nil || readFile(t, path+".fqi") != original {
		t.Fatal("overwrote a binary index with text")
	}
	if err := CreateCompact(path, path+".fai"); err == nil {
		t.Fatal("accepted a .fai path for binary data")
	}
	for _, bad := range []string{"", original[:len(original)-1], original + "X", readFile(t, path+".fai"),
		original[:3] + "\x02" + original[4:], original[:24] + strings.Repeat("\xff", 8) + original[32:],
		original[:len(original)-1] + string([]byte{original[len(original)-1] ^ 1})} {
		writeFile(t, path+".fqi", bad)
		if f, err := New(path); err == nil {
			f.Close()
			t.Fatal("bad .fqi was silently accepted or bypassed")
		}
	}
	writeFile(t, path+".fqi", original)
	if err := os.Remove(path + ".fqi"); err != nil {
		t.Fatal(err)
	}
	checkRead(false)
}

func TestCompactChecksumsAndStaleSource(t *testing.T) {
	path := filepath.Join(t.TempDir(), "reads.fq")
	const data = "@r\nT\n+\n!"
	writeFile(t, path, data)
	if err := CreateCompact(path, path+".fqi"); err != nil {
		t.Fatal(err)
	}
	buf := []byte(readFile(t, path+".fqi"))
	buf[headerSize+16] ^= 1
	writeFile(t, path+".fqi", string(buf))
	f, err := New(path)
	if err != nil {
		t.Fatal(err)
	}
	if _, _, err := f.Seq("r"); err == nil || errors.Is(err, ErrSeqNotExists) {
		t.Fatalf("corrupt page: %v", err)
	}
	f.Close()
	writeFile(t, path, data+"\n")
	if f, err := New(path); err == nil {
		f.Close()
		t.Fatal("accepted index after source size changed")
	}
}

// Force the first header to cross a BGZF block, then span multiple blocks
// in both sequence and quality. The tail starts inside a later block.
func TestCompactCrossBlock(t *testing.T) {
	path := filepath.Join(t.TempDir(), "reads.bgz")
	id := strings.Repeat("x", 70000)
	s := strings.Repeat("ACGTT", 40000)
	q := strings.Repeat("@+!3", len(s)/4)
	data := "\xef\xbb\xbf\n@" + id + "\n" + s + "\n+\n" + q + "\n@tail\nA\n+\n?"
	writeBGZF(t, path, data)
	if err := CreateCompact(path, path+".fqi"); err != nil {
		t.Fatal(err)
	}
	f, err := New(path)
	if err != nil {
		t.Fatal(err)
	}
	defer f.Close()
	var wg sync.WaitGroup
	for i := range 8 {
		wg.Go(func() {
			start := 1 + i*9000
			got, qual, err := f.SubSeq(id, start, -1)
			if err != nil || string(got) != s[start-1:] || string(qual) != q[start-1:] {
				t.Errorf("query %d: %v", i, err)
			}
			if base, quality, err := f.Base("tail", 1); err != nil || base != 'A' || quality != '?' {
				t.Errorf("tail read: %v", err)
			}
		})
	}
	wg.Wait()
}

// Force every ID into one hash bucket, including a duplicate and a different
// ID on the next page. The parser must compare actual IDs before returning.
func TestCompactHashCollisions(t *testing.T) {
	path := filepath.Join(t.TempDir(), "reads.fq")
	const first = "@a\nA\n+\n!\n"
	const second = "@a\nT\n+\n?\n"
	data := first + strings.Repeat(second, pageRows-1) + "@b\nG\n+\n+\n"
	writeFile(t, path, data)
	info, err := os.Stat(path)
	if err != nil {
		t.Fatal(err)
	}
	h := sourceHeader(info, false)
	binary.LittleEndian.PutUint64(h[24:], pageRows+1)
	hash := idHash("a")
	var s rowSorter
	for i := pageRows; i >= 0; i-- {
		s.rows = append(s.rows, compactRow{hash, uint64(i * len(first)), uint32(len(first))})
	}
	out, err := os.Create(path + ".fqi")
	if err != nil {
		t.Fatal(err)
	}
	if err := s.writeIndex(out, h); err != nil {
		t.Fatal(err)
	}
	if err := out.Close(); err != nil {
		t.Fatal(err)
	}
	f, err := New(path)
	if err != nil {
		t.Fatal(err)
	}
	defer f.Close()
	if base, _, err := f.Base("a", 1); err != nil || base != 'A' {
		t.Fatalf("first occurrence: %c %v", base, err)
	}
	if r, _, err := f.lookup("b", hash); err != nil || r.Name != "b" {
		t.Fatalf("collision across pages: %v", err)
	}
	if _, _, err := f.lookup("missing", hash); !errors.Is(err, ErrSeqNotExists) {
		t.Fatalf("missing ID: %v", err)
	}
}

func TestCompactEmptyAndLengthLimit(t *testing.T) {
	path := filepath.Join(t.TempDir(), "empty.fq")
	writeFile(t, path, "")
	f, err := NewWithCustomExt(path, path+".fqi")
	if err != nil {
		t.Fatal(err)
	}
	defer f.Close()
	if _, _, err := f.Seq("absent"); !errors.Is(err, ErrSeqNotExists) {
		t.Fatal(err)
	}
	var s rowSorter
	if err := s.add(Record{Name: "huge"}, 0, math.MaxUint32+1); err == nil {
		t.Fatal("oversize record silently truncated")
	}
}

func TestCompactSpanningPlainChunks(t *testing.T) {
	path := filepath.Join(t.TempDir(), "reads.fq")
	var data strings.Builder
	for i := range 2000 {
		fmt.Fprintf(&data, "@r%d\nACGT\n+\n!@++\n", i)
	}
	writeFile(t, path, data.String())
	f, err := NewWithCustomExt(path, path+".fqi")
	if err != nil {
		t.Fatal(err)
	}
	defer f.Close()
	for i := range 2000 {
		if s, q, err := f.Seq(fmt.Sprintf("r%d", i)); err != nil || string(s) != "ACGT" || string(q) != "!@++" {
			t.Fatalf("read %d: %v", i, err)
		}
	}
}
