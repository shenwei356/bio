package fai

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

func TestCompactHashCollisions(t *testing.T) {
	path := filepath.Join(t.TempDir(), "reads.fq")
	const first = "@a\nA\n+\n!\n"
	const second = "@a\nT\n+\n?\n"
	data := first + strings.Repeat(second, pageRows-1) + "@b\nG\n+\n+\n"
	if err := os.WriteFile(path, []byte(data), 0600); err != nil {
		t.Fatal(err)
	}
	info, err := os.Stat(path)
	if err != nil {
		t.Fatal(err)
	}
	h := sourceHeader(magicFASTQ, info, false)
	binary.LittleEndian.PutUint64(h[24:], pageRows+1)
	// Force all rows into the queried bucket, including unrelated IDs.
	for _, id := range []string{"a", "b", "missing"} {
		t.Run(id, func(t *testing.T) {
			hash := idHash(id)
			var s rowSorter
			for i := pageRows; i >= 0; i-- {
				s.rows = append(s.rows, compactRow{hash, uint64(i * len(first)), uint32(len(first))})
			}
			out, err := os.Create(path + CompactExt)
			if err != nil {
				t.Fatal(err)
			}
			if err = s.writeIndex(out, h); err != nil {
				t.Fatal(err)
			}
			if err = out.Close(); err != nil {
				t.Fatal(err)
			}
			f, err := Open(path, Options{})
			if err != nil {
				t.Fatal(err)
			}
			defer f.Close()
			if wrong, err := openCompact(path, path+CompactExt, magicFASTA); err == nil {
				wrong.Close()
				t.Fatal("opened a FASTQ directory as FASTA")
			}
			var bases, quals strings.Builder
			for m, err := range f.Matches(id, 1, -1) {
				if err != nil {
					t.Fatal(err)
				}
				bases.Write(m.Seq)
				quals.Write(m.Qual)
			}
			var wantBases, wantQual string
			switch id {
			case "a":
				wantBases = "A" + strings.Repeat("T", pageRows-1)
				wantQual = "!" + strings.Repeat("?", pageRows-1)
			case "b":
				wantBases, wantQual = "G", "+"
			}
			if bases.String() != wantBases || quals.String() != wantQual {
				t.Fatal("collision changed the results")
			}
			b, q, err := f.SubSeqWithQual(id, 1, -1)
			if id == "missing" {
				if !errors.Is(err, ErrSeqNotExists) {
					t.Fatalf("missing: %v", err)
				}
			} else if err != nil || string(b) != wantBases[:1] || string(q) != wantQual[:1] {
				t.Fatalf("first match: %q %q %v", b, q, err)
			}
		})
	}
}

// TestCompactMatchesPageError ensures early stop skips the damaged page,
// while complete iteration reports corruption after already emitted records.
func TestCompactMatchesPageError(t *testing.T) {
	path := filepath.Join(t.TempDir(), "reads.fq")
	writeFile(t, path, strings.Repeat("@r\nAC\n+\n12\n", pageRows+1))
	if err := CreateCompactFastq(path, path+CompactExt); err != nil {
		t.Fatal(err)
	}
	data := []byte(readFile(t, path+CompactExt))
	data[headerSize+rowSize*pageRows] ^= 1
	writeFile(t, path+CompactExt, string(data))
	f, err := Open(path, Options{})
	if err != nil {
		t.Fatal(err)
	}
	defer f.Close()
	if b, err := f.Seq("r"); err != nil || string(b) != "AC" {
		t.Fatalf("first record: %q %v", b, err)
	}
	n := 0
	for _, err := range f.Matches("r", 1, -1) {
		if err != nil {
			if n != pageRows || !strings.Contains(err.Error(), "checksum") {
				t.Fatalf("after %d records: %v", n, err)
			}
			return
		}
		n++
	}
	t.Fatal("iteration hid the damaged page")
}

func TestCompactLengthLimit(t *testing.T) {
	var s rowSorter
	if err := s.add("huge", 0, math.MaxUint32+1); err == nil {
		t.Fatal("oversize record silently truncated")
	}
}

func TestCompactFastqSelectionAndValidation(t *testing.T) {
	path := filepath.Join(t.TempDir(), "reads.fq.gz")
	const data = "@r\nAC\n+\n!!\n"
	writeBGZF(t, path, data)
	if err := CreateCompactFastq(path, path+".fai.bin"); err != nil {
		t.Fatal(err)
	}
	checkRead := func() {
		t.Helper()
		f, err := Open(path, Options{})
		if err != nil {
			t.Fatal(err)
		}
		defer f.Close()
		if !f.IsFastq() || !f.IsCompact() || f.FastqIndex != nil {
			t.Fatal("unexpected index selection")
		}
		if s, q, err := f.SubSeqWithQual("r", 1, -1); err != nil || string(s) != "AC" || string(q) != "!!" {
			t.Fatalf("query = %q %q %v", s, q, err)
		}
	}
	checkRead()
	for _, ext := range []string{".fai", ".gzi"} {
		if _, err := os.Stat(path + ext); !errors.Is(err, os.ErrNotExist) {
			t.Fatalf("unexpected %s sidecar: %v", ext, err)
		}
	}
	if _, err := CreateFastq(path, path+".fai", ""); err != nil {
		t.Fatal(err)
	}
	checkRead()
	original := readFile(t, path+".fai.bin")
	if _, err := CreateFastq(path, path+".fai.bin", ""); err == nil || readFile(t, path+".fai.bin") != original {
		t.Fatal("overwrote a binary index with text")
	}
	if err := CreateCompactFastq(path, path+".fai"); err == nil {
		t.Fatal("accepted a .fai path for binary data")
	}
	for _, bad := range []string{"", original[:len(original)-1], original + "X", readFile(t, path+".fai"),
		original[:3] + "\x02" + original[4:], original[:24] + strings.Repeat("\xff", 8) + original[32:],
		original[:len(original)-1] + string([]byte{original[len(original)-1] ^ 1})} {
		writeFile(t, path+".fai.bin", bad)
		if f, err := Open(path, Options{}); err == nil {
			f.Close()
			t.Fatal("bad .fai.bin was silently accepted or bypassed")
		}
	}
	if err := os.Remove(path + ".fai.bin"); err != nil {
		t.Fatal(err)
	}
	// The unified API builds a new compact FASTQ index even when .fai exists.
	checkRead()
}

func TestCompactChecksumsAndStaleSource(t *testing.T) {
	path := filepath.Join(t.TempDir(), "reads.fq")
	const data = "@r\nT\n+\n!"
	writeFile(t, path, data)
	if err := CreateCompactFastq(path, path+".fai.bin"); err != nil {
		t.Fatal(err)
	}
	buf := []byte(readFile(t, path+".fai.bin"))
	// Corrupting the stored timestamp must still fail the header CRC.
	buf[16] ^= 1
	writeFile(t, path+".fai.bin", string(buf))
	if f, err := Open(path, Options{}); err == nil {
		f.Close()
		t.Fatal("accepted corrupt timestamp")
	} else if !strings.Contains(err.Error(), "checksum") {
		t.Fatalf("corrupt timestamp: %v", err)
	}
	buf[16] ^= 1
	buf[32+16] ^= 1
	writeFile(t, path+".fai.bin", string(buf))
	f, err := Open(path, Options{})
	if err != nil {
		t.Fatal(err)
	}
	if _, _, err := f.SubSeqWithQual("r", 1, -1); err == nil || errors.Is(err, ErrSeqNotExists) {
		t.Fatalf("corrupt page: %v", err)
	}
	f.Close()
	writeFile(t, path, data+"\n")
	if f, err := Open(path, Options{}); err == nil {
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
	if err := CreateCompactFastq(path, path+".fai.bin"); err != nil {
		t.Fatal(err)
	}
	f, err := Open(path, Options{})
	if err != nil {
		t.Fatal(err)
	}
	defer f.Close()
	var wg sync.WaitGroup
	for i := range 8 {
		wg.Go(func() {
			start := 1 + i*9000
			got, qual, err := f.SubSeqWithQual(id, start, -1)
			if err != nil || string(got) != s[start-1:] || string(qual) != q[start-1:] {
				t.Errorf("query %d: %v", i, err)
			}
			if base, quality, err := f.SubSeqWithQual("tail", 1, 1); err != nil || string(base) != "A" || string(quality) != "?" {
				t.Errorf("tail read: %v", err)
			}
		})
	}
	wg.Wait()
}

func TestCompactEmpty(t *testing.T) {
	path := filepath.Join(t.TempDir(), "empty.fq")
	writeFile(t, path, "")
	f, err := Open(path, Options{Format: FASTQ})
	if err != nil {
		t.Fatal(err)
	}
	defer f.Close()
	if !f.IsFastq() || !f.IsCompact() {
		t.Fatal("empty input lost its explicit FASTQ format")
	}
	if _, _, err := f.SubSeqWithQual("absent", 1, -1); !errors.Is(err, ErrSeqNotExists) {
		t.Fatal(err)
	}
}

func TestCompactSpanningPlainChunks(t *testing.T) {
	path := filepath.Join(t.TempDir(), "reads.fq")
	var data strings.Builder
	for i := range 2000 {
		fmt.Fprintf(&data, "@r%d\nACGT\n+\n!@++\n", i)
	}
	writeFile(t, path, data.String())
	f, err := Open(path, Options{Format: FASTQ})
	if err != nil {
		t.Fatal(err)
	}
	defer f.Close()
	for i := range 2000 {
		if s, q, err := f.SubSeqWithQual(fmt.Sprintf("r%d", i), 1, -1); err != nil || string(s) != "ACGT" || string(q) != "!@++" {
			t.Fatalf("read %d: %v", i, err)
		}
	}
}

// TestCompactIgnoresFQI protects a six-column text index from binary writes.
func TestCompactIgnoresFQI(t *testing.T) {
	path := filepath.Join(t.TempDir(), "reads.fq")
	writeFile(t, path, "@r\nACT\n+\n123\n")
	other := path + ".fqi"
	const text = "r\t3\t3\t3\t4\t9\n"
	writeFile(t, other, text)
	if err := CreateCompactFastq(path, other); err == nil {
		t.Fatal("accepted .fqi for a binary index")
	}
	f, err := Open(path, Options{})
	if err != nil {
		t.Fatal(err)
	}
	if !f.IsCompact() || readFile(t, other) != text {
		t.Fatal("expected a separate compact index")
	}
	f.Close()
	// An explicitly supplied path follows the normal text index parser.
	f, err = Open(path, Options{IndexFile: other})
	if err != nil {
		t.Fatal(err)
	}
	defer f.Close()
	if f.IsCompact() || f.FastqIndex["r"].QualStart != 9 || readFile(t, other) != text {
		t.Fatal("misinterpreted or modified the text index")
	}
}
