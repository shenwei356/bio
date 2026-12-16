package fai

import (
	"os"
	"path/filepath"
	"strings"
	"sync"
	"testing"
)

// Both layouts must handle records spanning blocks without relying on a suffix.
func TestBGZFIndexes(t *testing.T) {
	path := filepath.Join(t.TempDir(), "input")
	data := ">a\r\n" + strings.Repeat("ACGA\r\n", 40000) + ">b\nCAAT"
	writeBGZF(t, path, data)
	for _, ext := range []string{".fai.bin", ".fai"} {
		idx, err := NewWithCustomExt(path, path+ext)
		if err != nil {
			t.Fatal(err)
		}
		_, err = os.Stat(path + ".gzi")
		if (ext == ".fai.bin") != os.IsNotExist(err) {
			t.Fatalf("unexpected GZI state: %s %v", ext, err)
		}
		if s, err := idx.SubSeq("a", 3, 150002); err != nil || string(s) != strings.Repeat("GAAC", 37500) {
			t.Fatalf("%s span: %d %v", ext, len(s), err)
		}
		if b, err := idx.Base("b", 4); err != nil || b != 'T' {
			t.Fatalf("last base: %c %v", b, err)
		}
		if !idx.IsCompact() {
			if err := idx.SetCacheSize(1 << 16); err != nil {
				t.Fatal(err)
			}
			for _, pos := range []int{1, 65000, 150001, 2} {
				if got, err := idx.SubSeq("a", pos, pos+5); err != nil || string(got) != strings.Repeat("ACGA", 3)[(pos-1)%4:(pos-1)%4+6] {
					t.Fatalf("cached span %d: %q %v", pos, got, err)
				}
			}
		}
		if err = idx.Close(); err != nil {
			t.Fatal(err)
		}
	}
}

// TestRawTextInterval preserves legacy wrapping at exact line boundaries.
func TestRawTextInterval(t *testing.T) {
	path := filepath.Join(t.TempDir(), "raw.fa")
	if err := os.WriteFile(path, []byte(">r\nACTG\r\nTGAC"), 0600); err != nil {
		t.Fatal(err)
	}
	idx, err := New(path)
	if err != nil {
		t.Fatal(err)
	}
	defer idx.Close()
	for end, want := range map[int]string{3: "CT", 4: "CTG\r\n", 8: "CTG\r\nTGAC"} {
		got, err := idx.SubSeqNotCleaned("r", 2, end)
		if err != nil || string(got) != want {
			t.Fatalf("end %d: %q %v", end, got, err)
		}
	}
}

func TestFastqBGZFIndexAndConcurrentReads(t *testing.T) {
	path := filepath.Join(t.TempDir(), "reads.gz")
	id := strings.Repeat("x", 70000)
	s := strings.Repeat("GATTC", 42000)
	q := strings.Repeat("!@+2", len(s)/4)
	data := "@" + id + "\n" + s + "\n+\n" + q + "\n@tail\nG\n+\n?"
	want := writeBGZF(t, path, data)
	idx, err := CreateFastq(path, path+".fai", "")
	if err != nil {
		t.Fatal(err)
	}
	if len(idx) != 2 || idx[id].Length != len(s) || readFile(t, path+".gzi") != want {
		t.Fatal("incorrect FASTQ or block index")
	}
	f, err := Open(path, Options{Format: FASTQ, IndexFile: path + ".fai"})
	if err != nil {
		t.Fatal(err)
	}
	defer f.Close()
	var wg sync.WaitGroup
	for i := range 8 {
		wg.Go(func() {
			start := 1 + i*19003
			end := start + 56000
			got, qual, err := f.SubSeqWithQual(id, start, end)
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
	f, err = NewWithFastqIndex(path, idx, true)
	if err != nil {
		t.Fatal(err)
	}
	defer f.Close()
	if base, qual, err := f.SubSeqWithQual("tail", 1, 1); err != nil || string(base) != "G" || string(qual) != "?" || readFile(t, path+".gzi") != want {
		t.Fatalf("rebuilt .gzi: %q %q %v", base, qual, err)
	}
}
