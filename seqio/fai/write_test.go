package fai

import (
	"bytes"
	"errors"
	"fmt"
	"io"
	"os"
	"path/filepath"
	"strings"
	"testing"
)

// TestStreamField splits CRLF and output lines independently.
func TestStreamField(t *testing.T) {
	for _, size := range []int{1, 4, 5, 11} {
		var out bytes.Buffer
		err := streamField(&out, strings.NewReader("ACG\r\nTAC\r\nGT"), make([]byte, size), 0, 12, 8, 4)
		if err != nil || out.String() != "ACGT\nACGT\n" {
			t.Fatalf("chunk size %d: %q %v", size, out.String(), err)
		}
	}
	for _, bad := range []string{"ACG\r\nTAC\r\nG", "ACG\r\nTAC\r\n\nT", "ACGX\nTAC\r\nGT"} {
		if err := streamField(io.Discard, strings.NewReader(bad), make([]byte, 5), 0, 12, 8, 4); err == nil {
			t.Fatal("accepted truncated input or mismatched index")
		}
	}
}

// shortWriter simulates a destination returning a short count without an error.
type shortWriter struct{}

func (shortWriter) Write(p []byte) (int, error) { return 0, nil }

func TestWriteRecord(t *testing.T) {
	for _, ext := range []string{".fai", CompactExt} {
		path := filepath.Join(t.TempDir(), "reads.fq")
		writeFile(t, path, "@x\nACG\nTA\n+\n123\n45\n")
		idx, err := Open(path, Options{IndexFile: path + ext})
		if err != nil {
			t.Fatal(err)
		}
		var out bytes.Buffer
		if err = idx.WriteSubSeq(&out, "x", -4, -1, 2); err != nil || out.String() != "@x\nCG\nTA\n+\n23\n45\n" {
			t.Fatalf("%s: %q %v", ext, out.String(), err)
		}
		out.Reset()
		if err = idx.WriteSubSeq(&out, "x", 10, 15, 0); err != nil || out.String() != "@x\n\n+\n\n" {
			t.Fatalf("empty span: %q %v", out.String(), err)
		}
		if err = idx.WriteRecord(shortWriter{}, "x", 0); !errors.Is(err, io.ErrShortWrite) {
			t.Fatalf("short write: %v", err)
		}
		if err = idx.WriteRecord(io.Discard, "absent", 0); err != ErrSeqNotExists {
			t.Fatalf("absent: %v", err)
		}
		if err = idx.Close(); err != nil {
			t.Fatal(err)
		}
		if err = idx.WriteRecord(io.Discard, "x", 0); !errors.Is(err, os.ErrClosed) {
			t.Fatalf("closed: %v", err)
		}
	}
}

// TestWriteSubSeqAs starts inside a line and spans multiple BGZF blocks and chunks.
func TestWriteSubSeqAs(t *testing.T) {
	path := filepath.Join(t.TempDir(), "long.fq.gz")
	n := streamThreshold/4 + 1
	writeBGZF(t, path, "@x\n"+strings.Repeat("ACGT\r\n", n)+"+\r\n"+strings.Repeat("12@+\r\n", n))
	idx, err := Open(path, Options{IndexFile: path + ".fai"})
	if err != nil {
		t.Fatal(err)
	}
	defer idx.Close()
	var out bytes.Buffer
	err = idx.WriteSubSeqAs(&out, "x", "part", 2, -2, 8)
	want := "@part\n" + strings.Repeat("CGTACGTA\n", (n-1)/2) + "CG\n+\n" + strings.Repeat("2@+12@+1\n", (n-1)/2) + "2@\n"
	if err != nil || out.String() != want {
		t.Fatalf("got %d bytes, want %d: %v", out.Len(), len(want), err)
	}
}

// BenchmarkStreamField compares input buffers using reproducible wrapped data.
func BenchmarkStreamField(b *testing.B) {
	const lines = 1 << 17
	data := strings.Repeat(strings.Repeat("ACGT", 15)+"\n", lines)
	src := strings.NewReader(data)
	for _, size := range []int{64 << 10, 256 << 10, 1 << 20, 4 << 20} {
		b.Run(fmt.Sprintf("%dKiB", size>>10), func(b *testing.B) {
			buf := make([]byte, size)
			b.SetBytes(lines * 60)
			b.ReportAllocs()
			for b.Loop() {
				if err := streamField(io.Discard, src, buf, 0, int64(len(data)-1), lines*60, 60); err != nil {
					b.Fatal(err)
				}
			}
		})
	}
}
