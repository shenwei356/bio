package fastx

import (
	"bufio"
	"bytes"
	"io"
	"testing"

	"github.com/shenwei356/bio/seq"
	"github.com/shenwei356/xopen"
)

// TestFormatToWriter covers both field boundaries and the historical unwrapped
// FASTQ result of Format, which differs from FormatToWriter for positive widths.
func TestFormatToWriter(t *testing.T) {
	prev := ForcelyOutputFastq
	defer func() { ForcelyOutputFastq = prev }()
	for _, tc := range []struct {
		seq, qual string
		fastq     bool
		want      string
	}{
		{"", "", false, ">s\n\n"},
		{"", "", true, "@s\n\n+\n\n"},
		{"ACGT", "", false, ">s\nAC\nGT\n"},
		{"ACGTA", "12345", false, "@s\nAC\nGT\nA\n+\n12\n34\n5\n"},
	} {
		ForcelyOutputFastq = tc.fastq
		record := Record{Name: []byte("s"), Seq: &seq.Seq{Seq: []byte(tc.seq), Qual: []byte(tc.qual)}}
		var out bytes.Buffer
		w := &xopen.Writer{Writer: bufio.NewWriterSize(&out, 3)}
		record.FormatToWriter(w, 2)
		if err := w.Writer.Flush(); err != nil || out.String() != tc.want {
			t.Fatalf("output: %q %v", out.String(), err)
		}
		want := tc.want
		if tc.qual != "" {
			want = "@s\nACGTA\n+\n12345\n"
		}
		if got := string(record.Format(2)); got != want {
			t.Fatalf("Format: %q", got)
		}
	}
}

// BenchmarkFormatToWriter reports allocations without retaining the output.
func BenchmarkFormatToWriter(b *testing.B) {
	for _, tc := range []struct {
		name  string
		n     int
		fastq bool
	}{{"longFASTA", 8 << 20, false}, {"shortFASTQ", 150, true}} {
		b.Run(tc.name, func(b *testing.B) {
			s := &seq.Seq{Seq: bytes.Repeat([]byte{'A'}, tc.n)}
			if tc.fastq {
				s.Qual = bytes.Repeat([]byte{'!'}, tc.n)
			}
			record := Record{Name: []byte("s"), Seq: s}
			w := &xopen.Writer{Writer: bufio.NewWriterSize(io.Discard, 65536)}
			b.SetBytes(int64(len(s.Seq) + len(s.Qual)))
			b.ReportAllocs()
			for b.Loop() {
				record.FormatToWriter(w, 60)
			}
			if err := w.Writer.Flush(); err != nil {
				b.Fatal(err)
			}
		})
	}
}
