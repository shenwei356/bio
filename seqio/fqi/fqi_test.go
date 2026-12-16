package fqi_test

import (
	"errors"
	"os"
	"path/filepath"
	"testing"

	"github.com/shenwei356/bio/seqio/fai"
	"github.com/shenwei356/bio/seqio/fqi"
)

// TestLegacyIndexSelection keeps New's text fallback and compact preference.
func TestLegacyIndexSelection(t *testing.T) {
	path := filepath.Join(t.TempDir(), "reads.fq")
	if err := os.WriteFile(path, []byte("@r\nACT\n+\n123\n"), 0600); err != nil {
		t.Fatal(err)
	}
	const foreign = "r\t3\t3\t3\t4\t9\n"
	if err := os.WriteFile(path+".fqi", []byte(foreign), 0600); err != nil {
		t.Fatal(err)
	}
	check := func(compact bool) {
		t.Helper()
		r, err := fqi.New(path)
		if err != nil {
			t.Fatal(err)
		}
		defer r.Close()
		if r.IsCompact() != compact || (r.Index == nil) != compact {
			t.Fatalf("expected compact=%v", compact)
		}
		if s, q, err := r.Seq("r"); err != nil || string(s) != "ACT" || string(q) != "123" {
			t.Fatalf("Seq: %q %q %v", s, q, err)
		}
	}
	check(false)
	if data, err := os.ReadFile(path + ".fai"); err != nil || string(data) != foreign {
		t.Fatalf("expected a separate .fai: %q %v", data, err)
	}
	if _, err := os.Stat(path + fqi.CompactExt); !errors.Is(err, os.ErrNotExist) {
		t.Fatalf("unexpected compact index: %v", err)
	}
	if data, err := os.ReadFile(path + ".fqi"); err != nil || string(data) != foreign {
		t.Fatalf("changed .fqi: %q %v", data, err)
	}
	if err := fqi.CreateCompact(path, path+fqi.CompactExt); err != nil {
		t.Fatal(err)
	}
	check(true)
	if err := os.WriteFile(path+fqi.CompactExt, []byte("broken"), 0600); err != nil {
		t.Fatal(err)
	}
	if r, err := fqi.New(path); err == nil {
		r.Close()
		t.Fatal("bypassed a damaged compact index")
	}
	if err := os.Remove(path + fqi.CompactExt); err != nil {
		t.Fatal(err)
	}
	check(false)
}

// TestLegacyReader checks paired return values and shared error identities.
func TestLegacyReader(t *testing.T) {
	path := filepath.Join(t.TempDir(), "reads.fq")
	if err := os.WriteFile(path, []byte("@r\nAC\nGT\n+\n12\n34\n"), 0600); err != nil {
		t.Fatal(err)
	}
	if _, err := fqi.Create(path, path+".fai"); err != nil {
		t.Fatal(err)
	}
	idx, err := fqi.Read(path + ".fai")
	if err != nil {
		t.Fatal(err)
	}
	r, err := fqi.NewWithIndex(path, idx)
	if err != nil {
		t.Fatal(err)
	}
	defer r.Close()
	if s, q, err := r.SeqNotCleaned("r"); err != nil || string(s) != "AC\nGT" || string(q) != "12\n34" {
		t.Fatalf("raw read: %q %q %v", s, q, err)
	}
	if b, q, err := r.Base("r", -1); err != nil || b != 'T' || q != '4' {
		t.Fatalf("last base: %c %c %v", b, q, err)
	}
	for _, pos := range []int{-5, 0, 5} {
		if _, _, err := r.Base("r", pos); !errors.Is(err, fqi.ErrPositionOutOfRange) || !errors.Is(err, fai.ErrPositionOutOfRange) {
			t.Fatalf("position %d: %v", pos, err)
		}
	}
	if _, _, err := r.Base("missing", 1); !errors.Is(err, fqi.ErrSeqNotExists) || !errors.Is(err, fai.ErrSeqNotExists) {
		t.Fatalf("missing ID: %v", err)
	}
}

// TestLegacyCustomIDs checks both convenience constructors and explicit index paths.
func TestLegacyCustomIDs(t *testing.T) {
	path := filepath.Join(t.TempDir(), "reads.fq")
	if err := os.WriteFile(path, []byte("@r/1 pair\nAC\n+\n12\n"), 0600); err != nil {
		t.Fatal(err)
	}
	index := path + ".custom.fai"
	if idx, err := fqi.CreateWithFullHead(path, index); err != nil || idx["r/1 pair"].Length != 2 {
		t.Fatalf("full key: %v %v", idx, err)
	}
	if _, err := fqi.CreateWithIDRegexp(path, index, `^([^/]+)/`); err != nil {
		t.Fatal(err)
	}
	r, err := fqi.NewWithCustomExt(path, index)
	if err != nil {
		t.Fatal(err)
	}
	defer r.Close()
	if s, q, err := r.SubSeq("r", 2, 2); err != nil || string(s) != "C" || string(q) != "2" {
		t.Fatalf("custom key: %q %q %v", s, q, err)
	}
}

// TestZeroFqidx preserves the legacy zero value's closed state.
func TestZeroFqidx(t *testing.T) {
	var f fqi.Fqidx
	if _, _, err := f.Seq("x"); !errors.Is(err, os.ErrClosed) {
		t.Fatalf("zero reader: %v", err)
	}
	if _, _, err := f.SeqNotCleaned("x"); !errors.Is(err, os.ErrClosed) {
		t.Fatalf("zero reader (raw): %v", err)
	}
	if f.IsCompact() || f.Stream() != nil || f.Close() != nil {
		t.Fatal("zero reader has a backing source")
	}
}
