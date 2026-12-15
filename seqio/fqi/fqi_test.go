package fqi

import (
	"errors"
	"maps"
	"os"
	"path/filepath"
	"strings"
	"testing"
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

func TestCreateSamtoolsIndex(t *testing.T) {
	// Golden rows from samtools fqidx 1.23.
	for _, tc := range []struct{ name, data, want string }{
		{"wrapped", "@a\nACGT\nGT\n+a\n+@22\n@@\n@b\nGAT\n+\n#@!\n",
			"a\t6\t3\t4\t5\t14\nb\t3\t25\t3\t4\t31\n"},
		{"crlf", "@r\r\nACG\r\nT\r\n+\r\n!@+\r\n+\r\n", "r\t4\t4\t3\t5\t15\n"},
		{"shortFinalCRLF", "@r\nAC\nA\r\n+\n!!\n?\n", "r\t3\t3\t2\t3\t11\n"},
		{"unterminated", "@r\nAG\nGA\n+\n11\n@@", "r\t4\t3\t2\t3\t11\n"},
		{"blanks", "\n@r\nAA\n+\n!!\n\n", "r\t2\t4\t2\t3\t9\n"},
	} {
		t.Run(tc.name, func(t *testing.T) {
			path := filepath.Join(t.TempDir(), "reads.fq")
			writeFile(t, path, tc.data)
			idx, err := Create(path, path+".fai")
			if err != nil {
				t.Fatal(err)
			}
			if got := readFile(t, path+".fai"); got != tc.want {
				t.Fatalf("index = %q, want %q", got, tc.want)
			}
			got, err := Read(path + ".fai")
			if err != nil || !maps.Equal(got, idx) {
				t.Fatalf("Read = %v, %v, want %v", got, err, idx)
			}
		})
	}
}

func TestCreateIDs(t *testing.T) {
	path := filepath.Join(t.TempDir(), "reads.fq")
	out := path + ".custom.fai"
	writeFile(t, path, "\xef\xbb\xbf@a/1\tx y\nAA\n+\n!!\n@a/1 z\nGT\n+\n##\n")
	if _, err := CreateWithIDRegexp(path, out, "^.+"); err == nil {
		t.Fatal("accepted missing capture group")
	}
	idx, err := CreateWithIDRegexp(path, out, `^([^/]+)/`)
	if err != nil || len(idx) != 1 || idx["a"].Start != 12 {
		t.Fatalf("custom ID: %v, %v", idx, err)
	}
	idx, err = CreateWithFullHead(path, out)
	if err != nil || len(idx) != 2 || idx["a/1 x y"].Start != 12 {
		t.Fatalf("full header: %v, %v", idx, err)
	}
	idx, err = Create(path, out)
	if err != nil || len(idx) != 1 || idx["a/1"].Start != 12 {
		t.Fatalf("default ID: %v, %v", idx, err)
	}
	if got := readFile(t, out); got != "a/1\t2\t12\t2\t3\t17\n" {
		t.Fatalf("first duplicate: %q", got)
	}
}

func TestCreateRejectsMalformedFASTQ(t *testing.T) {
	path := filepath.Join(t.TempDir(), "reads.fq")
	out := path + ".fai"
	for _, bad := range []string{
		">r\nAC\n", "@\nAC\n+\n!!\n", "@r\n\n+\n\n",
		"@r\nAC\n", "@r\nAC\n+\n", "@r\nAC\n+\n!", "@r\nAC\n+\n!!!\n",
		"@r\nAC\n+\n!!\n!\n", "@r\nAC\nGT\n+\n!!!!\n", "@r\nACGT\n+\n!!\n!!\n",
		"@r\nAC\nG\nT\n+\n!!\n!!\n", "@r\nAC\nGT\r\n+\n!!\n!!\n",
		"@r\nAC\nGT\n+\n!!\r\n!!\n", "@r\nAC\n+\n!!\r\n",
		"@r\nAC\n+\n! \n", "@r\nA C\n+\n!!!\n",
	} {
		writeFile(t, path, "@good\nA\n+\n!\n"+bad)
		if _, err := Create(path, out); err == nil {
			t.Errorf("accepted %q", bad)
		}
		if _, err := os.Stat(out); !errors.Is(err, os.ErrNotExist) {
			t.Fatalf("left incomplete index: %v", err)
		}
	}
	writeFile(t, out, "old index")
	if _, err := Create(path, out); err == nil || readFile(t, out) != "old index" {
		t.Fatal("failed rebuild changed the previous index")
	}
}

func TestReadInvalidIndex(t *testing.T) {
	path := filepath.Join(t.TempDir(), "reads.fq.fai")
	for _, row := range []string{
		"r\t1\t3\t1\t2", "r\t1\t3\t1\t2\t7\t8", "r\t1\t3\t0\t1\t7",
		"r\t1\t3\t1\t1\t7", "r\t1\t-1\t1\t2\t7", "r\t1\t3\t1\t2\tq",
		"r\t4\t3\t2\t3\t10", "r\t1\t3\t1\t2\t9223372036854775807",
		"r\t9223372036854775807\t3\t1\t3\t7",
	} {
		writeFile(t, path, row)
		if _, err := Read(path); err == nil {
			t.Errorf("accepted index row %q", row)
		}
	}
	if _, err := Read(t.TempDir()); err == nil {
		t.Fatal("ignored index read error")
	}
	id := strings.Repeat("x", 70000)
	writeFile(t, path, id+"\t1\t70002\t1\t2\t70006\r\n")
	if index, err := Read(path); err != nil || index[id].Length != 1 {
		t.Fatalf("long index row: %v", err)
	}
}
