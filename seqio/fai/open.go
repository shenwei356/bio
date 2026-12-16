package fai

import (
	"bufio"
	"bytes"
	"compress/gzip"
	"errors"
	"fmt"
	"io"
	"os"
	"regexp"
	"strings"
)

// Format selects the grammar independently of the text or binary index layout.
type Format string

const (
	Auto  Format = "" // detect the first record marker
	FASTA Format = "FASTA"
	FASTQ Format = "FASTQ"
)

// magic distinguishes compact indexes even when their suffixes match.
func (f Format) magic() string {
	if f == FASTQ {
		return magicFASTQ
	}
	return magicFASTA
}

// Options configures Open. The zero value selects defaults by input format.
type Options struct {
	Format    Format // Auto, FASTA or FASTQ
	IndexFile string // .fai.bin selects compact storage, other names select text
	IDRegexp  string // optional first capture group for text index creation
	Rebuild   bool   // replace the selected index even if it already exists
	NoMmap    bool   // use positional reads for plain files
}

// DetectFormat reads the first marker of a plain or BGZF file, skipping a BOM
// and leading empty lines. Empty or comment-only files default to FASTA.
func DetectFormat(path string) (Format, error) {
	f, compressed, err := openFile(path)
	if err != nil {
		return Auto, err
	}
	defer f.Close()
	var input io.Reader = f
	if compressed {
		gz, err := gzip.NewReader(f)
		if err != nil {
			return Auto, err
		}
		defer gz.Close()
		input = gz
	}
	r := bufio.NewReader(input)
	if b, _ := r.Peek(3); bytes.Equal(b, []byte{0xef, 0xbb, 0xbf}) {
		r.Discard(3)
	}
	for {
		c, err := r.ReadByte()
		if err == io.EOF {
			return FASTA, nil
		}
		if err != nil {
			return Auto, err
		}
		switch c {
		case '@':
			return FASTQ, nil
		case '>', ';':
			return FASTA, nil
		case '\n', '\r':
			continue
		default:
			return Auto, fmt.Errorf("%s: invalid FASTA/Q input or compression not supported", path)
		}
	}
}

// Open builds or opens an index for FASTA or FASTQ. The default path is
// path+".fai" for FASTA and path+".fai.bin" for FASTQ with ordinary IDs.
func Open(path string, opts Options) (*Faidx, error) {
	var err error
	if opts.Format == Auto {
		opts.Format, err = DetectFormat(path)
		if err != nil {
			return nil, err
		}
	}
	if opts.Format != FASTA && opts.Format != FASTQ {
		return nil, fmt.Errorf("unknown format %q", opts.Format)
	}
	var re *regexp.Regexp
	if opts.IDRegexp != "" {
		re, err = compileID(opts.IDRegexp)
		if err != nil {
			return nil, err
		}
	}
	return openIndex(path, opts, re)
}

// openIndex selects one index before checking for an existing file.
func openIndex(path string, opts Options, re *regexp.Regexp) (*Faidx, error) {
	index := opts.IndexFile
	if index == "" {
		if re != nil {
			return nil, errors.New("specify a text index path for custom IDs")
		}
		index = path + ".fai"
		if opts.Format == FASTQ {
			index = path + CompactExt
		}
	}
	_, err := os.Lstat(index)
	build := opts.Rebuild || os.IsNotExist(err)
	if err != nil && !os.IsNotExist(err) {
		return nil, err
	}
	if strings.HasSuffix(index, CompactExt) {
		if re != nil {
			return nil, errors.New("compact indexes require default ID parsing")
		}
		if build {
			if err := createCompact(path, index, opts.Format, runRows); err != nil {
				return nil, err
			}
		}
		src, err := openCompact(path, index, opts.Format.magic())
		if err != nil {
			return nil, err
		}
		return &Faidx{format: opts.Format, source: src}, nil
	}
	var fa Index
	var fq FastqIndex
	if build {
		fa, fq, err = createText(path, index, opts.Format, re)
	} else {
		fa, fq, err = readText(index, opts.Format)
	}
	if err != nil {
		return nil, err
	}
	return newReader(path, opts.Format, fa, fq, !opts.NoMmap)
}

// New opens the standard FASTA index, preserving the original FASTA-only API.
func New(path string) (*Faidx, error) { return NewWithCustomExt(path, path+".fai") }

// NewWithCustomExt opens or builds a FASTA index at the given path.
func NewWithCustomExt(path, index string) (*Faidx, error) {
	re := IDRegexp
	if strings.HasSuffix(index, CompactExt) || re != nil && re.String() == defaultIDRegexp {
		re = nil
	}
	return openIndex(path, Options{Format: FASTA, IndexFile: index, NoMmap: !MapWholeFile}, re)
}

// NewWithIndex opens a FASTA file using the supplied five-column index.
func NewWithIndex(path string, idx Index) (*Faidx, error) {
	return newReader(path, FASTA, idx, nil, MapWholeFile)
}

// NewWithFastqIndex opens a FASTQ file using the supplied six-column index.
func NewWithFastqIndex(path string, idx FastqIndex, mapped bool) (*Faidx, error) {
	return newReader(path, FASTQ, nil, idx, mapped)
}

// newReader binds immutable metadata to a reader with its own access mode.
func newReader(path string, format Format, fa Index, fq FastqIndex, mapped bool) (*Faidx, error) {
	src, err := newSource(path, mapped && len(fa)+len(fq) > 0, false)
	if err != nil {
		return nil, err
	}
	return &Faidx{format: format, Index: fa, FastqIndex: fq, source: src}, nil
}
