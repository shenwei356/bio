package fai

import (
	"bytes"
	"errors"
	"fmt"
	"io"
	"math"
	"os"
	"runtime"

	"github.com/edsrzf/mmap-go"
	"github.com/shenwei356/bgzip"
)

// ErrSeqNotExists identifies an absent key in either index format.
var ErrSeqNotExists = errors.New("sequence not exists")

// source owns the input, mapping, BGZF decoder and optional compact directory.
type source struct {
	file    *os.File
	mapped  mmap.MMap
	bgzf    *bgzip.Reader
	blocks  *bgzip.Index
	compact *compactIndex
	Reader  io.ReaderAt // uncompressed positions for text indexes
	Limit   int64       // upper bound on logical size, physical size in compact mode
}

// newSource configures access once. Only text indexes require a block directory.
func newSource(path string, mapped, compact bool) (*source, error) {
	file, compressed, err := openFile(path)
	if err != nil {
		return nil, err
	}
	s := &source{file: file, Reader: file}
	if err = s.init(compressed, mapped, compact); err != nil {
		s.Close()
		return nil, err
	}
	return s, nil
}

func (s *source) init(compressed, mapped, compact bool) error {
	info, err := s.file.Stat()
	if err != nil {
		return err
	}
	s.Limit = info.Size()
	if compressed {
		if !compact {
			s.blocks, err = loadGZI(s.file)
			if err != nil {
				return fmt.Errorf("load %s.gzi: %w", s.file.Name(), err)
			}
			s.Limit = 1 << 16
			if n := len(s.blocks.Entries); n > 0 {
				last := s.blocks.Entries[n-1]
				if last.Uncompressed > math.MaxInt64-1<<16 || last.Compressed >= uint64(info.Size()) {
					return errors.New("invalid BGZF index extent")
				}
				s.Limit += int64(last.Uncompressed)
			}
		}
		s.bgzf, err = bgzip.NewReader(s.file, runtime.GOMAXPROCS(0))
		if err == nil && !compact {
			s.Reader, err = s.bgzf.ReaderAt(s.blocks)
		}
		return err
	}
	if mapped && s.Limit > 0 {
		s.mapped, err = mmap.Map(s.file, mmap.RDONLY, 0)
		if err == nil {
			s.Reader = bytes.NewReader(s.mapped)
		}
	}
	return err
}

// IsCompact reports whether lookups use the on-disk ID directory.
func (s *source) IsCompact() bool { return s.compact != nil }

// Close releases all backing resources. Repeated calls are safe.
func (s *source) Close() error {
	if s == nil || s.file == nil {
		return nil
	}
	var err error
	if s.mapped != nil {
		err = s.mapped.Unmap()
	}
	if s.bgzf != nil {
		err = errors.Join(err, s.bgzf.Close())
	}
	if s.compact != nil {
		err = errors.Join(err, s.compact.file.Close())
	}
	err = errors.Join(err, s.file.Close())
	*s = source{}
	return err
}
