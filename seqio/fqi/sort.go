package fqi

import (
	"bufio"
	"cmp"
	"container/heap"
	"fmt"
	"io"
	"math"
	"os"
	"slices"
)

// rowSorter stores only fixed-width keys and positions, never the FASTQ IDs.
// Large inputs share one temporary file for all sorted runs.
type rowSorter struct {
	dir   string // same directory as the staged index
	limit int    // maximum number of rows staged in memory
	rows  []compactRow
	count uint64
	tmp   *os.File
	runs  runHeap
}

// add receives a validated FASTQ record and its original location.
func (s *rowSorter) add(r Record, pos uint64, length int64) error {
	if length > math.MaxUint32 {
		return fmt.Errorf("record %q exceeds the .fqi limit of %d bytes", r.Name, uint64(math.MaxUint32))
	}
	if len(s.rows) == s.limit {
		if err := s.spill(); err != nil {
			return err
		}
	}
	// Keep small inputs small and avoid repeated large slice growth.
	if len(s.rows) == 1<<16 && cap(s.rows) < s.limit {
		s.rows = slices.Grow(s.rows, s.limit-len(s.rows))
	}
	s.rows = append(s.rows, compactRow{idHash(r.Name), pos, uint32(length)})
	s.count++
	return nil
}

// compareRows breaks hash ties by original input order, also across runs.
func compareRows(a, b compactRow) int {
	if a.hash != b.hash {
		return cmp.Compare(a.hash, b.hash)
	}
	return cmp.Compare(a.pos, b.pos)
}

// spill writes a sorted run and uses a bounded section for its merge cursor.
func (s *rowSorter) spill() error {
	if s.tmp == nil {
		tmp, err := os.CreateTemp(s.dir, ".fqi-runs-*")
		if err != nil {
			return err
		}
		s.tmp = tmp
	}
	slices.SortFunc(s.rows, compareRows)
	w := bufio.NewWriterSize(s.tmp, 256<<10)
	for _, row := range s.rows {
		if _, err := w.Write(row.appendTo(w.AvailableBuffer())); err != nil {
			return err
		}
	}
	if err := w.Flush(); err != nil {
		return err
	}
	n := int64(len(s.rows))
	section := io.NewSectionReader(s.tmp, (int64(s.count)-n)*rowSize, n*rowSize)
	s.runs = append(s.runs, &run{in: bufio.NewReaderSize(section, 64<<10), left: n})
	s.rows = s.rows[:0]
	return nil
}

// merge streams rows in order, with no temporary runs for small inputs.
func (s *rowSorter) merge(emit func(compactRow) error) error {
	if s.tmp == nil {
		slices.SortFunc(s.rows, compareRows)
		for _, row := range s.rows {
			if err := emit(row); err != nil {
				return err
			}
		}
		return nil
	}
	if err := s.spill(); err != nil {
		return err
	}
	s.rows = nil
	for _, r := range s.runs {
		if err := r.next(); err != nil {
			return err
		}
	}
	heap.Init(&s.runs)
	for len(s.runs) > 0 {
		r := s.runs[0]
		if err := emit(r.row); err != nil {
			return err
		}
		if r.left == 0 {
			heap.Pop(&s.runs)
		} else {
			if err := r.next(); err != nil {
				return err
			}
			heap.Fix(&s.runs, 0)
		}
	}
	return nil
}

// close removes the run file even when indexing or merging failed.
func (s *rowSorter) close() {
	if s.tmp != nil {
		s.tmp.Close()
		os.Remove(s.tmp.Name())
	}
}

// run keeps one decoded row at the head of a sorted section.
type run struct {
	in   *bufio.Reader
	left int64 // unread rows after the current one
	row  compactRow
}

// next consumes one complete row. Premature EOF is an error.
func (r *run) next() error {
	p, err := r.in.Peek(rowSize)
	if err != nil {
		return err
	}
	r.row = decodeRow(p)
	r.in.Discard(rowSize)
	r.left--
	return nil
}

// runHeap implements heap.Interface for the k-way merge.
type runHeap []*run

func (h runHeap) Len() int           { return len(h) }
func (h runHeap) Less(i, j int) bool { return compareRows(h[i].row, h[j].row) < 0 }
func (h runHeap) Swap(i, j int)      { h[i], h[j] = h[j], h[i] }
func (h *runHeap) Push(x any)        { *h = append(*h, x.(*run)) }
func (h *runHeap) Pop() any {
	old := *h
	*h = old[:len(old)-1]
	return old[len(old)-1]
}
