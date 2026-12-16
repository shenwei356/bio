package fai

import (
	"container/list"
	"errors"
	"io"
	"sort"
	"sync"

	"github.com/shenwei356/bgzip"
)

// SetCacheSize enables a bounded LRU of decoded BGZF blocks for text indexes.
// Configure before concurrent reads. Zero disables caching.
func (s *source) SetCacheSize(bytes int) error {
	if bytes < 0 {
		return errors.New("negative cache size")
	}
	if s.blocks == nil {
		return nil
	}
	src, err := s.bgzf.ReaderAt(s.blocks)
	if err != nil {
		return err
	}
	s.Reader = src
	if slots := bytes >> 16; slots > 0 {
		s.Reader = &blockCache{src: src, entries: s.blocks.Entries, slots: slots, byID: make(map[int]*list.Element)}
	}
	return nil
}

// blockCache indexes the implicit first block as zero and reuses evicted buffers.
type blockCache struct {
	mu      sync.Mutex
	src     io.ReaderAt
	entries []bgzip.Entry
	slots   int // each block reserves up to 64 KiB
	byID    map[int]*list.Element
	recent  list.List
}

type cachedBlock struct {
	id   int
	data []byte
}

// ReadAt copies into caller-owned storage, so trimming or reversing a result
// never mutates the cache. Large spans bypass it to avoid evicting hot blocks.
func (c *blockCache) ReadAt(p []byte, off int64) (int, error) {
	if len(p) > 1<<16 || off < 0 {
		return c.src.ReadAt(p, off)
	}
	c.mu.Lock()
	defer c.mu.Unlock()
	i := sort.Search(len(c.entries), func(i int) bool { return c.entries[i].Uncompressed > uint64(off) })
	n := 0
	for n < len(p) {
		var start int64
		if i > 0 {
			start = int64(c.entries[i-1].Uncompressed)
		}
		elem := c.byID[i]
		if elem == nil {
			size := int64(1 << 16)
			if i < len(c.entries) {
				size = int64(c.entries[i].Uncompressed) - start
			}
			if size < 1 || size > 1<<16 {
				return n, errors.New("invalid BGZF block extent")
			}
			var b *cachedBlock
			if len(c.byID) == c.slots {
				elem = c.recent.Back()
				b = c.recent.Remove(elem).(*cachedBlock)
				delete(c.byID, b.id)
			} else {
				b = &cachedBlock{data: make([]byte, 1<<16)}
			}
			read, err := c.src.ReadAt(b.data[:size], start)
			if err != nil && !(err == io.EOF && i == len(c.entries)) {
				return n, err
			}
			b.id, b.data = i, b.data[:read]
			elem = c.recent.PushFront(b)
			c.byID[i] = elem
		} else {
			c.recent.MoveToFront(elem)
		}
		data := elem.Value.(*cachedBlock).data
		if off-start >= int64(len(data)) {
			return n, io.EOF
		}
		copied := copy(p[n:], data[off-start:])
		n += copied
		off += int64(copied)
		if i == len(c.entries) && n < len(p) {
			return n, io.EOF
		}
		i++
	}
	return n, nil
}
