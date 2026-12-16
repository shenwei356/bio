package fai

import (
	"bytes"
	"container/list"
	"io"
	"sync"
	"testing"

	"github.com/shenwei356/bgzip"
)

// TestBlockCache checks eviction, caller ownership and reads spanning the short
// final block. A single slot forces buffer reuse between unequal block sizes.
func TestBlockCache(t *testing.T) {
	data := []byte("abcDEFGHij")
	cache := blockCache{src: bytes.NewReader(data), entries: []bgzip.Entry{{Uncompressed: 3}, {Uncompressed: 8}}, slots: 1, byID: make(map[int]*list.Element)}
	var wg sync.WaitGroup
	for i := 0; i < 8; i++ {
		wg.Go(func() {
			for off := range len(data) + 1 {
				buf := make([]byte, 6)
				n, err := cache.ReadAt(buf, int64(off))
				want := data[off:min(len(data), off+len(buf))]
				if n != len(want) || !bytes.Equal(buf[:n], want) || (n < len(buf) && err != io.EOF) || (n == len(buf) && err != nil) {
					t.Errorf("offset %d: %q %v", off, buf[:n], err)
				}
				clear(buf)
			}
		})
	}
	wg.Wait()
	if len(cache.byID) != 1 || cache.recent.Len() != 1 {
		t.Fatal("cache exceeded its capacity")
	}
}
