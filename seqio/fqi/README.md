# fqi

Use `fqi` to retrieve bases and ASCII quality scores by read ID or region
from plain or BGZF-compressed FASTQ. Ordinary gzip lacks the block
boundaries needed for random access.

| Index | Best suited to | Lookup | BGZF positioning |
|---|---|---|---|
| Compact binary `.fqi` | Many short reads | Search on disk, verify ID and parse the full record | Virtual offset, no `.gzi` |
| Standard six-column `.fai` | Long reads, small regions, [samtools fqidx](https://www.htslib.org/doc/samtools-fqidx.html) | Load IDs in a map and read just the requested spans | Uncompressed offsets plus `.gzi` |

`New(path)` opens `path + ".fqi"` first. If absent, it opens or creates
`path + ".fai"`. An unreadable, stale or damaged preferred index reports
an error. To select a specific format, use `NewWithCustomExt` as below.

```go
package main

import (
    "fmt"
    "log"

    "github.com/shenwei356/bio/seqio/fqi"
)

func main() {
    path := "reads.fq.gz"
    reads, err := fqi.NewWithCustomExt(path, path+".fqi")
    if err != nil {
        log.Fatal(err)
    }
    defer reads.Close()

    bases, qualities, err := reads.SubSeq("read1", 2, -1)
    if err != nil {
        log.Print(err)
        return
    }
    fmt.Printf("@read1\n%s\n+\n%s\n", bases, qualities)
}
```

## Building and opening indexes

- `NewWithCustomExt(path, indexPath)` opens or creates the given index.
  A `.fqi` suffix selects the binary format. Other suffixes select the
  [standard text format](https://www.htslib.org/doc/faidx.html).
- Use `CreateCompact(path, path+".fqi")` to rebuild the compact index.
  It checks source size and modification time on open. Rebuild after
  editing, touching or recompressing the file. These checks cannot detect
  all changes that preserve both size and timestamp.
- Use `Create(path, path+".fai")` to rebuild the standard index and its
  BGZF `.gzi` if applicable. A custom index path must be distinct from
  the FASTQ file and its `.gzi`. `Read` loads the standard index and
  `NewWithIndex` reuses it. A stale text index may silently return wrong data.
- `reads.IsCompact()` reports which format is open. The exported
  `reads.Index` map is nil for compact readers.
- The default key is the first word after `@`. Queries return the first
  record for duplicate IDs. For custom keys, use a text index with
  `CreateWithIDRegexp` or `CreateWithFullHead`. Tabs in custom keys become spaces.
- Sequence and quality lines must wrap at the same width within each
  record. The last line may be shorter. LF and CRLF are supported.
  An empty file yields an empty index. An empty read is rejected.

For a single pass over the input, consider [fastx](../fastx).

## Compact format, version 1

This package defines the binary format. HTSlib's text FASTQ indexes
can also have a `.fqi` suffix. Use `.fai` for those files with this package.
All integers below are little-endian.

- The 32-byte header contains `FQI` followed by version byte 1, a 32-bit
  encoding (0 plain, 1 BGZF), and three 64-bit fields for source size in
  bytes, modification time in Unix nanoseconds and record count.
- Each 20-byte row contains the first eight SHA-256 digest bytes of the ID,
  a 64-bit position and the 32-bit uncompressed byte length of the entire
  record, including the header and line breaks. The maximum record size
  is 4,294,967,295 bytes. Plain files use byte offsets. BGZF uses the
  compressed block address in the high 48 bits and the in-block position
  in the low 16 bits.
- Rows are sorted by unsigned hash, then position. Duplicate keys and hash
  collisions retain every position. Lookup compares the original ID before
  accepting a candidate.
- The directory stores the last 64-bit hash and IEEE CRC-32 of each page
  of up to 204 rows. The last four bytes contain the IEEE CRC-32 of the
  header and directory together. The reader loads the directory at open
  and validates data pages on demand.

Building uses sorted runs of up to 1,048,576 rows. Larger builds need
temporary space in the index directory for 20 bytes per record in addition
to the staged output. Querying a small interval still reads one whole record.

## Queries

- `Seq(id)` returns a complete read. `SubSeq(id, start, end)` uses the same
  1-based inclusive coordinates as [fai](../fai). Negative positions count
  from the end, so `-4, -1` selects the final four bases of a read of length
  four or more. `Base(id, pos)` returns a single base and quality byte.
- Results are in input order and can be modified in place. For a reverse
  complement, pass both slices to `seq.NewSeqWithQualWithoutValidation` with
  the appropriate alphabet and call `RevComInplace` to reverse qualities too.
- `SeqNotCleaned` and `SubSeqNotCleaned` preserve internal line breaks.
  All queries return `ErrSeqNotExists` for an unknown ID. An empty interval
  returns two empty slices. An invalid base position returns `ErrPositionOutOfRange`.
- A reader supports concurrent queries. Wait for them to finish before
  calling `Close`. To disable memory mapping for plain files with a text index, set
  `fqi.MapWholeFile = false` before opening readers.
