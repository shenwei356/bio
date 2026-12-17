# fai

[Documentation](https://pkg.go.dev/github.com/shenwei356/bio/seqio/fai).

Use `fai.Open` to retrieve records or intervals by ID from plain or BGZF-compressed
FASTA and FASTQ. Recompress ordinary gzip with bgzip before indexing.

```go
// Read bases and FASTQ qualities from the second base through the end.
func readRegion(path, id string) (bases, qualities []byte, err error) {
    reader, err := fai.Open(path, fai.Options{})
    if err != nil {
        return nil, nil, err
    }
    defer reader.Close()
    return reader.SubSeqWithQual(id, 2, -1)
}
```

The zero value detects the input format from the first record. Set `Format`
to `fai.FASTA` or `fai.FASTQ` for a known format. Empty input defaults to FASTA.
The default index depends on the format, even if the other layout exists.

| IndexFile | Default for | Lookup | BGZF positioning |
|---|---|---|---|
| `path+".fai"` | FASTA | Load names, read only requested spans | Uncompressed byte offsets plus `.gzi` |
| `path+".fai.bin"` | FASTQ | Search on disk, verify ID and read the whole record | Virtual offsets, no `.gzi` |

- New text, compact and `.gzi` indexes use `0666` subject to the process
  umask, like `os.Create`. Rebuilding also respects the existing permissions.
  Temporary sort files use `0600`.
- Text indexes have five columns for FASTA and a sixth column for the
  FASTQ quality offset. The reader rebuilds a missing `.gzi`. A broken
  `.gzi` symlink returns an error and stays in place.
  `Entry(id)` and `Entries()` access metadata for either format. Only the corresponding
  map (`Index` or `FastqIndex`) is allocated. Compact readers keep neither map.
- `SubSeq` reads bases only. `SubSeqWithQual` returns matching ASCII quality
  scores for FASTQ and nil qualities for FASTA. Both use 1-based inclusive
  positions. Negative positions count from the end. `Base(id, 0)` returns
  `ErrPositionOutOfRange`. Unknown IDs return
  `ErrSeqNotExists`. For a known ID, an empty interval returns a non-nil
  empty sequence. FASTQ reads must be nonempty and wrap bases and
  qualities at the same width. The last line may be shorter.
- `WriteRecord(w, id, width)` and `WriteSubSeq(w, id, start, end, width)`
  write the first matching record with `id` as the header. Use
  `WriteSubSeqAs(w, id, header, start, end, width)` to label a region.
  Use a buffered writer and check both write and flush errors. Width zero
  disables wrapping. FASTQ bases and quality scores use the same width.
  With text indexes, intervals over 1,048,576 bases use a 256 KiB buffer
  shared by the two fields. Compact lookups still decode the entire record.
- The default key is the first word. See [duplicate IDs](#duplicate-ids).
  For custom keys, specify a separate text index path and `Options.IDRegexp`
  with a capture group. Reuse the same settings for every open.
- Set `Rebuild: true` after editing or recompressing the input. A stale
  index can return incorrect data even when the file size stays the same.
  Automatic discovery ignores `.fqi` files.
- Set `NoMmap: true` to disable mapping for plain files with text indexes.
  Concurrent queries are supported. Wait for all queries before closing.

## Duplicate IDs

The default key is the first word of the header. Records with different IDs
remain separate even when their sequences are identical.

| Index | `Matches` | `Seq`, `SubSeq`, `SubSeqWithQual` |
|---|---|---|
| Text `.fai` (FASTA default) | First record per key | First record |
| Compact `.fai.bin` (FASTQ default) | All records in input order | First record |

Compact indexes retain every occurrence without a duplicate warning.
`Matches` applies the requested coordinates independently to each record.
When building a text index, the first repeated key triggers a warning and
the final count includes every skipped record. Three records with one ID
contribute two skipped records. Reopening the index emits no duplicate warnings.

```go
// Read all records with the same ID, including both mates of an interleaved pair.
for match, err := range reader.Matches("read1", 1, -1) {
    if err != nil {
        return err
    }
    fmt.Printf("%s\t%s\n", match.Seq, match.Qual)
}
```

Each match owns its slices. The iterator yields nothing for a missing ID.
A read error is the final result and may follow successful matches. Breaking
the loop stops further reads. Single-record methods such as `Seq`, `SubSeq`
and `SubSeqWithQual` still return the first match or `ErrSeqNotExists`.

## FASTA input

Empty files and files containing only LF (`\n`) blank lines produce an empty
index. Leading LF-only blank lines and an initial UTF-8 BOM are ignored, as in
`fastx`. Spaces, tabs, and CRLF blank lines before the first header are rejected.
A `>` header represents a record even when both its ID and sequence are empty.
FASTA records may use CRLF line endings or omit the final newline.
For a text index, each sequence must have the same number of bases and
bytes on every line except the last. The last line may be shorter or use
a different line ending. Trailing blank lines are ignored. Use `.fai.bin`
for irregular wrapping, or rewrap the input and rebuild the text index.
Opening an existing text index does not revalidate the wrapping.
Index rows may exceed 64 KiB. Reading an index reports I/O errors instead of
returning a partial index.

Lines starting with `;` before the first FASTA header are skipped, including
FHR metadata lines starting with `;~`. Comment lines may end in LF or CRLF;
comment-only files produce an empty index, even without a final newline.
Text indexes retain uncompressed byte offsets. Comments are not
stored in the index or returned with sequences, and the input file is unchanged.
Lines starting with `;` after the first header are not skipped and may be indexed
as sequence data or rejected.

The FASTA index structure was adapted from [biogo](https://github.com/biogo/biogo/blob/master/io/seqio/fai/fai.go)
and interval queries from [faidx](https://github.com/brentp/faidx/blob/master/faidx.go).

## Compact format, version 1

The file consists of a 32-byte header, fixed-size rows, a page directory
and a four-byte checksum. All integers are little-endian. Offsets are
zero-based. With `N` records and `P = ceil(N / 204)` pages, the exact size is
`32 + 20*N + 12*P + 4` bytes. There is no padding, even on the last page.

### Header

| Offset | Bytes | Field |
|---:|---:|---|
| 0 | 3 | ASCII `FAI` for FASTA or `FQI` for FASTQ |
| 3 | 1 | Version byte `0x01` |
| 4 | 4 | Encoding, 0 for plain files or 1 for BGZF |
| 8 | 8 | Source file size on disk in bytes |
| 16 | 8 | Source modification time in Unix nanoseconds |
| 24 | 8 | Record count `N`, including duplicate IDs |

### Record rows

Row `i` starts at `32 + 20*i`. The offsets in the table are relative to the row.

| Offset | Bytes | Field |
|---:|---:|---|
| 0 | 8 | First eight SHA-256 digest bytes of the ID, interpreted as an unsigned little-endian integer |
| 8 | 8 | Position of the record in the source file |
| 16 | 4 | Decoded record size, including header and line endings, up to 4,294,967,295 bytes |

Plain files use byte offsets. BGZF virtual offsets store the compressed block
address in the high 48 bits and the position within that block in the low
16 bits. A record may span blocks. No `.gzi` is needed.

Rows sort by unsigned hash, then position. Equal hashes can span pages.
Queries check the original ID of every candidate to distinguish hash collisions
from repeated IDs. The hash is a search key.

### Directory and checksums

The directory starts at `32 + 20*N`. Each 12-byte entry contains the last
hash of a page (8 bytes) followed by the IEEE CRC-32 of that page's encoded
rows (4 bytes). A page holds up to 204 rows, or 4,080 bytes. The final page
checksum covers only the rows present.

The last four bytes of the file are the IEEE CRC-32 of the 32-byte header
concatenated with the directory. The reader checks this checksum at open and
each page checksum before using its rows. Untouched pages are not verified.
The index contains no checksum of the source file contents. Changes that
preserve both its size and modification time can evade the source check.

Opening the index fails if the source file size differs from the stored
size. If only the modification time differs, the reader warns once per
open on standard error and continues without rewriting the index.
Rebuild with `Options.Rebuild` if the file contents changed.

The reader compares modification times exactly, in Unix nanoseconds.
The filesystem determines the precision. For example, Windows
[FILETIME](https://learn.microsoft.com/en-us/windows/win32/sysinfo/file-times)
uses 100-nanosecond units. Copying an unchanged file to another filesystem
can round its timestamp and trigger the warning.

Building uses sorted runs of up to 1,048,576 rows. Larger builds need
temporary space in the index directory for 20 bytes per record in addition
to the staged output. Even a small interval reads the whole record for each match.

## Original FASTA API

    import "github.com/shenwei356/bio/seqio/fai"

    file := "seq.fa"
    faidx, err := fai.New(file)
    checkErr(err)
    defer func() {
        checkErr(faidx.Close())
    }()

    // whole sequence
    seq, err := faidx.Seq("cel-mir-2")
    checkErr(err)

    // single base
    s, err := faidx.Base("cel-let-7", 1)
    checkErr(err)

    // subsequence. start and end are all 1-based
    seq, err := faidx.SubSeq("cel-mir-2", 15, 19)
    checkErr(err)


## Extended SubSeq


For extended SubSeq, negative position is allowed.


This is my custom locating strategy. Start and end are all 1-based.
To better understand the locating strategy, see examples below:


     1-based index    1 2 3 4 5 6 7 8 9 10
    negative index    0-9-8-7-6-5-4-3-2-1
               seq    A C G T N a c g t n
               1:1    A
               2:4      C G T
             -4:-2                c g t
             -4:-1                c g t n
             -1:-1                      n
              2:-2      C G T N a c g t
              1:-1    A C G T N a c g t n

Examples:

    // last 12 bases
    seq, err := faidx.SubSeq("cel-mir-2", -12, -1)
    checkErr(err)

## Advanced Usage

Use `fai.New(path)` for a standard index or
`fai.NewWithCustomExt(path, path+".fai.bin")` for a compact index.
The default key is the sequence ID. Use `Matches` to iterate over duplicate IDs.

To use full headers as keys, build a separate text index with
`fai.CreateWithFullHead(path, path+".seqkit.fai")`, then pass the returned
index to `fai.NewWithIndex(path, index)`. To extract a different field,
use `fai.CreateWithIDRegexp(path, indexPath, pattern)` with a capturing group.

## More Advanced Usages

For the original FASTA constructors on plain files, set MapWholeFile to false before opening readers to disable mmap.
For BGZF with a text index, SetCacheSize(32 << 20) enables a 32 MiB cache
of decoded blocks. The default is zero. Configure it before concurrent
queries. Stream returns a seekable view of the uncompressed input for
text indexes. Its size is an upper bound for BGZF. Close readers after use.

    // change the global variable
    fai.MapWholeFile = false

    // then do other things


## Documentation

[Documentation](https://pkg.go.dev/github.com/shenwei356/bio/seqio/fai).
