/*
Package fai builds and queries indexes for plain or BGZF-compressed FASTA and FASTQ.

Open(path, Options{}) detects the format from the input. FASTA defaults to
a five-column .fai and FASTQ to a compact .fai.bin. Set Options.IndexFile
to path+".fai" or path+".fai.bin" to choose either layout for either format.
Set Options.Rebuild after editing or recompressing the input. Recompress
ordinary gzip with bgzip before indexing.

Text indexes allow direct interval reads. FASTQ uses a sixth column for
the quality offset. BGZF requires a .gzi, rebuilt if missing. Compact
indexes use byte offsets for plain files and virtual offsets for BGZF,
without a .gzi. Each lookup reads the entire record, which must be smaller
than 4 GiB including its header and line endings. Opening a compact index
fails if the source file size changes. A change in modification time alone
produces a warning on standard error and allows queries to continue.

SubSeq reads bases. SubSeqWithQual also returns ASCII qualities for FASTQ
and nil qualities for FASTA. FASTQ reads must be nonempty and wrap sequence
and quality lines at the same width. New, Create, Read and NewWithIndex
retain their original FASTA signatures. When building a text index, each
FASTA record requires uniform line widths except for the final line.
Use a compact index for irregular wrapping.

Matches iterates over all indexed occurrences of an ID in input order.
Compact indexes store every occurrence. Text indexes keep the first and
report skipped duplicates at build time. Single-record queries return
the first match with either layout.

Lines starting with ';' before the first FASTA header are skipped, including
FHR metadata lines starting with ';~'. Comment-only files produce an empty index.
Text indexes retain uncompressed byte offsets. Comments
are not stored in the index or returned with sequences. Lines starting with ';'
after the first header are not skipped.

The FASTA index structure was adapted from [biogo] and interval queries from [faidx].

# General Usage

	reader, err := fai.Open("reads.fq.gz", fai.Options{})
	checkErr(err)
	defer reader.Close()
	bases, qualities, err := reader.SubSeqWithQual("read1", 2, -1)
	checkErr(err)

# FASTA API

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

# Extended SubSeq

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
	          1:12    A C G T N a c g t n
	        -12:-1    A C G T N a c g t n

Examples:

	// last 12 bases
	seq, err := faidx.SubSeq("cel-mir-2", -12, -1)
	checkErr(err)

# Advanced Usage

Use `fai.New(path)` for a standard index or
`fai.NewWithCustomExt(path, path+".fai.bin")` for a compact index.
The default key is the sequence ID. Use Matches to iterate over duplicate IDs.

To use full headers as keys, build a separate text index with
`fai.CreateWithFullHead(path, path+".seqkit.fai")`, then pass the returned
index to `fai.NewWithIndex(path, index)`. To extract a different field,
use `fai.CreateWithIDRegexp(path, indexPath, pattern)` with a capturing group.

# More Advanced Usages

For plain files, Open accepts Options.NoMmap. Legacy constructors use MapWholeFile.
For BGZF with a text index, SetCacheSize(32 << 20) enables a 32 MiB cache
of decoded blocks. The default is zero. Configure it before concurrent
queries. Stream returns a seekable view of the uncompressed input for
text indexes. Its size is an upper bound for BGZF. Close readers after use.

	// change the global variable
	fai.MapWholeFile = false

	// then do other things

[biogo]: https://github.com/biogo/biogo/blob/master/io/seqio/fai/fai.go
[faidx]: https://github.com/brentp/faidx/blob/master/faidx.go
*/
package fai
