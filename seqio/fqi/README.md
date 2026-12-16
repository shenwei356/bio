# fqi

**Deprecated.** See [fai](../fai) for FASTQ usage and examples.
The wrapper keeps the original FASTQ method signatures and shares the index
and reader implementation with `fai`.

| Existing code | Replacement |
|---|---|
| `fqi.NewWithCustomExt(path, index)` | `fai.Open(path, fai.Options{Format: fai.FASTQ, IndexFile: index})` |
| `reader.SubSeq(id, start, end)` | `reader.SubSeqWithQual(id, start, end)` |
| `reader.Seq(id)` | `reader.SubSeqWithQual(id, 1, -1)` |
| `reader.Index` | `reader.FastqIndex` |
| `fqi.Create(path, index)` | `fai.CreateFastq(path, index, "")` |
| `fqi.Read(index)` | `fai.ReadFastq(index)` |

`fqi.New(path)` still opens an existing `.fai.bin` first, then opens or
creates `.fai`. For FASTQ, `fai.Open(path, fai.Options{})` opens or creates
`.fai.bin` even if a text index already exists. Both ignore `.fqi` files.

Legacy queries return the first matching record. To retrieve every record
with the same ID, use [`fai.Faidx.Matches`](../fai#duplicate-ids) with a compact index.
