# sketches

[![Go Reference](https://pkg.go.dev/badge/github.com/shenwei356/bio/sketches.svg)](https://pkg.go.dev/github.com/shenwei356/bio/sketches)


This package provides iterators for k-mer and k-mer sketches 
([Minimizer](https://academic.oup.com/bioinformatics/article/20/18/3363/202143),
 [Scaled MinHash](https://f1000research.com/articles/8-1006),
 [Closed Syncmers](https://peerj.com/articles/10805/)).
K-mers are either encoded (k<=32) or hashed (arbitrary k, using [ntHash](https://github.com/will-rowe/nthash)) into `uint64`.

Related projects:

- [kmers](https://github.com/shenwei356/kmers) provides manipulations for bit-packed k-mers (k<=32, encoded in `uint64`).
- [kmcp](https://github.com/shenwei356/kmcp) uses this package.

## Benchmark

Each operation processes the same 1,024-base DNA sequence (seed 11).
The protein benchmarks include translation. The table reports medians from
five runs after one warm-up on an AMD Ryzen 7 PRO 6850U with Go 1.27.5
(linux/amd64, bio `85a3047`). The time range spans the fastest and slowest runs.

| Benchmark | Median ns/op | Range (ns/op) | B/op | Allocs/op |
|---|---:|---:|---:|---:|
| `KmerIterator` | 4,908 | 4,852–5,426 | 0 | 0 |
| `HashIterator` | 6,165 | 5,957–6,419 | 24 | 1 |
| `SimHashIterator` | 49,712 | 48,704–53,385 | 48 | 1 |
| `ProteinIterator` | 9,553 | 9,410–10,489 | 432 | 2 |
| `MinimizerSketch` | 30,064 | 29,156–31,807 | 104 | 4 |
| `SyncmerSketch` | 56,049 | 54,376–60,803 | 200 | 6 |
| `ProteinMinimizerSketch` | 14,388 | 14,109–15,118 | 512 | 5 |

Run from the repository root and discard the first round.

```sh
for round in 0 1 2 3 4 5; do
    GOMAXPROCS=16 go test -p 1 -run '^$' -bench . -benchmem -benchtime=500ms -count=1 ./sketches
done
```

## History

This package was originally maintained in [unikmer](https://github.com/shenwei356/unikmer).
