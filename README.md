# bio - a lightweight and high-performance bioinformatics package for Golang

[![Go Reference](https://pkg.go.dev/badge/github.com/shenwei356/bio.svg)](https://pkg.go.dev/github.com/shenwei356/bio)
[![Go Report Card](https://goreportcard.com/badge/github.com/shenwei356/bio)](https://goreportcard.com/report/github.com/shenwei356/bio)



For random access by ID or region in plain or BGZF-compressed FASTA and FASTQ,
see [fai](seqio/fai). To retrieve [all records with the same ID](seqio/fai#duplicate-ids)
in input order, use `Faidx.Matches` with a compact `.fai.bin` index. Text
indexes keep the first record per key. The legacy [fqi](seqio/fqi) wrapper
is deprecated.

## Install

    go get -u github.com/shenwei356/bio

## Support

Please [open an issue](https://github.com/shenwei356/bio/issues) to report bugs,
propose new functions or ask for help.

## License

Copyright (c) 2013-2021, Wei Shen (shenwei356@gmail.com)

[MIT License](https://github.com/shenwei356/bio/blob/master/LICENSE)
