# Count A, C, G and T coverage in a BAM file

Count A, C, G and T read coverage at piled positions.

## Usage

``` r
pileupBaseCounts(
  bamFile,
  gr = "SeqInfo",
  canonicalOnly = TRUE,
  depth = 1e+06,
  baseq = 20,
  mapq = 20,
  coverage = NULL,
  genome = "BSgenome.Hsapiens.UCSC.hg38",
  threads = 1L,
  file = NULL
)
```

## Arguments

- bamFile:

  A `BamFile` or the path of a BAM file

- gr:

  `"SeqInfo"` uses every contig in the BAM header. A `GRanges` supplies
  the regions directly. Any other string is the path of a region file

- canonicalOnly:

  Drop contigs outside chromosomes 1-22, X, Y, M and MT when `TRUE`.
  Default value is `TRUE`

- depth:

  Maximum overlapping alignments at one position. Default value is `1e6`

- baseq:

  Minimum base quality. Default value is 20

- mapq:

  Minimum mapping quality. Default value is 20

- coverage:

  Minimum sum of the A, C, G and T nucleotide counts. `NULL` keeps every
  piled position

- genome:

  BSgenome package name, a BSgenome object, or named reference
  sequences. Default value is `BSgenome.Hsapiens.UCSC.hg38`

- threads:

  Workers for the pileup. Default value is 1, which stays in the current
  process. A larger value uses a PSOCK cluster and needs this package to
  be installed

- file:

  Optional CSV path. `NULL`, the default, does not write a file

## Value

A `RangedSummarizedExperiment` with assays `A`, `C`, `G` and `T`

## Details

Alignments in `bamFile` are piled up. `bamFile` may be a file name or a
`BamFile`. `gr = "SeqInfo"` uses every contig in the BAM header. A
`GRanges` is used as the scan regions. Any other value of `gr` is a
tab-separated region file with columns `seqnames`, `start` and `end`.

A position is kept when it passes the base-quality, mapping-quality and
coverage filters. The result is a one-sample site table: one assay for
each of A, C, G and T, and the reference base on the row ranges. Pass
that object to
[`callSnvs()`](https://talvinstrannik.github.io/huGSVspliceR/reference/callSnvs.md).

The table is kept in memory. Chunk files are read back in full and bound
into that one table. `file` writes that table to a CSV path. `NULL` does
not write a file. `bamFile` and a region file in `gr` are paths, not
names inside a working directory.

`genome` is the name of a BSgenome package, a BSgenome object, or any
named set of sequences whose names match the BAM contigs. The example
alignment `na12878_chr22.bam` in `inst/extdata` is a window of the
public 10x Genomics NA12878 BAM on GRCh37 chromosome 22, positions
17038600-17039150. `na12878_chr22.fa` is that same window, and
`na12878_chr22.csv` is the site table counted from it. The default
`genome` is hg38. Pairing this BAM with that default looks up GRCh37
coordinates in hg38. Pass the shipped FASTA as a `DNAStringSet`, as the
vignette does, or pass another GRCh37 sequence. Canonical chromosomes
are 1-22, X, Y, M and MT, with or without a `chr` prefix. Set
`canonicalOnly = FALSE` to keep every contig in the header.

## Examples

``` r
bam <- system.file("extdata", "ex1.bam", package = "Rsamtools")
if (nzchar(bam)) {
    workDir <- tempfile("pileup")
    dir.create(workDir)
    file.copy(
        c(bam, paste0(bam, ".bai")),
        file.path(workDir, c("ex1.bam", "ex1.bam.bai"))
    )
    link <- Rsamtools::BamFile(file.path(workDir, "ex1.bam"))
    info <- Rsamtools::seqinfo(link)
    ref <- Biostrings::DNAStringSet(vapply(
        Seqinfo::seqlengths(info),
        function(n) paste(rep("A", n), collapse = ""),
        character(1)
    ))
    names(ref) <- as.character(Seqinfo::seqnames(info))
    pileupBaseCounts(
        bamFile = link,
        gr = "SeqInfo",
        canonicalOnly = FALSE,
        baseq = 0,
        mapq = 0,
        genome = ref,
        threads = 1
    )
}
#> class: RangedSummarizedExperiment 
#> dim: 3136 1 
#> metadata(0):
#> assays(4): A C G T
#> rownames(3136): seq1:1 seq1:2 ... seq2:1566 seq2:1567
#> rowData names(1): reference
#> colnames(1): ex1
#> colData names(0):
```
