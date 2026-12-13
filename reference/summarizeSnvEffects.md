# Summarise how called SNVs change splice-site strength

Overlap called SNVs with donor and acceptor sites and report the
MaxEntScan score before and after the substitution.

## Usage

``` r
summarizeSnvEffects(calls, sites, genome)
```

## Arguments

- calls:

  A `CollapsedVCF` or a VCF path

- sites:

  Splice-site ranges, or a list with `fiveSSs` and `threeSSs`

- genome:

  A BSgenome, a DNAStringSet, or a BSgenome package name

## Value

A `GRanges` with `score_ref`, `score_alt` and `delta`. An empty range is
returned when nothing overlaps

## Details

`sites` is the list returned by `extractSpliceSitesFromGtf` or
`extractSpliceSitesFromJunctions`, or one `GRanges` of sites that
already have the MaxEnt width (9 for a donor, 23 for an acceptor). A
single `GRanges` is treated as a donor when every range has width 9 and
as an acceptor when every range has width 23. `calls` is a
`CollapsedVCF` or the path of a VCF file. `genome` is a BSgenome, a
DNAStringSet, or the name of a BSgenome package. The human package name
is only the default elsewhere. The numeric score is calculated by
[`VarCon::calculateMaxEntScanScore`](https://rdrr.io/pkg/VarCon/man/calculateMaxEntScanScore.html).

## Examples

``` r
if (requireNamespace("VarCon", quietly = TRUE)) {
    genome <- Biostrings::DNAStringSet(
        c(chr1 = paste(rep("A", 30), collapse = ""))
    )
    Biostrings::subseq(genome, start = 10, width = 9) <- "CAGGTAAGT"
    sites <- GenomicRanges::GRanges("chr1:10-18:+")
    vcf <- exportSnvsToVcf(makeSiteTable(data.frame(
        position = "chr1:12",
        reference = "G",
        A = 0L, C = 8L, G = 2L, T = 0L,
        entropy = 0.01,
        stringsAsFactors = FALSE
    )), score = "entropy", phred = FALSE)
    summarizeSnvEffects(vcf, sites, genome)
}
#> GRanges object with 1 range and 4 metadata columns:
#>       seqnames    ranges strand |   site_type score_ref score_alt     delta
#>          <Rle> <IRanges>  <Rle> | <character> <numeric> <numeric> <numeric>
#>   [1]     chr1     10-18      + |       donor     10.86     10.16      -0.7
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome; no seqlengths
```
