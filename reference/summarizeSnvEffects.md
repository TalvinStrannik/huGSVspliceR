# Summarize how called SNVs change splice-site strength

Summarize the MaxEntScan score of each overlapping splice site before
and after the called substitution.

## Usage

``` r
summarizeSnvEffects(calls, sites, genome)
```

## Arguments

- calls:

  object of class `CollapsedVCF`, or a character string giving the path
  to a VCF file.

- sites:

  object of class `GRangesList` with `fiveSSs` and `threeSSs`, or one
  object of class `GRanges`. A single `GRanges` must be all width 9 or
  all width 23.

- genome:

  object of class `BSgenome` or `DNAStringSet`, or a character string
  giving the name of a BSgenome package.

## Value

object of class `GRanges`. An empty range is returned when nothing
overlaps. Metadata columns:

- site_type:

  `donor` or `acceptor`.

- score_ref:

  MaxEntScan score of the reference sequence.

- score_alt:

  MaxEntScan score after the substitution.

- delta:

  `score_alt` minus `score_ref`.

## Details

`sites` is the object of class `GRangesList` returned by
[`extractSpliceSitesFromGtf`](https://talvinstrannik.github.io/huGSVspliceR/reference/extractSpliceSitesFromGtf.md)
or
[`extractSpliceSitesFromJunctions`](https://talvinstrannik.github.io/huGSVspliceR/reference/extractSpliceSitesFromJunctions.md),
or one `GRanges` of sites that already have the MaxEnt width (9 for a
donor, 23 for an acceptor). A single `GRanges` is treated as a donor
when every range has width 9 and as an acceptor when every range has
width 23. The numeric score is calculated by
[`VarCon::calculateMaxEntScanScore`](https://rdrr.io/pkg/VarCon/man/calculateMaxEntScanScore.html)
in the package VarCon.

## References

Yeo G., Burge C. B. (2004). Maximum entropy modeling of short sequence
motifs with applications to RNA splicing signals. Journal of
Computational Biology 11, 377-394.

## See also

[`applySnvsToSpliceSites`](https://talvinstrannik.github.io/huGSVspliceR/reference/applySnvsToSpliceSites.md),
[`scoreSpliceSites`](https://talvinstrannik.github.io/huGSVspliceR/reference/scoreSpliceSites.md),
[`callSnvs`](https://talvinstrannik.github.io/huGSVspliceR/reference/callSnvs.md)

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
