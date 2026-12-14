# Extract splice-site sequences from a reference genome

Extract the reference sequence that covers each donor or acceptor range.

## Usage

``` r
extractSpliceSiteSequences(spliceSites, genome = "BSgenome.Hsapiens.UCSC.hg38")
```

## Arguments

- spliceSites:

  object of class `GRanges`, or a character string giving the path of a
  tab-delimited file. This file should include four mandatory fields: i)
  `seqnames` - chromosome name; ii) `start` - start coordinate; iii)
  `end` - end coordinate; iv) `strand` - strand. Extra columns are kept.

- genome:

  object of class `BSgenome` or `DNAStringSet`, or a character string
  giving the name of a BSgenome package. Default value is
  `"BSgenome.Hsapiens.UCSC.hg38"`.

## Value

object of class `DNAStringSet` with the extracted splice-site sequences.

## Details

Pass `fiveSSs` or `threeSSs` from
[`extractSpliceSitesFromJunctions`](https://talvinstrannik.github.io/huGSVspliceR/reference/extractSpliceSitesFromJunctions.md)
or
[`extractSpliceSitesFromGtf`](https://talvinstrannik.github.io/huGSVspliceR/reference/extractSpliceSitesFromGtf.md).
Sequence names have the form `chr:start-end_str+`.

## See also

[`scoreSpliceSites`](https://talvinstrannik.github.io/huGSVspliceR/reference/scoreSpliceSites.md),
[`extractSpliceSitesFromGtf`](https://talvinstrannik.github.io/huGSVspliceR/reference/extractSpliceSitesFromGtf.md),
[`extractSpliceSitesFromJunctions`](https://talvinstrannik.github.io/huGSVspliceR/reference/extractSpliceSitesFromJunctions.md)

## Examples

``` r
if (requireNamespace("BSgenome.Hsapiens.UCSC.hg38", quietly = TRUE)) {
    coords <- GenomicRanges::GRanges("chr1:100000-100008:+")
    extractSpliceSiteSequences(spliceSites = coords)
}
#> DNAStringSet object of length 1:
#>     width seq                                               names               
#> [1]     9 CACTAAGCA                                         chr1:100000-10000...
```
