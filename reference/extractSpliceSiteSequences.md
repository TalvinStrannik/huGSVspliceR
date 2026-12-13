# Extract splice-site sequences from a reference genome

Read the reference bases that cover each donor or acceptor range.

## Usage

``` r
extractSpliceSiteSequences(spliceSites, genome = "BSgenome.Hsapiens.UCSC.hg38")
```

## Arguments

- spliceSites:

  A `GRanges`, or the path of a tab-delimited file with columns
  `seqnames`, `start`, `end` and `strand`

- genome:

  A BSgenome, a DNAStringSet, or the name of a BSgenome package. Default
  value is `BSgenome.Hsapiens.UCSC.hg38`

## Value

A `DNAStringSet` of the splice-site sequences

## Details

`spliceSites` is a `GRanges` or the path of a tab-delimited file. The
columns are `seqnames`, `start`, `end` and `strand`. Extra columns are
kept. Pass `fiveSSs` or `threeSSs` from
`extractSpliceSitesFromJunctions` or `extractSpliceSitesFromGtf`.
Sequence names have the form `chr:start-end_str+`.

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
