# Extract splice-site sequences from a reference genome

Extract the reference sequence that covers each donor or acceptor range.

## Usage

``` r
extractSpliceSiteSequences(spliceSites, genome = "BSgenome.Hsapiens.UCSC.hg38")
```

## Arguments

- spliceSites:

  object of class `GRanges`, or a character string giving the path to a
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

A donor is the exon-intron boundary at the start of an intron. An
acceptor is the intron-exon boundary at the end of that intron. Use the
`fiveSSs` or `threeSSs` object returned by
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
genome <- Biostrings::DNAStringSet(
    c(chr1 = "ACGTACGTACGTACGTACGT")
)
extractSpliceSiteSequences(
    spliceSites = GenomicRanges::GRanges("chr1:1-9:+"),
    genome = genome
)
#> DNAStringSet object of length 1:
#>     width seq                                               names               
#> [1]     9 ACGTACGTA                                         chr1:1-9_str+
```
