# Extract splice sites from a GTF or GFF file

Extract donor and acceptor ranges from exon annotations.

## Usage

``` r
extractSpliceSitesFromGtf(exons)
```

## Arguments

- exons:

  object of class `GRanges` with exon rows, or a character string giving
  the path to a GTF, GFF3 or gzipped annotation file. Exon rows need a
  `transcript_id` field. Valid formats are `"gtf"`, `"gff3"` and `"gz"`.

## Value

named object of class `GRangesList` with two sorted elements of class
`GRanges`:

- fiveSSs:

  donor splice sites. Each range is 9 bp.

- threeSSs:

  acceptor splice sites. Each range is 23 bp.

## Details

Exons are grouped by `transcript_id`, or by `Name` when that column is
missing. The gaps between those exons become the junctions. Donor ranges
are 9 bp and acceptor ranges are 23 bp. Chromosome names are written in
UCSC style. Chromosomes 1-22, X, Y and M are kept. `chrMT` is renamed to
`chrM`.

## See also

[`extractSpliceSitesFromJunctions`](https://talvinstrannik.github.io/huGSVspliceR/reference/extractSpliceSitesFromJunctions.md),
[`extractSpliceSiteSequences`](https://talvinstrannik.github.io/huGSVspliceR/reference/extractSpliceSiteSequences.md),
[`scoreSpliceSites`](https://talvinstrannik.github.io/huGSVspliceR/reference/scoreSpliceSites.md)

## Examples

``` r
ex <- system.file("extdata", package = "huGSVspliceR")
extractSpliceSitesFromGtf(exons = file.path(ex, "test_annotation.gtf"))
#> GRangesList object of length 2:
#> $fiveSSs
#> GRanges object with 1 range and 1 metadata column:
#>       seqnames    ranges strand | transcript_id
#>          <Rle> <IRanges>  <Rle> |   <character>
#>   [1]     chr1   198-206      + |           TX1
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome; no seqlengths
#> 
#> $threeSSs
#> GRanges object with 1 range and 1 metadata column:
#>       seqnames    ranges strand | transcript_id
#>          <Rle> <IRanges>  <Rle> |   <character>
#>   [1]     chr1   280-302      + |           TX1
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome; no seqlengths
#> 
```
