# Extract splice sites from a GTF or GFF file

Turn exon annotations into donor and acceptor ranges.

## Usage

``` r
extractSpliceSitesFromGtf(exons)
```

## Arguments

- exons:

  A `GRanges` of exons, or the path of a GTF, GFF3 or gzipped annotation
  file. Exon rows need a `transcript_id`

## Value

A list with `fiveSSs` and `threeSSs`, each a `GRanges`. Both ranges are
sorted

## Details

Exons are grouped by `transcript_id`, or by `Name` when that column is
missing. The gaps between those exons become the junctions. Donor ranges
are 9 bp and acceptor ranges are 23 bp. Chromosome names are written in
UCSC style. Only chromosomes 1-22, X, Y and M are kept. `chrMT` is
renamed to `chrM`.

## Examples

``` r
ex <- system.file("extdata", package = "huGSVspliceR")
extractSpliceSitesFromGtf(exons = file.path(ex, "test_annotation.gtf"))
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
