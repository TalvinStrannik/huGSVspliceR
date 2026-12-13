# Extract genomic coordinates of splice sites from annotations

Extraction of the genomic coordinates of splice sites using
genomic/transcriptomic annotations.

## Usage

``` r
extractSpliceSitesFromGtf(exons)
```

## Arguments

- exons:

  character string specifying the name of file with input data. Accepted
  formats: GFF2.5/GTF or GFF3 (the gz archive of GFF2.5/GTF or GFF3 file
  is also accepted). The file should include models of genes in
  general/generic feature format with mandatory field "transcript_id".

## Value

object of class list containing two GRanges objects with genomic
coordinates of 5' and 3' splice sites.

## Author

Vasily V. Grinev, Nadzeya A. Boyeva.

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
