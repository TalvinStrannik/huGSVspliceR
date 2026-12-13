# Extract genomic coordinates of splice sites from exon-exon junctions

Extraction of the genomic coordinates of splice sites using
experimentally detected exon-exon junctions.

## Usage

``` r
extractSpliceSitesFromJunctions(junctions, minReads = 5)
```

## Arguments

- junctions:

  character string specifying the name of the tab-delimited TXT file
  with experimentally detected exon-exon junctions. This file must
  contain the following fields: i) eej_id - exon-exon junction ID; ii)
  gene_id - gene ID; iii) seqnames - name of chromosome or scaffold with
  prefix "chr"; iv) start - start coordinate of exon-exon junction
  (genomic position of the last nucleotide in the upstream exon); v)
  end - end coordinate of exon-exon junction (genomic position of the
  first nucleotide in the downstream exon); vi) strand - strand
  information about exon-exon junction location; vii-...) ... -
  (optionally) one or more samples with summarized raw RNA-Seq reads
  spanning exon-exon junction.

- minReads:

  an integer argument. It is a threshold for minimal coverage
  (sequencing depth) of exon-exon junction (in raw reads). Default value
  is 5 but can be specified by the user.

## Value

object of class list containing two GRanges objects with genomic
coordinates of 5' and 3' splice sites.

## Author

Vasily V. Grinev, Nadzeya A. Boyeva.

## Examples

``` r
ex <- system.file("extdata", package = "huGSVspliceR")
extractSpliceSitesFromJunctions(junctions = file.path(ex, "test_eejs.txt"))
#> $fiveSSs
#> GRanges object with 2 ranges and 3 metadata columns:
#>       seqnames    ranges strand |      eej_id     gene_id   sample1
#>          <Rle> <IRanges>  <Rle> | <character> <character> <integer>
#>   [1]     chr1    98-106      + |        EEJ1       GENE1        10
#>   [2]     chr1   394-402      - |        EEJ2       GENE1        15
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome; no seqlengths
#> 
#> $threeSSs
#> GRanges object with 2 ranges and 3 metadata columns:
#>       seqnames    ranges strand |      eej_id     gene_id   sample1
#>          <Rle> <IRanges>  <Rle> | <character> <character> <integer>
#>   [1]     chr1   180-202      + |        EEJ1       GENE1        10
#>   [2]     chr1   298-320      - |        EEJ2       GENE1        15
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome; no seqlengths
#> 
```
