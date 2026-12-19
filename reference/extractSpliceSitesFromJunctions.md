# Extract splice sites from exon-exon junctions

Extract a donor window and an acceptor window from each exon-exon
junction.

## Usage

``` r
extractSpliceSitesFromJunctions(junctions, minReads = 5)
```

## Arguments

- junctions:

  data.frame, or a character string giving the path to a tab-delimited
  TXT file. This file should include six mandatory fields: i) `eej_id` -
  junction identifier; ii) `gene_id` - gene identifier; iii)
  `seqnames` - chromosome name; iv) `start` - last nucleotide of the
  upstream exon; v) `end` - first nucleotide of the downstream exon; vi)
  `strand` - strand. Further columns are sample counts of reads that
  span the junction. Valid format is `"txt"`.

- minReads:

  integer giving the minimum count in at least one sample column. `NULL`
  skips the filter. Default value is 5.

## Value

named object of class `GRangesList` with two elements:

- fiveSSs:

  donor splice sites. Each range is 9 bp.

- threeSSs:

  acceptor splice sites. Each range is 23 bp.

## Details

`start` is the last nucleotide of the upstream exon. `end` is the first
nucleotide of the downstream exon. The donor window is 9 bp and the
acceptor window is 23 bp, the widths
[`scoreSpliceSites`](https://talvinstrannik.github.io/huGSVspliceR/reference/scoreSpliceSites.md)
expects. The window is placed on the exon boundary and flipped for the
minus strand. Columns after `strand` are sample counts. A junction is
kept when at least one sample reaches `minReads`. A table with no count
columns is left unfiltered.

## See also

[`extractSpliceSitesFromGtf`](https://talvinstrannik.github.io/huGSVspliceR/reference/extractSpliceSitesFromGtf.md),
[`extractSpliceSiteSequences`](https://talvinstrannik.github.io/huGSVspliceR/reference/extractSpliceSiteSequences.md),
[`scoreSpliceSites`](https://talvinstrannik.github.io/huGSVspliceR/reference/scoreSpliceSites.md)

## Examples

``` r
ex <- system.file("extdata", package = "huGSVspliceR")
extractSpliceSitesFromJunctions(junctions = file.path(ex, "test_eejs.txt"))
#> GRangesList object of length 2:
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
