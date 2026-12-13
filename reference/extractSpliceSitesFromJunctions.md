# Extract splice sites from exon-exon junctions

Turn each junction into a donor window and an acceptor window.

## Usage

``` r
extractSpliceSitesFromJunctions(junctions, minReads = 5)
```

## Arguments

- junctions:

  A data.frame or the path of a tab-delimited file. Columns are
  `eej_id`, `gene_id`, `seqnames`, `start`, `end` and `strand`. Further
  columns are sample counts of reads that span the junction

- minReads:

  Minimum count in at least one sample column. `NULL` skips the filter.
  Default value is 5

## Value

A list with `fiveSSs` and `threeSSs`, each a `GRanges`

## Details

`start` is the last nucleotide of the upstream exon. `end` is the first
nucleotide of the downstream exon. The donor window is 9 bp and the
acceptor window is 23 bp, the widths `scoreSpliceSites` expects. The
window is placed on the exon boundary and flipped for the minus strand.
Columns after `strand` are sample counts. A junction is kept when at
least one sample reaches `minReads`. A table with no count columns is
not filtered.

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
