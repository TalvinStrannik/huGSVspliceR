# Filter variants in a VCF object

Keep variants that pass region, score, depth and allele-fraction cuts.

## Usage

``` r
filterVariants(
  vcfFile,
  regions = NULL,
  depth = 1,
  minAlleleFraction = NULL,
  score = NULL,
  minHeterozygosity = 0,
  minAlleleHeterozygosity = 0,
  index = FALSE,
  file = NULL
)
```

## Arguments

- vcfFile:

  A `VCF` object or the path of a VCF file

- regions:

  A `GRanges`, or the path of a tab-delimited file with columns
  `seqnames`, `start` and `end`. `NULL`, the default, does not restrict
  the ranges

- depth:

  Minimum INFO/DP. Default value is 1, which does not drop sites

- minAlleleFraction:

  Minimum allele fraction from GENO/AD. `NULL`, the default, skips this
  filter

- score:

  Minimum QUAL. `NULL`, the default, skips this filter

- minHeterozygosity:

  Minimum INFO/MMsum divided by INFO/DP. Default value is 0

- minAlleleHeterozygosity:

  Minimum largest INFO/MM count divided by INFO/DP. Default value is 0

- index:

  If `TRUE`, bgzip the file and write a tabix index. Used only when
  `file` is not `NULL`. Default value is `FALSE`

- file:

  VCF path. `NULL`, the default, does not write a file

## Value

A `CollapsedVCF` of the variants that passed. The same object is written
when `file` is not `NULL`

## Details

A depth filter uses INFO/DP and runs only when that field is present and
`depth` is greater than 1. `minHeterozygosity` is INFO/MMsum divided by
INFO/DP. `minAlleleHeterozygosity` uses the largest INFO/MM count
divided by INFO/DP. A value of 0 skips either filter.
`minAlleleFraction` uses GENO/AD and runs only when that field is
present. The fraction is the first alternate depth divided by the sum of
the reference depth and that alternate depth. A record is kept when the
largest fraction across samples reaches the threshold. A sample whose
depth vector has fewer than two values is ignored. A FILTER value of `.`
is replaced by `PASS`. `file = NULL` returns the object and does not
write a file.

## Examples

``` r
ex <- system.file("extdata", package = "huGSVspliceR")
workDir <- tempdir()
file.copy(
    file.path(ex, "test_truth.vcf"),
    file.path(workDir, "test.vcf"),
    overwrite = TRUE
)
#> [1] TRUE
filterVariants(
    vcfFile = file.path(workDir, "test.vcf"),
    depth = 5
)
#> class: CollapsedVCF 
#> dim: 2 0 
#> rowRanges(vcf):
#>   GRanges with 5 metadata columns: paramRangeID, REF, ALT, QUAL, FILTER
#> info(vcf):
#>   DataFrame with 1 column: DP
#> info(header(vcf)):
#>       Number Type    Description
#>    DP 1      Integer Read Depth 
#> geno(vcf):
#>   List of length 0: 
```
