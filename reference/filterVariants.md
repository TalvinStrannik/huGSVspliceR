# Filter variants in a VCF object

Filter variants by genomic region, QUAL, depth and allele fraction.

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

  object of class `VCF`, or a character string giving the path to a VCF
  file.

- regions:

  object of class `GRanges`, or a character string giving the path to a
  tab-delimited file. This file should include three mandatory
  fields: i) `seqnames` - chromosome name; ii) `start` - start
  coordinate; iii) `end` - end coordinate. Default value is `NULL`,
  which keeps every range.

- depth:

  numeric value giving the minimum INFO/DP. Default value is 1, which
  keeps every site.

- minAlleleFraction:

  numeric value giving the minimum allele fraction from GENO/AD. Default
  value is `NULL`, which skips this filter.

- score:

  numeric value giving the minimum QUAL. Default value is `NULL`, which
  skips this filter.

- minHeterozygosity:

  numeric value giving the minimum INFO/MMsum divided by INFO/DP.
  Default value is 0.

- minAlleleHeterozygosity:

  numeric value giving the minimum of the largest INFO/MM count divided
  by INFO/DP. Default value is 0.

- index:

  a logical value, `TRUE` or `FALSE`. If `TRUE`, bgzip the file and
  write a tabix index. Used only when `file` is not `NULL`. Default
  value is `FALSE`.

- file:

  character string giving the path to a VCF file to write. Default value
  is `NULL`, which returns the object and skips the file.

## Value

object of class `CollapsedVCF` with the variants that passed the
filters. The same object is written when `file` is not `NULL`.

## Details

The depth filter uses INFO/DP. It runs when that field is present and
`depth` is greater than 1. `minHeterozygosity` is INFO/MMsum divided by
INFO/DP. `minAlleleHeterozygosity` is the largest INFO/MM count divided
by INFO/DP. A value of 0 leaves that ratio unfiltered.
`minAlleleFraction` uses GENO/AD. It runs when that field is present.
The fraction is the first alternate depth divided by the sum of the
reference depth and that alternate depth. A record is kept when the
largest fraction across samples reaches the threshold. A sample whose
depth vector has fewer than two values is ignored. A filter that needs a
missing INFO or GENO field is skipped. A FILTER value of `.` is replaced
by `PASS`.

## See also

[`exportSnvsToVcf`](https://talvinstrannik.github.io/huGSVspliceR/reference/exportSnvsToVcf.md),
[`benchmarkVariants`](https://talvinstrannik.github.io/huGSVspliceR/reference/benchmarkVariants.md),
[`callSnvs`](https://talvinstrannik.github.io/huGSVspliceR/reference/callSnvs.md)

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
