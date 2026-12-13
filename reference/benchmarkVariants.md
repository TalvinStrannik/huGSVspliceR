# Compare called variants with a truth set

Count true positives, false positives and false negatives by chromosome,
position and allele.

## Usage

``` r
benchmarkVariants(
  refVcf,
  queryVcf,
  featureTable = FALSE,
  nPositions = NULL,
  file = NULL
)
```

## Arguments

- refVcf:

  A `VCF` object or the path of the truth VCF

- queryVcf:

  A `VCF` object or the path of the called VCF

- featureTable:

  If `TRUE`, attach a per-variant table as the `featureTable` attribute.
  Default value is `FALSE`

- nPositions:

  Number of positions at which a variant could have been called. `NULL`,
  the default, leaves `TN` and `MCC` as `NA`

- file:

  CSV path for the per-variant table. `NULL`, the default, does not
  write that table. A path also builds the table when `featureTable` is
  `FALSE`

## Value

A data.frame with rows `SNVs`, `INDELs` and `ALL`. Columns are `TP`,
`FP`, `FN`, `TN`, `Precision`, `Recall`, `F1` and `MCC`. The per-variant
table is the `featureTable` attribute when it is built

## Details

Records are split into SNV and indel classes by the length of REF and
ALT. Metrics are reported for each class and for all records together.
Precision is `TP / (TP + FP)`. Recall is `TP / (TP + FN)`. F1 is their
harmonic mean. Precision and F1 are `NA` when the query has no variants
of that class. Recall is 0 in that case when the truth set is not empty.
MCC needs `nPositions`, the number of positions that could have been
called. True negatives are `nPositions - TP - FP - FN`. Without
`nPositions`, `TN` and `MCC` are `NA`.

## Examples

``` r
ex <- system.file("extdata", package = "huGSVspliceR")
workDir <- tempdir()
file.copy(
    file.path(ex, "test_truth.vcf"),
    file.path(workDir, "ref.vcf"),
    overwrite = TRUE
)
#> [1] TRUE
file.copy(
    file.path(ex, "test_query.vcf"),
    file.path(workDir, "query.vcf"),
    overwrite = TRUE
)
#> [1] TRUE
benchmarkVariants(
    refVcf = file.path(workDir, "ref.vcf"),
    queryVcf = file.path(workDir, "query.vcf")
)
#>        TP FP FN TN Precision Recall  F1 MCC
#> SNVs    1  1  1 NA       0.5    0.5 0.5  NA
#> INDELs  0  0  0 NA        NA     NA  NA  NA
#> ALL     1  1  1 NA       0.5    0.5 0.5  NA
```
