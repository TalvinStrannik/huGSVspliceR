# Benchmark called variants against a truth set

Benchmark called variants by chromosome, position and allele.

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

  object of class `VCF`, or a character string giving the path to the
  truth VCF.

- queryVcf:

  object of class `VCF`, or a character string giving the path to the
  called VCF.

- featureTable:

  a logical value, `TRUE` or `FALSE`. If `TRUE`, attach a per-variant
  table as the `featureTable` attribute. Default value is `FALSE`.

- nPositions:

  integer giving the number of positions at which a variant could have
  been called. Default value is `NULL`, which leaves `TN` and `MCC` as
  `NA`.

- file:

  character string giving the path to a CSV file for the per-variant
  table. Default value is `NULL`, which skips that file. A path also
  builds the table when `featureTable` is `FALSE`.

## Value

data.frame object with rows `SNVs`, `INDELs` and `ALL`, and with
columns:

- TP:

  true positives.

- FP:

  false positives.

- FN:

  false negatives.

- TN:

  true negatives. `NA` when `nPositions` is `NULL`.

- Precision:

  `TP / (TP + FP)`.

- Recall:

  `TP / (TP + FN)`.

- F1:

  harmonic mean of precision and recall.

- MCC:

  Matthews correlation coefficient. `NA` when `nPositions` is `NULL`.

The `featureTable` attribute, when built, is a data.frame with columns:

- CHROM:

  chromosome name.

- POS:

  position.

- REF:

  called reference allele.

- REF.truth:

  truth reference allele.

- ALT:

  alternate allele.

- type:

  `SNP` or `INDEL`.

- tag:

  `TP`, `FP` or `FN`.

## Details

Records are split into SNV and indel classes by the length of REF and
ALT. Metrics are reported for each class and for all records together.
Precision is `TP / (TP + FP)`. Recall is `TP / (TP + FN)`. F1 is their
harmonic mean. Precision and F1 are `NA` when the query has no variants
of that class. Recall is 0 when the query is empty and the truth set is
not. MCC uses `nPositions`, the number of positions that could have been
called. True negatives are `nPositions - TP - FP - FN`. With the default
`nPositions = NULL`, `TN` and `MCC` are `NA`.

## See also

[`filterVariants`](https://talvinstrannik.github.io/huGSVspliceR/reference/filterVariants.md),
[`exportSnvsToVcf`](https://talvinstrannik.github.io/huGSVspliceR/reference/exportSnvsToVcf.md)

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
