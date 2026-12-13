# Benchmark called variants against reference variants

This function performs benchmarking of called variants against reference
variants based on chromosome, position and allele identity.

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

  A VCF object or the path of the truth VCF variants. Valid data format
  is \*.vcf.

- queryVcf:

  A VCF object or the path of the called VCF

- featureTable:

  logical argument, whether to build the feature table that links each
  variant to its predicted classification outcome (TP - true positive,
  FP - false positive, FN - false negative). Default value is FALSE. The
  table is attached as the `featureTable` attribute of the returned
  metrics.

- nPositions:

  Number of positions at which a variant could have been called. Used
  for true negatives and MCC. `NULL`, the default, leaves `TN` and `MCC`
  as `NA`

- file:

  character string giving the CSV path for the feature table. `NULL`,
  the default, does not write that table. A path also builds the table
  when `featureTable` is FALSE.

## Value

A data frame of benchmarking metrics. When the feature table is built,
it is attached as the `featureTable` attribute.

## Details

    The function splits variants into two classes (SNV and INDEL)
    based on the length of REF and ALT alleles and reports metrics
    separately for each class and for all variants together.
    \strong{Precision} is calculated as \code{TP / (TP + FP)}.
    \strong{Recall} is calculated as \code{TP / (TP + FN)}.
    \strong{F1} is the harmonic mean of precision and recall.
    When no variants of a given class were found by the query
    (\code{TP + FP = 0}), \strong{Precision} and \strong{F1} are
    reported as \code{NA}, because they are undefined in this case.
    \strong{Recall} is reported as 0 in this case, because all
    truth variants of this class were missed.
    \strong{MCC} needs the number of positions that were eligible for a
    call. Pass that count as \code{nPositions}. True negatives are
    \code{nPositions - TP - FP - FN}. Without \code{nPositions},
    \code{TN} and \code{MCC} are \code{NA}

## Author

Liudmila S. Varaniuk.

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
