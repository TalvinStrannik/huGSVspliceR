# Call single-nucleotide variants from a site table

Call SNVs with one statistical test or with a classifier saved by
SNPSimulatoR.

## Usage

``` r
callSnvs(
  sites,
  criteria = "entropy",
  rate = DEFAULT_RATE,
  adjust = "BH",
  model = "log_reg",
  probability = FALSE,
  file = NULL
)
```

## Arguments

- sites:

  A site table from `pileupBaseCounts` or `makeSiteTable`, a count file,
  or a data.frame with the count columns

- criteria:

  One of `entropy`, `binomial`, `poisson`, `fisher`, `counting` and
  `ml`. Default value is `entropy`

- rate:

  Substitution probability used by `binomial` and `poisson`. Default
  value is 0.001

- adjust:

  `"BH"` or `"none"`. Default value is `"BH"`

- model:

  `"log_reg"`, a path to an RDS file, or an `SNPModel`. Used when
  `criteria = "ml"`. Default value is `"log_reg"`

- probability:

  If `TRUE` and `criteria = "ml"`, `ML_Prediction` is the SNP
  probability. Default value is `FALSE`

- file:

  Optional VCF path. `NULL`, the default, does not write a file

## Value

A one-sample `RangedSummarizedExperiment`. The score is a column of
`rowData`

## Details

The default criterion is `entropy`. `binomial` and `poisson` use `rate`
as the probability of a non-reference read. That rate defaults to
1/1000, a human polymorphism scale. Fisher does not use `rate`.
`counting` stores the reference-read fraction, which is not a p-value.

`adjust = "BH"` adds a Benjamini-Hochberg column `p_adjust` for
`entropy`, `binomial`, `fisher` and `poisson`. Counting and the
classifier are left unchanged.

`criteria = "ml"` scores `model`. The default `"log_reg"` is the bundled
chromosome 22 logistic regression. A path, an `SNPModel`, or a
one-caller `SNPTrainResult` from SNPSimulatoR is accepted.
`probability = TRUE` stores the SNP probability in `ML_Prediction`.
Otherwise that column is the class label 0 or 1, and the probability
stays in `ML_Probability`.

The human genome is only the default annotation of the surrounding
helpers. This function itself sees nucleotide counts.

## Examples

``` r
counts <- makeSiteTable(system.file(
    "extdata", "test_pileup.csv", package = "huGSVspliceR"
))
callSnvs(counts, criteria = "entropy")
#> class: RangedSummarizedExperiment 
#> dim: 3 1 
#> metadata(0):
#> assays(4): A C G T
#> rownames(3): chr1:100 chr1:200 chr1:300
#> rowData names(3): reference entropy p_adjust
#> colnames(1): sample
#> colData names(0):
```
