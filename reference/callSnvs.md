# Call single-nucleotide variants from a site table

Call SNVs with one statistical test or with a classifier saved by
SNPSimulatoR.

## Usage

``` r
callSnvs(
  sites,
  criteria = "binomial",
  rate = DEFAULT_RATE,
  adjust = "BH",
  model = "log_reg",
  probability = FALSE,
  file = NULL,
  threads = 1L
)
```

## Arguments

- sites:

  A site table from `pileupBaseCounts` or `makeSiteTable`, a count file,
  or a data.frame with the count columns

- criteria:

  One of `binomial`, `poisson`, `fisher`, `entropy`, `counting` and
  `ml`. Default value is `binomial`

- rate:

  Per-read probability of a non-reference base, used by `binomial`,
  `poisson` and `fisher`. Default value is 0.001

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

- threads:

  Workers for the statistical callers and for classifier features.
  Default value is 1

## Value

A one-sample `RangedSummarizedExperiment`. The score is a column of
`rowData`

## Details

The default criterion is `binomial`, the exact binomial test of the
non-reference count. The null is `Binomial(depth, rate)` and the
reported value is the upper tail, the same probability as `binom.test`
with `alternative = "greater"`.

`poisson` is the exact Poisson test of that count. The null mean is
`depth * rate`. The reported value is the upper tail, the same
probability as `poisson.test` with `alternative = "greater"`.

`fisher` is a one-sided Fisher exact test of the same count against
`rate`. The sample row is the alternate count and the reference count.
The control row is an integer error sample whose alternate fraction is
`rate`. Its depth is the smallest multiple of the nearest integer to
`1/rate` that is at least the site depth, and its alternate count is the
nearest integer to `control depth * rate`. For the default rate `0.001`
that multiple is 1000, so a site of depth 100 is compared with 1
alternate read and 999 reference reads. The reported value is the upper
tail, the same probability as `fisher.test` with
`alternative = "greater"`. A site with no alternate read returns 1.

All three use `rate` as the probability that one read does not match the
reference. The default `0.001` is that per-read probability.

`entropy` is the Shannon entropy of the A, C, G and T fractions, on the
natural log. The statistic is `2 * depth * entropy`, and the reported
value is the upper tail of a chi-square distribution with 4 degrees of
freedom, one per base (Yatskou et al., 2023). The reference distribution
is a single base. A homozygous reference site and a homozygous alternate
site both have entropy 0 and a value of 1. A site split across bases has
a larger statistic and a smaller value. The chi-square tail ranks that
mixture. A cutoff such as 0.05 does not estimate the false-positive rate
of a sequencing-error model.

`counting` stores the reference-read fraction, which is not a p-value.

`adjust = "BH"` adds a Benjamini-Hochberg column `p_adjust` for
`entropy`, `binomial`, `fisher` and `poisson`. Counting and the
classifier are left unchanged.

`threads` is the worker count for the statistical callers and for the
features used by `criteria = "ml"`. The default is 1.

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
callSnvs(counts)
#> class: RangedSummarizedExperiment 
#> dim: 3 1 
#> metadata(0):
#> assays(4): A C G T
#> rownames(3): chr1:100 chr1:200 chr1:300
#> rowData names(3): reference binomial p_adjust
#> colnames(1): sample
#> colData names(0):
```
