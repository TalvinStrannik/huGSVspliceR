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
  file = NULL,
  threads = 1L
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

  Per-read probability of a non-reference base, used by `binomial` and
  `poisson`. Default value is 0.001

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

The default criterion is `entropy`. When the reference base is not the
most frequent base, half of that majority count is added to the
reference before the entropy is calculated. The statistic is
`2 * depth * entropy` on the natural log, and the reported value is the
upper tail of a chi-square distribution with 3 degrees of freedom
(Yatskou et al., 2023). A pure reference site stays near 1. A homozygous
alternate allele is rewritten as an even mixture, so it receives the
same value as a site split evenly between two bases. The chi-square tail
ranks sites. A cutoff such as 0.05 does not estimate the false-positive
rate of a sequencing-error model.

`binomial` is the upper tail of a binomial count of non-reference reads.
`poisson` is the upper tail of a Poisson count with mean `depth * rate`.
Both use `rate` as the probability that one read does not match the
reference. The default `0.001` is that per-read probability.

`fisher` is a two-sided Fisher exact test. The sample row is the
alternate count and the reference count. The control row is `0` and the
depth, a second sample of the same depth with no alternate read. A
non-reference read is evidence against that null. `rate` is not used.
The binomial tail is the caller that places a per-read error probability
in the null. `counting` stores the reference-read fraction, which is not
a p-value.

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
