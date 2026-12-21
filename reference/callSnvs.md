# Call single-nucleotide variants from a site table

Call single-nucleotide variants with a statistical test or with a
classifier saved by the package SNPSimulatoR.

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

  object of class `RangedSummarizedExperiment` from
  [`pileupBaseCounts`](https://talvinstrannik.github.io/huGSVspliceR/reference/pileupBaseCounts.md)
  or
  [`makeSiteTable`](https://talvinstrannik.github.io/huGSVspliceR/reference/makeSiteTable.md),
  a character string giving the path to a count file, or a data.frame.
  The table should include six mandatory fields: i) `position` - genomic
  position in the form `chrZ:coordinate`; ii) `reference` - reference
  base; iii) `A` - count of A; iv) `C` - count of C; v) `G` - count of
  G; vi) `T` - count of T. `seqnames` and `start` may replace
  `position`.

- criteria:

  character string giving the calling criterion. One of `"binomial"`,
  `"poisson"`, `"fisher"`, `"entropy"`, `"counting"` and `"ml"`. Default
  value is `"binomial"`.

- rate:

  numeric value giving the per-read probability of a non-reference base.
  Used by `"binomial"`, `"poisson"` and `"fisher"`. Default value is
  0.001.

- adjust:

  character string giving the p-value adjustment. `"BH"` adds a
  Benjamini-Hochberg column `p_adjust`. `"none"` keeps the raw values.
  Default value is `"BH"`.

- model:

  character string `"log_reg"`, a character string giving the path to an
  RDS file, or an object of class `SNPModel`. Used when
  `criteria = "ml"`. Default value is `"log_reg"`.

- probability:

  a logical value, `TRUE` or `FALSE`. If `TRUE` and `criteria = "ml"`,
  `ML_Prediction` stores the SNP probability. Default value is `FALSE`.

- file:

  character string giving the path to a VCF file to write. Default value
  is `NULL`, which returns the site table and skips the file.

- threads:

  integer giving the number of workers for the statistical callers and
  for the features used by `criteria = "ml"`. Default value is 1.

## Value

object of class `RangedSummarizedExperiment`. Assays `A`, `C`, `G` and
`T` hold the base counts. Columns of `rowData`:

- reference:

  reference base.

- binomial:

  upper-tail binomial probability. Present when `criteria = "binomial"`.

- poisson:

  upper-tail Poisson probability. Present when `criteria = "poisson"`.

- fisher:

  upper-tail Fisher probability. Present when `criteria = "fisher"`.

- entropy:

  upper-tail chi-square probability. Present when
  `criteria = "entropy"`.

- counting:

  fraction of reads that match the reference. Present when
  `criteria = "counting"`.

- p_adjust:

  Benjamini-Hochberg adjustment of the selected p-value. Present when
  `adjust = "BH"` and the criterion is `binomial`, `poisson`, `fisher`
  or `entropy`.

- ML_Probability:

  SNP probability of the classifier. Present when `criteria = "ml"`.

- ML_Prediction:

  class label 0 or 1, or the SNP probability when `probability = TRUE`.
  Present when `criteria = "ml"`.

## Details

Calling supports one sample at a time: the A, C, G and T assays of a
`RangedSummarizedExperiment` must each have exactly one column. For
multi-sample input, subset to one column and call each sample
separately.

The default criterion is `binomial`, the exact test of the binomial
distribution for the non-reference count. The null is
`Binomial(depth, rate)` and the reported value is the upper tail, the
same probability as `binom.test` with `alternative = "greater"`.

`poisson` is the exact Poisson test of that count. The null mean is
`depth * rate`. The reported value is the upper tail, the same
probability as `poisson.test` with `alternative = "greater"`.

`fisher` is Fisher's exact test of the same count against `rate`. The
2x2 table is built in this function. The sample row is the alternate
count and the reference count. The control row is an integer error
sample whose alternate fraction is `rate`. Its depth is the smallest
multiple of the nearest integer to `1/rate` that is at least the site
depth, and its alternate count is the nearest integer to
`control depth * rate`. For the default rate `0.001` that multiple is
1000, so a site of depth 100 is compared with 1 alternate read and 999
reference reads. The reported value is the upper tail, the same
probability as `fisher.test` with `alternative = "greater"`. A site with
no alternate read returns 1.

`binomial`, `poisson` and `fisher` use `rate` as the probability that
one read does not match the reference. The default `0.001` is that
per-read probability.

`entropy` is the Shannon entropy of the A, C, G and T fractions, on the
natural log. The statistic is `2 * depth * entropy`, and the reported
value is the upper tail of a chi-square distribution with 4 degrees of
freedom, one per base (Yatskou et al., 2023). The reference distribution
is a single base. A homozygous reference site and a homozygous alternate
site both have entropy 0 and a value of 1. A site split across bases has
a larger statistic and a smaller value. The chi-square tail ranks that
mixture. A cutoff such as 0.05 does not estimate the false-positive rate
of a sequencing-error model.

`counting` stores the fraction of reads that match the reference. That
fraction is not a p-value.

`adjust = "BH"` adds a Benjamini-Hochberg column `p_adjust` for
`entropy`, `binomial`, `fisher` and `poisson`. `counting` and `ml` are
left unchanged.

`criteria = "ml"` scores `model`. The default `"log_reg"` is the bundled
chromosome 22 logistic regression. A path, an `SNPModel`, or a
one-caller `SNPTrainResult` from SNPSimulatoR is accepted.
`probability = TRUE` stores the SNP probability in `ML_Prediction`. With
the default `FALSE`, that column is the class label 0 or 1, and the
probability stays in `ML_Probability`. A site whose coverage is not
finite stays in the table. Its `ML_Probability` and `ML_Prediction` are
`NA`. This function reads nucleotide counts. Genome sequence is supplied
by the counting and splice-site functions.

## References

The binomial probability is the upper tail from
[`stats::binom.test`](https://rdrr.io/r/stats/binom.test.html). The
Poisson probability is the upper tail from
[`stats::poisson.test`](https://rdrr.io/r/stats/poisson.test.html).

Fisher, R. A. (1922). On the interpretation of chi-square from
contingency tables, and the calculation of P. Journal of the Royal
Statistical Society 85, 87-94.

Yatskou M. M., Smolyakova E. V., Skakun V. V., Grinev V. V. (2023).
Detection of single nucleotide genetic polymorphism sites based on
entropy. In: Applied Problems of Optics, Informatics, Radiophysics and
Condensed Matter Physics: Proceedings of the Seventh International
Scientific and Practical Conference, Minsk, pp. 191-193.

Yatskou M. M., Smolyakova E. V., Skakun V. V., Grinev V. V. (2023).
Identification of single nucleotide genetic polymorphism sites using
machine learning methods. Advances in Transdisciplinary Engineering 42,
1031-1037.

## See also

[`pileupBaseCounts`](https://talvinstrannik.github.io/huGSVspliceR/reference/pileupBaseCounts.md),
[`makeSiteTable`](https://talvinstrannik.github.io/huGSVspliceR/reference/makeSiteTable.md),
[`loadSnvModel`](https://talvinstrannik.github.io/huGSVspliceR/reference/loadSnvModel.md),
[`exportSnvsToVcf`](https://talvinstrannik.github.io/huGSVspliceR/reference/exportSnvsToVcf.md)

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
