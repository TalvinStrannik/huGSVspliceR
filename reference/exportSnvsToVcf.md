# Export scored sites to a VCF object

Export sites that carry an alternative allele to a `CollapsedVCF`
object.

## Usage

``` r
exportSnvsToVcf(calls, file = NULL, score = NULL, phred = TRUE)
```

## Arguments

- calls:

  object of class `RangedSummarizedExperiment` from
  [`callSnvs`](https://talvinstrannik.github.io/huGSVspliceR/reference/callSnvs.md)
  or
  [`makeSiteTable`](https://talvinstrannik.github.io/huGSVspliceR/reference/makeSiteTable.md).
  The score is a column of the row data.

- file:

  character string giving the path to a VCF file to write. Default value
  is `NULL`, which returns the object and skips the file.

- score:

  character string giving the name of the column copied into `QUAL`.
  Default value is `NULL`, which uses the one caller column on the
  table: `binomial`, `poisson`, `fisher`, `entropy`, `counting` or
  `ML_Prediction`. With `phred = TRUE` and `score = "ML_Prediction"`,
  `ML_Probability` is used when that column is present.

- phred:

  a logical value, `TRUE` or `FALSE`. If `TRUE`, convert
  `ML_Probability` to a Phred quality \\-10 \log\_{10}(1 - p)\\. P-value
  columns are always written as \\-10 \log\_{10}(p)\\. `counting` is
  copied as the fraction. If `FALSE`, copy a probability or a class
  label as it is. Default value is `TRUE`.

## Value

object of class `CollapsedVCF`. Fixed fields are `REF`, `ALT`, `QUAL`
and `FILTER`. INFO fields:

- DP:

  total depth, the sum of A, C, G and T.

- MMsum:

  sum of non-reference base counts.

- MM:

  per-allele non-reference counts.

## Details

Each site with at least one non-reference read becomes one record. A
p-value column, one of `binomial`, `poisson`, `fisher`, `entropy` and
`p_adjust`, is written as \\-10 \log\_{10}(p)\\. A p-value of 0 is
written as 1000.
[`callSnvs`](https://talvinstrannik.github.io/huGSVspliceR/reference/callSnvs.md)
uses that same encoding when `file` is set. `phred = TRUE` is for a
probability from 0 to 1, such as `ML_Probability`. It writes \\-10
\log\_{10}(1 - p)\\. A score of 1, and any score whose complement is
below `1e-10`, is written as 100. `counting` is the reference-read
fraction. It is copied into `QUAL` and is not treated as a probability.
`phred = FALSE` copies a probability or a class label and rounds a
numeric value to four digits. `INFO` carries `DP`, `MMsum` and `MM`.
Sites with no alternative reads are omitted, because a VCF record needs
an ALT allele. A path is used as given, and `.vcf` is added when it is
missing. When `phred` is `TRUE` and `score` is `ML_Prediction`, an
`ML_Probability` column is the value converted to `QUAL`. A table that
only has `ML_Prediction` is exported from that column.

## See also

[`callSnvs`](https://talvinstrannik.github.io/huGSVspliceR/reference/callSnvs.md),
[`filterVariants`](https://talvinstrannik.github.io/huGSVspliceR/reference/filterVariants.md),
[`benchmarkVariants`](https://talvinstrannik.github.io/huGSVspliceR/reference/benchmarkVariants.md)

## Examples

``` r
calls <- data.frame(
    position = c("chr1:100", "chr1:200"),
    reference = c("A", "C"),
    A = c(10L, 1L),
    C = c(0L, 12L),
    G = c(6L, 0L),
    T = c(0L, 0L),
    ML_Prediction = c(0.9, 0.2),
    stringsAsFactors = FALSE
)
exportSnvsToVcf(
    makeSiteTable(calls),
    file = file.path(tempdir(), "example.vcf")
)
#> class: CollapsedVCF 
#> dim: 2 0 
#> rowRanges(vcf):
#>   GRanges with 4 metadata columns: REF, ALT, QUAL, FILTER
#> info(vcf):
#>   DataFrame with 3 columns: DP, MMsum, MM
#> info(header(vcf)):
#>          Number Type    Description                                           
#>    DP    1      Integer Read depth                                            
#>    MMsum 1      Integer Number of supporting reads for alternative alleles    
#>    MM    A      Integer Number of supporting reads for each alternative allele
#> geno(vcf):
#>   List of length 0: 
```
