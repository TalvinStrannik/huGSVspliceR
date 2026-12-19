# Load a caller saved by SNPSimulatoR

Load a `SNPModel` or a one-caller `SNPTrainResult` written by
`SNPSimulatoR::saveModel` or `SNPSimulatoR::exportModels`.

## Usage

``` r
loadSnvModel(file)
```

## Arguments

- file:

  character string giving the path to an RDS file, or an object of class
  `SNPModel` or `SNPTrainResult`. A `SNPModel` is returned unchanged. A
  `SNPTrainResult` must contain one caller.

## Value

object of class `SNPModel`.

## Details

The bundled caller is the chromosome 22 logistic regression from the
package SNPSimulatoR, fitted on NA12878 pileups.
`inst/scripts/README.md` records the training data and the script that
produced it.
[`callSnvs`](https://talvinstrannik.github.io/huGSVspliceR/reference/callSnvs.md)
loads it when `criteria = "ml"` and `model = "log_reg"`. The same file
is `system.file("extdata", "log_reg.rds", package = "huGSVspliceR")`.
Supply any other saved caller to this function and then to
`callSnvs(criteria = "ml", model = ...)`. rpart, SVM, random forest,
xgboost and nnet callers need the matching package at prediction time.
Those packages are listed in Suggests.

## See also

[`callSnvs`](https://talvinstrannik.github.io/huGSVspliceR/reference/callSnvs.md)

## Examples

``` r
model <- loadSnvModel(system.file(
    "extdata", "log_reg.rds", package = "huGSVspliceR"
))
model
#> $model
#> [1] "log_reg"
#> 
#> $features
#> [1] "x_sum_norm" "total"     
#> 
#> $threshold
#> [1] 0.5
#> 
#> $fit
#> 
#> Call:  stats::glm(formula = y ~ ., family = stats::binomial(), data = frame)
#> 
#> Coefficients:
#> (Intercept)   x_sum_norm        total  
#>    -6.27029     74.49272     -0.02161  
#> 
#> Degrees of Freedom: 5587 Total (i.e. Null);  5585 Residual
#> Null Deviance:       7747 
#> Residual Deviance: 96.83     AIC: 102.8
#> 
#> $parameters
#> named list()
#> 
#> attr(,"class")
#> [1] "SNPModel"
```
