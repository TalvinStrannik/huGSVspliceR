#' Copy the chromosome 22 logistic caller from SNPSimulatoR
#'
#' Run from the package root after SNPSimulatoR is installed:
#'   Rscript inst/scripts/copy-log-reg.R
#'
#' The caller is chr22Callers$log_reg. SNPSimulatoR rebuilds that object
#' with inst/scripts/make-chr22-example.R from the public NA12878 BAM and
#' the HG001 GRCh37 v4.2.1 benchmark

if (!requireNamespace("SNPSimulatoR", quietly = TRUE)) {
    stop("Install SNPSimulatoR before copying log_reg.rds")
}

holders <- new.env(parent = emptyenv())
utils::data("chr22Callers", package = "SNPSimulatoR", envir = holders)
callers <- get("chr22Callers", envir = holders, inherits = FALSE)
model <- callers[["log_reg"]]
if (is.null(model) || !inherits(model, "SNPModel") ||
    !identical(model$model, "log_reg")) {
    stop("SNPSimulatoR did not provide a log_reg SNPModel")
}

dir.create("inst/extdata", showWarnings = FALSE)
out <- "inst/extdata/log_reg.rds"
saveRDS(model, out)
message("Wrote ", out)
