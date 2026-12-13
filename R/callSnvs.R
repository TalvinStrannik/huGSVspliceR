#' Call single-nucleotide variants from a site table
#'
#' Call SNVs with one statistical test or with a classifier saved by
#' SNPSimulatoR.
#'
#' @details
#' The default criterion is \code{entropy}. When the reference base is
#' not the most frequent base, half of that majority count is added to
#' the reference before the entropy is calculated. The statistic is
#' \code{2 * depth * entropy} on the natural log, and the reported value
#' is the upper tail of a chi-square distribution with 3 degrees of
#' freedom (Yatskou et al., 2023). A pure reference site stays near 1.
#' A homozygous alternate allele is rewritten as an even mixture, so it
#' receives the same value as a site split evenly between two bases.
#' The chi-square tail ranks sites. A cutoff such as 0.05 does not
#' estimate the false-positive rate of a sequencing-error model.
#'
#' \code{binomial} is the upper tail of a binomial count of non-reference
#' reads. \code{poisson} is the upper tail of a Poisson count with mean
#' \code{depth * rate}. Both use \code{rate} as the probability that one
#' read does not match the reference. The default \code{0.001} is that
#' per-read probability.
#'
#' \code{fisher} is a two-sided Fisher exact test. The sample row is
#' the alternate count and the reference count. The control row is
#' \code{0} and the depth, a second sample of the same depth with no
#' alternate read. A non-reference read is evidence against that null.
#' \code{rate} is not used. The binomial tail is the caller that places
#' a per-read error probability in the null.
#' \code{counting} stores the reference-read fraction, which is not a
#' p-value.
#'
#' \code{adjust = "BH"} adds a Benjamini-Hochberg column \code{p_adjust}
#' for \code{entropy}, \code{binomial}, \code{fisher} and \code{poisson}.
#' Counting and the classifier are left unchanged.
#'
#' \code{threads} is the worker count for the statistical callers and for
#' the features used by \code{criteria = "ml"}. The default is 1.
#'
#' \code{criteria = "ml"} scores \code{model}. The default \code{"log_reg"}
#' is the bundled chromosome 22 logistic regression. A path, an
#' \code{SNPModel}, or a one-caller \code{SNPTrainResult} from SNPSimulatoR
#' is accepted.
#' \code{probability = TRUE} stores the SNP probability in
#' \code{ML_Prediction}. Otherwise that column is the class label 0 or 1,
#' and the probability stays in \code{ML_Probability}.
#'
#' The human genome is only the default annotation of the surrounding
#' helpers. This function itself sees nucleotide counts.
#'
#' @param sites A site table from \code{pileupBaseCounts} or
#'     \code{makeSiteTable}, a count file, or a data.frame with the count
#'     columns
#' @param criteria One of \code{entropy}, \code{binomial}, \code{poisson},
#'     \code{fisher}, \code{counting} and \code{ml}. Default value is
#'     \code{entropy}
#' @param rate Per-read probability of a non-reference base, used by
#'     \code{binomial} and \code{poisson}. Default value is 0.001
#' @param adjust \code{"BH"} or \code{"none"}. Default value is \code{"BH"}
#' @param model \code{"log_reg"}, a path to an RDS file, or an \code{SNPModel}.
#'     Used when \code{criteria = "ml"}. Default value is \code{"log_reg"}
#' @param probability If \code{TRUE} and \code{criteria = "ml"},
#'     \code{ML_Prediction} is the SNP probability. Default value is
#'     \code{FALSE}
#' @param file Optional VCF path. \code{NULL}, the default, does not write
#'     a file
#' @param threads Workers for the statistical callers and for classifier
#'     features. Default value is 1
#' @return A one-sample \code{RangedSummarizedExperiment}. The score is a
#'     column of \code{rowData}
#' @examples
#' counts <- makeSiteTable(system.file(
#'     "extdata", "test_pileup.csv", package = "huGSVspliceR"
#' ))
#' callSnvs(counts, criteria = "entropy")
#' @export
callSnvs <- function(sites,
    criteria = "entropy",
    rate = DEFAULT_RATE,
    adjust = "BH",
    model = "log_reg",
    probability = FALSE,
    file = NULL,
    threads = 1L) {
    if (missing(sites)) {
        stop(
            "sites is required. ",
            "Build it with pileupBaseCounts() or makeSiteTable()"
        )
    }
    criteria <- match.arg(criteria, SUPPORTED_CALLERS)
    adjust <- match.arg(adjust, c("BH", "none"))
    .checkRate(rate)
    threads <- .checkThreads(threads)
    sites <- makeSiteTable(sites)
    if (criteria == "ml") {
        scored <- .callWithModel(sites, model, probability, threads)
        .writeScoredVcf(scored, "ML_Prediction", file)
        return(scored)
    }
    table <- .tableFromSites(sites)
    table[[criteria]] <- .runStatisticalTest(criteria, table, rate, threads)
    scored <- .asSites(table, sample = .sampleName(sites))
    scored <- .adjustCallerPValues(scored, criteria, adjust)
    .writeScoredVcf(scored, criteria, file)
    scored
}

#' Check the substitution probability
#'
#' @param rate A single probability
#' @return The numeric rate
#' @keywords internal
#' @noRd
.checkRate <- function(rate) {
    if (length(rate) != 1L || !is.numeric(rate) || !is.finite(rate) ||
        rate <= 0 || rate >= 1) {
        stop("rate must be a single number strictly between 0 and 1")
    }
    rate
}

#' Run one statistical test
#'
#' @param criteria Test name
#' @param counts Count table
#' @param rate Substitution probability
#' @param threads Worker count already checked by the caller
#' @return A numeric vector
#' @keywords internal
#' @noRd
.runStatisticalTest <- function(criteria, counts, rate, threads) {
    if (criteria == "entropy") {
        return(snp_entropy_cpp_parallel(
            counts, p_value = TRUE, threads = threads
        ))
    }
    if (criteria == "binomial") {
        return(snp_binomial_cpp_parallel(counts, rate, threads = threads))
    }
    if (criteria == "poisson") {
        return(snp_poisson_cpp_parallel(counts, rate, threads = threads))
    }
    if (criteria == "fisher") {
        return(snp_fisher_cpp_parallel(counts, threads = threads))
    }
    if (criteria == "counting") {
        return(snp_counting_cpp_parallel(counts, threads = threads))
    }
    stop("Unknown criterion: ", criteria)
}

#' Store a Benjamini-Hochberg adjustment for p-value callers
#'
#' @param sites Scored site table
#' @param criteria Criterion name
#' @param adjust \code{"BH"} or \code{"none"}
#' @return The same table, with \code{p_adjust} when the criterion is a test
#' @keywords internal
#' @noRd
.adjustCallerPValues <- function(sites, criteria, adjust) {
    if (!identical(adjust, "BH") || !criteria %in% PVALUE_CALLERS) {
        return(sites)
    }
    rowData <- SummarizedExperiment::rowData(sites)
    rowData$p_adjust <- stats::p.adjust(rowData[[criteria]], method = "BH")
    SummarizedExperiment::rowData(sites) <- rowData
    sites
}
