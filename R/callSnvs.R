#' Call single-nucleotide variants from a site table
#'
#' Call SNVs with one statistical test or with a classifier saved by
#' SNPSimulatoR.
#'
#' @details
#' The default criterion is \code{entropy}. The entropy is the Shannon
#' entropy of the A, C, G and T fractions, on the natural log. The
#' statistic is \code{2 * depth * entropy}, and the reported value is
#' the upper tail of a chi-square distribution with 4 degrees of
#' freedom, one per base (Yatskou et al., 2023). The reference distribution is a
#' single base. A homozygous reference site and a homozygous alternate
#' site both have entropy 0 and a value of 1. A site split across bases
#' has a larger statistic and a smaller value. The chi-square tail ranks
#' that mixture. A cutoff such as 0.05 does not estimate the
#' false-positive rate of a sequencing-error model.
#'
#' \code{binomial} is the exact binomial test of the non-reference count.
#' The null is \code{Binomial(depth, rate)} and the reported value is the
#' upper tail, the same probability as \code{binom.test} with
#' \code{alternative = "greater"}.
#'
#' \code{poisson} is the exact Poisson test of that count. The null mean
#' is \code{depth * rate}. The reported value is the upper tail, the same
#' probability as \code{poisson.test} with \code{alternative = "greater"}.
#'
#' \code{fisher} is a one-sided Fisher exact test of the same count
#' against \code{rate}. The sample row is the alternate count and the
#' reference count. The control row is an integer error sample whose
#' alternate fraction is \code{rate}. Its depth is the smallest multiple
#' of the nearest integer to \code{1/rate} that is at least the site
#' depth, and its alternate count is the nearest integer to
#' \code{control depth * rate}. For the default rate \code{0.001} that
#' multiple is 1000, so a site of depth 100 is compared with 1 alternate
#' read and 999 reference reads. The reported value is the upper tail,
#' the same probability as \code{fisher.test} with
#' \code{alternative = "greater"}. A site with no alternate read returns 1.
#'
#' All three use \code{rate} as the probability that one read does not
#' match the reference. The default \code{0.001} is that per-read
#' probability.
#'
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
#'     \code{binomial}, \code{poisson} and \code{fisher}. Default value
#'     is 0.001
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
        return(snp_fisher_cpp_parallel(counts, rate, threads = threads))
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
