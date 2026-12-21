#' Call single-nucleotide variants from a site table
#'
#' Call single-nucleotide variants with a statistical test or with a
#' classifier saved by the package SNPSimulatoR.
#'
#' @details
#' Calling supports one sample at a time: the A, C, G and T assays of a
#' \code{RangedSummarizedExperiment} must each have exactly one column.
#' For multi-sample input, subset to one column and call each sample separately.
#'
#' The default criterion is \code{binomial}, the exact test of the binomial
#' distribution for the non-reference count. The null is
#' \code{Binomial(depth, rate)} and the reported value is the upper tail,
#' the same probability as \code{binom.test} with
#' \code{alternative = "greater"}.
#'
#' \code{poisson} is the exact Poisson test of that count. The null mean
#' is \code{depth * rate}. The reported value is the upper tail, the same
#' probability as \code{poisson.test} with \code{alternative = "greater"}.
#'
#' \code{fisher} is Fisher's exact test of the same count against
#' \code{rate}. The 2x2 table is built in this function. The sample row is the
#' alternate count and the reference count. The control row is an integer
#' error sample whose alternate fraction is \code{rate}. Its depth is the
#' smallest multiple of the nearest integer to \code{1/rate} that is at least
#' the site depth, and its alternate count is the nearest integer to
#' \code{control depth * rate}. For the default rate \code{0.001} that
#' multiple is 1000, so a site of depth 100 is compared with 1 alternate
#' read and 999 reference reads. The reported value is the upper tail,
#' the same probability as \code{fisher.test} with
#' \code{alternative = "greater"}. A site with no alternate read returns 1.
#'
#' \code{binomial}, \code{poisson} and \code{fisher} use \code{rate} as
#' the probability that one read does not match the reference. The default
#' \code{0.001} is that per-read probability.
#'
#' \code{entropy} is the Shannon entropy of the A, C, G and T fractions,
#' on the natural log. The statistic is \code{2 * depth * entropy}, and
#' the reported value is the upper tail of a chi-square distribution
#' with 4 degrees of freedom, one per base (Yatskou et al., 2023). The
#' reference distribution is a single base. A homozygous reference site
#' and a homozygous alternate site both have entropy 0 and a value of 1.
#' A site split across bases has a larger statistic and a smaller value.
#' The chi-square tail ranks that mixture. A cutoff such as 0.05 does
#' not estimate the false-positive rate of a sequencing-error model.
#'
#' \code{counting} stores the fraction of reads that match the reference.
#' That fraction is not a p-value.
#'
#' \code{adjust = "BH"} adds a Benjamini-Hochberg column \code{p_adjust}
#' for \code{entropy}, \code{binomial}, \code{fisher} and \code{poisson}.
#' \code{counting} and \code{ml} are left unchanged.
#'
#' \code{criteria = "ml"} scores \code{model}. The default \code{"log_reg"}
#' is the bundled chromosome 22 logistic regression. A path, an
#' \code{SNPModel}, or a one-caller \code{SNPTrainResult} from SNPSimulatoR
#' is accepted. \code{probability = TRUE} stores the SNP probability in
#' \code{ML_Prediction}. With the default \code{FALSE}, that column is the
#' class label 0 or 1, and the probability stays in \code{ML_Probability}.
#' A site whose coverage is not finite stays in the table. Its
#' \code{ML_Probability} and \code{ML_Prediction} are \code{NA}.
#' This function reads nucleotide counts. Genome sequence is supplied by
#' the counting and splice-site functions.
#'
#' @param sites object of class \code{RangedSummarizedExperiment} from
#'     \code{\link{pileupBaseCounts}} or \code{\link{makeSiteTable}}, a
#'     character string giving the path to a count file, or a data.frame.
#'     The table should include six mandatory fields: i) \code{position} -
#'     genomic position in the form \code{chrZ:coordinate}; ii)
#'     \code{reference} - reference base; iii) \code{A} - count of A;
#'     iv) \code{C} - count of C; v) \code{G} - count of G; vi) \code{T} -
#'     count of T. \code{seqnames} and \code{start} may replace
#'     \code{position}.
#' @param criteria character string giving the calling criterion. One of
#'     \code{"binomial"}, \code{"poisson"}, \code{"fisher"},
#'     \code{"entropy"}, \code{"counting"} and \code{"ml"}.
#'     Default value is \code{"binomial"}.
#' @param rate numeric value giving the per-read probability of a
#'     non-reference base. Used by \code{"binomial"}, \code{"poisson"} and
#'     \code{"fisher"}. Default value is 0.001.
#' @param adjust character string giving the p-value adjustment.
#'     \code{"BH"} adds a Benjamini-Hochberg column \code{p_adjust}.
#'     \code{"none"} keeps the raw values. Default value is \code{"BH"}.
#' @param model character string \code{"log_reg"}, a character string
#'     giving the path to an RDS file, or an object of class
#'     \code{SNPModel}. Used when \code{criteria = "ml"}.
#'     Default value is \code{"log_reg"}.
#' @param probability a logical value, \code{TRUE} or \code{FALSE}.
#'     If \code{TRUE} and \code{criteria = "ml"}, \code{ML_Prediction}
#'     stores the SNP probability. Default value is \code{FALSE}.
#' @param file character string giving the path to a VCF file to write.
#'     Default value is \code{NULL}, which returns the site table and
#'     skips the file.
#' @param threads integer giving the number of workers for the statistical
#'     callers and for the features used by \code{criteria = "ml"}.
#'     Default value is 1.
#' @return object of class \code{RangedSummarizedExperiment}. Assays
#'     \code{A}, \code{C}, \code{G} and \code{T} hold the base counts.
#'     Columns of \code{rowData}:
#' \describe{
#'     \item{reference}{reference base.}
#'     \item{binomial}{upper-tail binomial probability. Present when
#'         \code{criteria = "binomial"}.}
#'     \item{poisson}{upper-tail Poisson probability. Present when
#'         \code{criteria = "poisson"}.}
#'     \item{fisher}{upper-tail Fisher probability. Present when
#'         \code{criteria = "fisher"}.}
#'     \item{entropy}{upper-tail chi-square probability. Present when
#'         \code{criteria = "entropy"}.}
#'     \item{counting}{fraction of reads that match the reference. Present
#'         when \code{criteria = "counting"}.}
#'     \item{p_adjust}{Benjamini-Hochberg adjustment of the selected
#'         p-value. Present when \code{adjust = "BH"} and the criterion is
#'         \code{binomial}, \code{poisson}, \code{fisher} or
#'         \code{entropy}.}
#'     \item{ML_Probability}{SNP probability of the classifier. Present
#'         when \code{criteria = "ml"}.}
#'     \item{ML_Prediction}{class label 0 or 1, or the SNP probability when
#'         \code{probability = TRUE}. Present when \code{criteria = "ml"}.}
#' }
#' @references
#' The binomial probability is the upper tail from \code{stats::binom.test}.
#' The Poisson probability is the upper tail from \code{stats::poisson.test}.
#'
#' Fisher, R. A. (1922). On the interpretation of chi-square from
#' contingency tables, and the calculation of P. Journal of the Royal
#' Statistical Society 85, 87-94.
#'
#' Yatskou M. M., Smolyakova E. V., Skakun V. V., Grinev V. V. (2023).
#' Detection of single nucleotide genetic polymorphism sites based on
#' entropy. In: Applied Problems of Optics, Informatics, Radiophysics and
#' Condensed Matter Physics: Proceedings of the Seventh International
#' Scientific and Practical Conference, Minsk, pp. 191-193.
#'
#' Yatskou M. M., Smolyakova E. V., Skakun V. V., Grinev V. V. (2023).
#' Identification of single nucleotide genetic polymorphism sites using
#' machine learning methods. Advances in Transdisciplinary Engineering
#' 42, 1031-1037.
#' @seealso
#' \code{\link{pileupBaseCounts}}, \code{\link{makeSiteTable}},
#' \code{\link{loadSnvModel}}, \code{\link{exportSnvsToVcf}}
#' @examples
#' counts <- makeSiteTable(system.file(
#'     "extdata", "test_pileup.csv", package = "huGSVspliceR"
#' ))
#' callSnvs(counts)
#' @export
callSnvs <- function(sites,
    criteria = "binomial",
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
    input <- sites
    sites <- makeSiteTable(sites)
    if (criteria == "ml") {
        scored <- .callWithModel(sites, model, probability, threads)
        scored <- .returnCalledSites(input, scored)
        .writeScoredVcf(scored, "ML_Prediction", file)
        return(scored)
    }
    table <- .tableFromSites(sites)
    table[[criteria]] <- .runStatisticalTest(criteria, table, rate, threads)
    scored <- .asSites(table, sample = .sampleName(sites))
    scored <- .adjustCallerPValues(scored, criteria, adjust)
    scored <- .returnCalledSites(input, scored)
    .writeScoredVcf(scored, criteria, file)
    scored
}

#' Return the scored object, keeping an input SummarizedExperiment
#'
#' When the caller passed a SummarizedExperiment, copy the score columns
#' onto that object so colData, metadata and seqinfo stay in place
#'
#' @param input Object passed to \code{callSnvs}
#' @param scored Site table rebuilt during calling
#' @return The scored SummarizedExperiment
#' @keywords internal
#' @noRd
.returnCalledSites <- function(input, scored) {
    if (!inherits(input, "SummarizedExperiment")) {
        return(scored)
    }
    .copyCallerScores(input, scored)
}

#' Copy caller score columns onto the input site table
#'
#' @param original Input SummarizedExperiment
#' @param scored Scored site table with the same rows
#' @return \code{original} with the score columns added to rowData
#' @keywords internal
#' @noRd
.copyCallerScores <- function(original, scored) {
    if (nrow(original) != nrow(scored)) {
        stop("Scored site table has a different number of rows")
    }
    src <- SummarizedExperiment::rowData(scored)
    dst <- SummarizedExperiment::rowData(original)
    scoreCols <- c(
        "binomial", "poisson", "fisher", "entropy", "counting",
        "p_adjust", "ML_Probability", "ML_Prediction"
    )
    keep <- intersect(scoreCols, colnames(src))
    for (col in keep) {
        dst[[col]] <- src[[col]]
    }
    SummarizedExperiment::rowData(original) <- dst
    original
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

#' Adjust p-values of the statistical callers with Benjamini-Hochberg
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
