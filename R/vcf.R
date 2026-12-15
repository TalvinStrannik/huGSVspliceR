

#' List score columns that store a tail probability
#'
#' List the caller columns stored as tail probabilities. \code{p_adjust}
#' is the Benjamini-Hochberg column for those tests.
#'
#' @return Column names
#' @keywords internal
#' @noRd
.pvalueScoreColumns <- function() {
    c(PVALUE_CALLERS, "p_adjust")
}

#' Convert one test score to the QUAL value
#'
#' Convert p-value columns to \code{-10 * log10(p)}. A p-value of 0 is
#' written as 1000. Counting and machine-learning scores are copied after
#' rounding.
#'
#' @param scores Numeric or class-label scores
#' @param test Criterion or column name
#' @return Scores ready for the VCF QUAL field
#' @keywords internal
#' @noRd
.qualFromScores <- function(scores, test) {
    if (is.numeric(scores) && test %in% .pvalueScoreColumns()) {
        scores <- pmin(pmax(scores, 0), 1)
        scores <- -10 * log10(scores)
        scores[is.infinite(scores)] <- 1000
        return(round(scores, 4))
    }
    if (is.numeric(scores)) {
        return(round(scores, 4))
    }
    scores
}

#' Write a VCF for a scored site table
#'
#' @param sites Scored site table
#' @param score Score column name
#' @return Invisible NULL
#' @keywords internal
#' @noRd
.writeScoredVcf <- function(sites, score, file) {
    if (is.null(file)) {
        return(invisible(NULL))
    }
    if (!is.character(file) || length(file) != 1L || !nzchar(file)) {
        stop("file must be a path or NULL")
    }
    table <- .tableFromSites(sites)
    if (!score %in% colnames(table)) {
        stop("Call table must contain a score column named ", score)
    }
    exportSnvsToVcf(
        sites,
        file = file,
        score = score,
        phred = FALSE
    )
    invisible(NULL)
}

#' Rank chromosomes for VCF coordinate order
#'
#' Rank 1-22, X, Y and M ahead of other names, with or without a chr prefix.
#'
#' @param chrom Character vector of chromosome names
#' @return Integer vector of sort keys
#' @keywords internal
#' @noRd
.vcfChromRank <- function(chrom) {
    bare <- sub("^chr", "", as.character(chrom))
    rank <- rep(NA_integer_, length(bare))
    numeric <- grepl("^[0-9]+$", bare)
    rank[numeric] <- as.integer(bare[numeric])
    rank[bare == "X"] <- 23L
    rank[bare == "Y"] <- 24L
    rank[bare %in% c("M", "MT")] <- 25L
    unknown <- is.na(rank)
    if (any(unknown)) {
        extra <- bare[unknown]
        rank[unknown] <- 100L + as.integer(
            factor(extra, levels = unique(extra))
        )
    }
    rank
}

#' List caller columns that can be written into QUAL
#'
#' List the caller columns eligible for QUAL. \code{p_adjust} and
#' \code{ML_Probability} are omitted from that list.
#'
#' @return Column names
#' @keywords internal
#' @noRd
.callerScoreColumns <- function() {
    c(PVALUE_CALLERS, "counting", "ML_Prediction")
}

#' List column names visible on a site table
#'
#' @param calls A site table or another object
#' @return A character vector, or NULL when the object has no columns
#' @keywords internal
#' @noRd
.columnNames <- function(calls) {
    if (inherits(calls, "SummarizedExperiment")) {
        return(colnames(SummarizedExperiment::rowData(calls)))
    }
    if (is.data.frame(calls)) {
        return(colnames(calls))
    }
    NULL
}

#' Infer the score column written by one call to callSnvs
#'
#' Infer the single caller column on the table. Several caller columns
#' need \code{score}.
#'
#' @param calls A site table
#' @return Column name
#' @keywords internal
#' @noRd
.inferScoreColumn <- function(calls) {
    names <- .columnNames(calls)
    if (is.null(names)) {
        stop(
            "Pass a site table from makeSiteTable, pileupBaseCounts ",
            "or callSnvs, or set score"
        )
    }
    hit <- intersect(.callerScoreColumns(), names)
    if (length(hit) == 1L) {
        return(hit)
    }
    if (length(hit) == 0L) {
        stop(
            "Call table must contain a score column. ",
            "Set score to one of ",
            paste(.callerScoreColumns(), collapse = ", ")
        )
    }
    stop(
        "Call table has several score columns. Set score to one of ",
        paste(hit, collapse = ", ")
    )
}

#' Select the column converted to QUAL
#'
#' Select the column written into QUAL. A class label in
#' \code{ML_Prediction} is a label. When both columns are present, Phred
#' conversion reads \code{ML_Probability}.
#'
#' @param calls A site table
#' @param score Requested score column
#' @param phred Whether QUAL is a Phred quality
#' @return Column name
#' @keywords internal
#' @noRd
.phredScoreColumn <- function(calls, score, phred) {
    if (!isTRUE(phred) || !identical(score, "ML_Prediction")) {
        return(score)
    }
    names <- if (inherits(calls, "SummarizedExperiment")) {
        colnames(SummarizedExperiment::rowData(calls))
    } else {
        colnames(calls)
    }
    if ("ML_Probability" %in% names) "ML_Probability" else score
}

#' Coerce a scored call table to a validated data.frame
#'
#' Coerce the site table to a data.frame and check that the requested
#' score column is present.
#'
#' @param calls A site table
#' @param score Name of the score column
#' @return A validated data.frame
#' @keywords internal
#' @noRd
.asCallTable <- function(calls, score) {
    calls <- .readPileup(calls)
    if (length(score) != 1L || !score %in% colnames(calls)) {
        stop("Call table must contain a score column named ", score)
    }
    calls
}

#' Build an empty VCF body
#'
#' @return A zero-row data.frame with the VCF columns
#' @keywords internal
#' @noRd
.emptyVcf <- function() {
    data.frame(
        CHROM = character(),
        POS = integer(),
        ID = character(),
        REF = character(),
        ALT = character(),
        QUAL = numeric(),
        FILTER = character(),
        INFO = character(),
        stringsAsFactors = FALSE
    )
}

#' Collapse allele rows into one VCF record per site
#'
#' Collapse counts so that each non-reference base that was seen becomes
#' one VCF row.
#'
#' @param calls A frequency table with a score column and \code{DP}
#' @param score Score column name
#' @return A data.table collapsed by position, or NULL
#' @keywords internal
#' @noRd
.collapseAltRows <- function(calls, score) {
    pieces <- lapply(BASES, function(base) {
        keep <- calls[[base]] > 0L & calls$reference != base
        if (!any(keep)) {
            return(NULL)
        }
        data.frame(
            position = calls$position[keep],
            reference = calls$reference[keep],
            DP = calls$DP[keep],
            score = calls[[score]][keep],
            ALT = base,
            MM = calls[[base]][keep],
            stringsAsFactors = FALSE
        )
    })
    long <- do.call(rbind, pieces)
    if (is.null(long) || nrow(long) == 0L) {
        return(NULL)
    }
    dt <- data.table::as.data.table(long)
    dt[, .(
        reference = reference[1L],
        DP = DP[1L],
        score = score[1L],
        ALT = paste(ALT, collapse = ","),
        MMsum = sum(MM),
        MM = paste(format(MM, scientific = FALSE, trim = TRUE), collapse = ",")
    ), by = position]
}

#' Finish the QUAL, FILTER and INFO columns of a VCF table
#'
#' @param collapsed Collapsed alternate-allele rows
#' @param phred If TRUE, convert the score to a Phred quality
#' @return A data.frame with the eight VCF columns
#' @keywords internal
#' @noRd
.finishVcf <- function(collapsed, phred, score) {
    collapsed$CHROM <- sub(":.*$", "", collapsed$position)
    collapsed$POS <- as.integer(sub("^.*:", "", collapsed$position))
    if (anyNA(collapsed$POS)) {
        stop("position must look like chrZ:coordinate")
    }
    collapsed$ID <- paste(
        paste(collapsed$position, collapsed$reference, sep = "_"),
        collapsed$ALT,
        sep = "/"
    )
    qual <- collapsed$score
    if (score %in% .pvalueScoreColumns()) {
        qual <- .qualFromScores(qual, score)
    } else if (isTRUE(phred) && !identical(score, "counting")) {
        # -10 log10 of one minus the score, the Phred quality of the call
        # A complement below 1e-10, including a score of 1, is written as 100
        # counting is the reference-read fraction and stays that fraction
        if (!is.numeric(qual) || anyNA(qual) || any(qual < 0 | qual > 1)) {
            stop("phred = TRUE needs scores between 0 and 1")
        }
        qual <- -10 * log10(pmax(1 - qual, 1e-10))
    }
    collapsed$QUAL <- if (is.numeric(qual)) {
        round(qual, 4)
    } else {
        as.character(qual)
    }
    collapsed$FILTER <- "."
    collapsed$INFO <- paste(
        paste0("DP=", as.integer(round(collapsed$DP))),
        paste0("MMsum=", as.integer(round(collapsed$MMsum))),
        paste0("MM=", collapsed$MM),
        sep = ";"
    )
    collapsed$REF <- collapsed$reference
    ord <- order(.vcfChromRank(collapsed$CHROM), collapsed$POS)
    out <- as.data.frame(collapsed)
    out <- out[ord, c(
        "CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"
    )]
    rownames(out) <- NULL
    out
}

#' Prepare the eight VCF columns from a scored frequency table
#'
#' @param calls A frequency table
#' @param score Score column name
#' @param phred If TRUE, convert the score to a Phred quality
#' @return A data.frame with the eight VCF columns
#' @keywords internal
#' @noRd
.prepareVcfTable <- function(calls, score, phred = TRUE) {
    calls$DP <- rowSums(calls[, BASES])
    collapsed <- .collapseAltRows(calls, score)
    if (is.null(collapsed)) {
        return(.emptyVcf())
    }
    .finishVcf(collapsed, phred, score)
}

#' Resolve an optional VCF path
#'
#' @param file File name, absolute path, or NULL
#' @return A path, or NULL when nothing should be written
#' @keywords internal
#' @noRd
.resolveVcfPath <- function(file) {
    if (is.null(file)) {
        return(NULL)
    }
    if (!grepl("\\.vcf$", file, ignore.case = TRUE)) {
        file <- paste0(file, ".vcf")
    }
    file
}

#' Build the header for the depth and allele-support fields
#'
#' @return A VCFHeader
#' @keywords internal
#' @noRd
.siteVcfHeader <- function() {
    info <- S4Vectors::DataFrame(
        Number = c("1", "1", "A"),
        Type = c("Integer", "Integer", "Integer"),
        Description = c(
            "Read depth",
            "Number of supporting reads for alternative alleles",
            "Number of supporting reads for each alternative allele"
        ),
        row.names = c("DP", "MMsum", "MM")
    )
    header <- VariantAnnotation::VCFHeader()
    hdr <- VariantAnnotation::meta(header)
    hdr[["fileformat"]] <- S4Vectors::DataFrame(
        Value = "VCFv4.2",
        row.names = "fileformat"
    )
    VariantAnnotation::meta(header) <- hdr
    VariantAnnotation::info(header) <- info
    header
}

#' Coerce the eight text columns into a CollapsedVCF
#'
#' @param table Data.frame from \code{.prepareVcfTable}
#' @return A CollapsedVCF
#' @keywords internal
#' @noRd
.asVcf <- function(table) {
    header <- .siteVcfHeader()
    if (nrow(table) == 0L) {
        vcf <- VariantAnnotation::VCF(exptData = list(header = header))
        VariantAnnotation::header(vcf) <- header
        return(vcf)
    }
    alt <- strsplit(table$ALT, ",", fixed = TRUE)
    mm_text <- sub(".*MM=([0-9,]+)$", "\\1", table$INFO)
    mm <- lapply(strsplit(mm_text, ",", fixed = TRUE), as.integer)
    depth <- as.integer(sub("^DP=([0-9]+);.*", "\\1", table$INFO))
    mmsum <- as.integer(sub(".*MMsum=([0-9]+);.*", "\\1", table$INFO))
    ranges <- GenomicRanges::GRanges(
        seqnames = table$CHROM,
        ranges = IRanges::IRanges(
            start = table$POS,
            width = nchar(table$REF)
        )
    )
    names(ranges) <- table$ID
    vcf <- VariantAnnotation::VCF(rowRanges = ranges)
    VariantAnnotation::header(vcf) <- header
    VariantAnnotation::ref(vcf) <- Biostrings::DNAStringSet(table$REF)
    VariantAnnotation::alt(vcf) <- Biostrings::DNAStringSetList(alt)
    VariantAnnotation::qual(vcf) <- as.numeric(table$QUAL)
    VariantAnnotation::filt(vcf) <- table$FILTER
    VariantAnnotation::info(vcf) <- S4Vectors::DataFrame(
        DP = depth,
        MMsum = mmsum,
        MM = IRanges::IntegerList(mm)
    )
    vcf
}

#' Export scored sites to a VCF object
#'
#' Export sites that carry an alternative allele to a \code{CollapsedVCF}
#' object.
#'
#' @details
#' Each site with at least one non-reference read becomes one record.
#' A p-value column, one of \code{binomial}, \code{poisson}, \code{fisher},
#' \code{entropy} and \code{p_adjust}, is written as
#' \eqn{-10 \log_{10}(p)}. A p-value of 0 is written as 1000.
#' \code{\link{callSnvs}} uses that same encoding when \code{file} is set.
#' \code{phred = TRUE} is for a probability from 0 to 1, such as
#' \code{ML_Probability}. It writes \eqn{-10 \log_{10}(1 - p)}. A score of
#' 1, and any score whose complement is below \code{1e-10}, is written as
#' 100. \code{counting} is the reference-read fraction. It is copied into
#' \code{QUAL} and is not treated as a probability.
#' \code{phred = FALSE} copies a probability or a class label and
#' rounds a numeric value to four digits.
#' \code{INFO} carries \code{DP}, \code{MMsum} and \code{MM}. Sites with no
#' alternative reads are omitted, because a VCF record needs an ALT allele.
#' A path is used as given, and \code{.vcf} is added when it is missing.
#' When \code{phred} is \code{TRUE} and \code{score} is \code{ML_Prediction},
#' an \code{ML_Probability} column is the value converted to \code{QUAL}.
#' A table that only has \code{ML_Prediction} is exported from that column.
#'
#' @param calls object of class \code{RangedSummarizedExperiment} from
#'     \code{\link{callSnvs}} or \code{\link{makeSiteTable}}. The score is
#'     a column of the row data.
#' @param file character string giving the path to a VCF file to write.
#'     Default value is \code{NULL}, which returns the object and skips
#'     the file.
#' @param score character string giving the name of the column copied into
#'     \code{QUAL}. Default value is \code{NULL}, which uses the one caller
#'     column on the table: \code{binomial}, \code{poisson}, \code{fisher},
#'     \code{entropy}, \code{counting} or \code{ML_Prediction}. With
#'     \code{phred = TRUE} and \code{score = "ML_Prediction"},
#'     \code{ML_Probability} is used when that column is present.
#' @param phred a logical value, \code{TRUE} or \code{FALSE}.
#'     If \code{TRUE}, convert \code{ML_Probability} to a Phred quality
#'     \eqn{-10 \log_{10}(1 - p)}. P-value columns are always written as
#'     \eqn{-10 \log_{10}(p)}. \code{counting} is copied as the fraction.
#'     If \code{FALSE}, copy a probability or a class label as it is.
#'     Default value is \code{TRUE}.
#' @return object of class \code{CollapsedVCF}. Fixed fields are
#'     \code{REF}, \code{ALT}, \code{QUAL} and \code{FILTER}. INFO fields:
#' \describe{
#'     \item{DP}{total depth, the sum of A, C, G and T.}
#'     \item{MMsum}{sum of non-reference base counts.}
#'     \item{MM}{per-allele non-reference counts.}
#' }
#' @seealso
#' \code{\link{callSnvs}}, \code{\link{filterVariants}},
#' \code{\link{benchmarkVariants}}
#' @examples
#' calls <- data.frame(
#'     position = c("chr1:100", "chr1:200"),
#'     reference = c("A", "C"),
#'     A = c(10L, 1L),
#'     C = c(0L, 12L),
#'     G = c(6L, 0L),
#'     T = c(0L, 0L),
#'     ML_Prediction = c(0.9, 0.2),
#'     stringsAsFactors = FALSE
#' )
#' exportSnvsToVcf(
#'     makeSiteTable(calls),
#'     file = file.path(tempdir(), "example.vcf")
#' )
#' @export
exportSnvsToVcf <- function(calls, file = NULL,
    score = NULL, phred = TRUE) {
    if (!is.null(file) && (!is.character(file) || length(file) != 1L ||
        !nzchar(file))) {
        stop("file must be a file name or NULL")
    }
    if (!is.logical(phred) || length(phred) != 1L || is.na(phred)) {
        stop("phred must be TRUE or FALSE")
    }
    if (is.null(score)) {
        score <- .inferScoreColumn(calls)
    }
    if (!is.character(score) || length(score) != 1L || is.na(score) ||
        !nzchar(score)) {
        stop("score must be one column name")
    }
    score <- .phredScoreColumn(calls, score, phred)
    calls <- .asCallTable(calls, score)
    vcf <- .asVcf(.prepareVcfTable(calls, score, phred))
    path <- .resolveVcfPath(file)
    if (!is.null(path)) {
        dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
        VariantAnnotation::writeVcf(vcf, path)
    }
    vcf
}
