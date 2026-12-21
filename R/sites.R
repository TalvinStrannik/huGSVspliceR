# Symbols used by data.table non-standard evaluation
utils::globalVariables(c(
    ".", ":=",
    "reference", "DP", "score", "ALT", "MM", "position",
    "seqnames", "pos", "nucleotide", "nforms", ".SD",
    "key", "CHROM", "POS", "REF", "type", "tag",
    "CHROM.truth", "CHROM.test"
))

#' Return the sample name stored on a one-column site table
#'
#' @param data Object passed by the user
#' @return A length-one character name
#' @keywords internal
#' @noRd
.sampleName <- function(data) {
    if (inherits(data, "SummarizedExperiment") && ncol(data) == 1L) {
        name <- colnames(data)
        if (length(name) == 1L && nzchar(name)) {
            return(name)
        }
    }
    "sample"
}

#' Build a position key from genomic coordinates
#'
#' Build labels of the form \code{chrZ:coordinate}.
#'
#' @param seqnames Chromosome names
#' @param pos Positions
#' @return Character vector \code{seqname:pos}
#' @keywords internal
#' @noRd
.positionKey <- function(seqnames, pos) {
    paste(as.character(seqnames), as.integer(pos), sep = ":")
}

#' Add a position column when the table already has coordinates
#'
#' Add \code{position} from \code{seqnames} and \code{start} when that
#' column is missing.
#'
#' @param data A data.frame
#' @return The same table, with \code{position} when it can be derived
#' @keywords internal
#' @noRd
.withPosition <- function(data) {
    if (!"position" %in% colnames(data) &&
        all(c("seqnames", "start") %in% colnames(data))) {
        data$position <- .positionKey(data$seqnames, data$start)
    }
    data
}

#' Return one base assay from a site table
#'
#' Return one of the assays named A, C, G and T. A single
#' \code{counts} assay with those column names is accepted as well
#'
#' @param sites A SummarizedExperiment
#' @param base One of A, C, G, T
#' @return An integer vector
#' @keywords internal
#' @noRd
.assayBase <- function(sites, base) {
    names <- SummarizedExperiment::assayNames(sites)
    if (base %in% names) {
        column <- SummarizedExperiment::assay(sites, base)
        if (ncol(column) != 1L) {
            stop("Each base assay must have one sample column")
        }
        return(as.integer(column[, 1L]))
    }
    if ("counts" %in% names) {
        column <- SummarizedExperiment::assay(sites, "counts")
        if (base %in% colnames(column)) {
            return(as.integer(column[, base]))
        }
    }
    stop(
        "Site table needs assays A, C, G and T, ",
        "or a counts assay with those columns"
    )
}

#' Return a frequency table from a RangedSummarizedExperiment
#'
#' @param sites Site table
#' @return A data.frame with \code{position} and the base counts
#' @keywords internal
#' @noRd
.tableFromSites <- function(sites) {
    if (ncol(sites) != 1L) {
        stop("Site table must contain one sample")
    }
    ranges <- SummarizedExperiment::rowRanges(sites)
    reference <- SummarizedExperiment::rowData(sites)$reference
    if (is.null(reference)) {
        stop("Site table rowData needs a reference column")
    }
    extra <- as.data.frame(
        SummarizedExperiment::rowData(sites),
        stringsAsFactors = FALSE
    )
    extra$reference <- NULL
    data <- data.frame(
        position = .positionKey(
            GenomicRanges::seqnames(ranges),
            GenomicRanges::start(ranges)
        ),
        reference = as.character(reference),
        stringsAsFactors = FALSE
    )
    for (base in BASES) {
        data[[base]] <- .assayBase(sites, base)
    }
    if (ncol(extra) > 0L) {
        data <- cbind(data, extra, stringsAsFactors = FALSE)
    }
    rownames(data) <- NULL
    data
}

#' Read a site table
#'
#' Read a data.frame or a count file. This helper is used by
#' \code{makeSiteTable}.
#'
#' @param data A \code{RangedSummarizedExperiment} site table
#' @return A data.frame with the pileup columns coerced to the expected types
#' @keywords internal
#' @noRd
.readPileup <- function(data) {
    if (inherits(data, "BamFile") ||
        (is.character(data) && length(data) == 1L &&
            grepl("\\.bam$", data, ignore.case = TRUE))) {
        stop(
            "A BAM file is not a site table. ",
            "Build one with pileupBaseCounts"
        )
    }
    if (inherits(data, "VCF")) {
        stop("A VCF is not a site count table")
    }
    if (!inherits(data, "SummarizedExperiment")) {
        stop(
            "Pass a site table from makeSiteTable, pileupBaseCounts ",
            "or callSnvs. ",
            "A data.frame or a file goes through makeSiteTable"
        )
    }
    .validatePileup(.tableFromSites(data))
}

#' Validate pileup columns and count values
#'
#' @param data A frequency table
#' @return The same table with reference and counts coerced
#' @keywords internal
#' @noRd
.validatePileup <- function(data) {
    if (!is.data.frame(data)) {
        stop("The frequency table must be a data.frame or a file path")
    }
    data <- as.data.frame(data, stringsAsFactors = FALSE)
    missing <- setdiff(PILEUP_COLUMNS, colnames(data))
    if (length(missing) > 0L) {
        stop(
            "Frequency table must contain columns: ",
            paste(PILEUP_COLUMNS, collapse = ", ")
        )
    }
    data$position <- as.character(data$position)
    if (anyNA(data$position) || any(!nzchar(data$position))) {
        stop("position must be a non-empty string such as chr22:100")
    }
    data$reference <- toupper(as.character(data$reference))
    if (anyNA(data$reference) || any(!data$reference %in% BASES)) {
        stop("reference must be one of A, C, G, T")
    }
    for (col in BASES) {
        raw <- data[[col]]
        if (is.factor(raw)) {
            raw <- as.character(raw)
        }
        if (is.character(raw)) {
            if (anyNA(raw) || any(!grepl("^[0-9]+$", raw))) {
                stop(col, " must contain non-negative integer counts")
            }
            values <- as.numeric(raw)
        } else {
            values <- as.numeric(raw)
        }
        if (anyNA(values) || any(values < 0) || any(values != floor(values))) {
            stop(col, " must contain non-negative integer counts")
        }
        if (any(values > .Machine$integer.max)) {
            stop(col, " counts do not fit into an R integer")
        }
        data[[col]] <- as.integer(values)
    }
    rownames(data) <- NULL
    data
}

#' Split chr:coordinate labels
#'
#' Split each label into a chromosome name and an integer coordinate.
#'
#' @param position Character vector of genomic positions
#' @return A list with chromosome names and integer coordinates
#' @keywords internal
#' @noRd
.splitPosition <- function(position) {
    parts <- strsplit(position, ":", fixed = TRUE)
    chrom <- vapply(parts, function(p) p[[1L]], character(1))
    coord <- vapply(parts, function(p) {
        if (length(p) < 2L) NA_character_ else p[[2L]]
    }, character(1))
    ok <- !is.na(coord) & grepl("^[0-9]+$", coord)
    pos <- rep(NA_integer_, length(coord))
    pos[ok] <- as.integer(coord[ok])
    if (anyNA(pos)) {
        stop("position must look like chrZ:coordinate")
    }
    list(chrom = chrom, pos = pos)
}

#' Make a site table from a table or a file
#'
#' Make a one-sample site table from a data.frame or a count file.
#'
#' @details
#' \code{position} has the form \code{chrZ:coordinate}. A table may use
#' \code{seqnames} and \code{start} instead of \code{position}.
#' An existing site table is returned in the same shape.
#' This constructor supports one sample at a time: the A, C, G and T assays
#' of a \code{RangedSummarizedExperiment} must each have exactly one column.
#' For multi-sample input, subset to one column and process each sample
#' separately.
#'
#' \code{\link{pileupBaseCounts}} already returns this object. Counting
#' and calling use the \code{RangedSummarizedExperiment} this constructor
#' returns.
#'
#' @param data data.frame, a character string giving the path to a
#'     delimited count file, or an object of class
#'     \code{RangedSummarizedExperiment}. The table should include six
#'     mandatory fields: i) \code{position} - genomic position in the form
#'     \code{chrZ:coordinate}; ii) \code{reference} - reference base;
#'     iii) \code{A} - count of A; iv) \code{C} - count of C;
#'     v) \code{G} - count of G; vi) \code{T} - count of T.
#' @param sample character string giving the sample name stored as the
#'     single column name. Ignored when \code{data} is already a one-sample
#'     site table. Default value is \code{"sample"}.
#' @return object of class \code{RangedSummarizedExperiment}. Assays:
#' \describe{
#'     \item{A}{count of base A.}
#'     \item{C}{count of base C.}
#'     \item{G}{count of base G.}
#'     \item{T}{count of base T.}
#' }
#' The \code{reference} column of \code{rowData} is the reference base.
#' Further columns of the input table are kept in \code{rowData}.
#' @seealso
#' \code{\link{pileupBaseCounts}}, \code{\link{callSnvs}}
#' @examples
#' sites <- data.frame(
#'     position = c("chr1:1", "chr1:2"),
#'     reference = c("A", "C"),
#'     A = c(8L, 1L),
#'     C = c(1L, 9L),
#'     G = c(0L, 0L),
#'     T = c(0L, 0L),
#'     stringsAsFactors = FALSE
#' )
#' makeSiteTable(sites)
#' @export
makeSiteTable <- function(data, sample = "sample") {
    if (inherits(data, "VCF")) {
        stop("A VCF is not a site count table")
    }
    if (inherits(data, "SummarizedExperiment")) {
        return(.asSites(.tableFromSites(data), sample = .sampleName(data)))
    }
    if (is.character(data)) {
        if (length(data) != 1L || !file.exists(data)) {
            stop("Count file not found: ", data)
        }
        if (grepl("\\.bam$", data, ignore.case = TRUE)) {
            stop(
                "A BAM file is not a count table. ",
                "Build one with pileupBaseCounts"
            )
        }
        data <- data.table::fread(data, data.table = FALSE)
    } else if (!is.data.frame(data)) {
        stop("makeSiteTable accepts a data.frame, a file path, or a site table")
    }
    .asSites(.validatePileup(.withPosition(data)), sample = sample)
}

#' Coerce a frequency table into a one-sample site table
#'
#' @param data A validated frequency table
#' @param sample Column name
#' @return A RangedSummarizedExperiment
#' @keywords internal
#' @noRd
.asSites <- function(data, sample = "sample") {
    data <- .validatePileup(data)
    if (length(sample) != 1L || !nzchar(sample)) {
        stop("sample must be one non-empty name")
    }
    sample <- as.character(sample)
    parts <- .splitPosition(data$position)
    assays <- lapply(BASES, function(base) {
        matrix(
            data[[base]],
            ncol = 1L,
            dimnames = list(NULL, sample)
        )
    })
    names(assays) <- BASES
    extra <- setdiff(colnames(data), PILEUP_COLUMNS)
    rowData <- S4Vectors::DataFrame(
        reference = Biostrings::DNAStringSet(data$reference)
    )
    if (length(extra) > 0L) {
        rowData <- cbind(
            rowData,
            S4Vectors::DataFrame(data[, extra, drop = FALSE])
        )
    }
    ranges <- GenomicRanges::GRanges(
        seqnames = parts$chrom,
        ranges = IRanges::IRanges(start = parts$pos, width = 1L)
    )
    if (!anyDuplicated(data$position)) {
        names(ranges) <- data$position
    }
    sites <- SummarizedExperiment::SummarizedExperiment(
        assays = assays,
        rowRanges = ranges,
        colData = S4Vectors::DataFrame(row.names = sample)
    )
    SummarizedExperiment::rowData(sites) <- rowData
    sites
}
