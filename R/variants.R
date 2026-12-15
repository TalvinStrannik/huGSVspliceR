#' Filter variants in a VCF object
#'
#' Filter variants by genomic region, QUAL, depth and allele fraction.
#'
#' @details
#' The depth filter uses INFO/DP. It runs when that field is present and
#' \code{depth} is greater than 1.
#' \code{minHeterozygosity} is INFO/MMsum divided by INFO/DP.
#' \code{minAlleleHeterozygosity} is the largest INFO/MM count divided by
#' INFO/DP. A value of 0 leaves that ratio unfiltered.
#' \code{minAlleleFraction} uses GENO/AD. It runs when that field is
#' present. The fraction is the first alternate depth divided by the sum
#' of the reference depth and that alternate depth. A record is kept when
#' the largest fraction across samples reaches the threshold. A sample
#' whose depth vector has fewer than two values is ignored.
#' A filter that needs a missing INFO or GENO field is skipped.
#' A FILTER value of \code{.} is replaced by \code{PASS}.
#'
#' @param vcfFile object of class \code{VCF}, or a character string giving
#'     the path to a VCF file.
#' @param regions object of class \code{GRanges}, or a character string
#'     giving the path to a tab-delimited file. This file should include
#'     three mandatory fields: i) \code{seqnames} - chromosome name;
#'     ii) \code{start} - start coordinate; iii) \code{end} - end
#'     coordinate. Default value is \code{NULL}, which keeps every range.
#' @param depth numeric value giving the minimum INFO/DP. Default value is
#'     1, which keeps every site.
#' @param minAlleleFraction numeric value giving the minimum allele
#'     fraction from GENO/AD. Default value is \code{NULL}, which skips
#'     this filter.
#' @param score numeric value giving the minimum QUAL. Default value is
#'     \code{NULL}, which skips this filter.
#' @param minHeterozygosity numeric value giving the minimum INFO/MMsum
#'     divided by INFO/DP. Default value is 0.
#' @param minAlleleHeterozygosity numeric value giving the minimum of the
#'     largest INFO/MM count divided by INFO/DP. Default value is 0.
#' @param index a logical value, \code{TRUE} or \code{FALSE}.
#'     If \code{TRUE}, bgzip the file and write a tabix index.
#'     Used only when \code{file} is not
#'     \code{NULL}. Default value is \code{FALSE}.
#' @param file character string giving the path to a VCF file to write.
#'     Default value is \code{NULL}, which returns the object and skips
#'     the file.
#' @return object of class \code{CollapsedVCF} with the variants that
#'     passed the filters. The same object is written when \code{file} is
#'     not \code{NULL}.
#' @seealso
#' \code{\link{exportSnvsToVcf}}, \code{\link{benchmarkVariants}},
#' \code{\link{callSnvs}}
#' @examples
#' ex <- system.file("extdata", package = "huGSVspliceR")
#' workDir <- tempdir()
#' file.copy(
#'     file.path(ex, "test_truth.vcf"),
#'     file.path(workDir, "test.vcf"),
#'     overwrite = TRUE
#' )
#' filterVariants(
#'     vcfFile = file.path(workDir, "test.vcf"),
#'     depth = 5
#' )
#' @export
#' @importFrom SummarizedExperiment rowRanges
filterVariants <- function(vcfFile,
    regions = NULL,
    depth = 1,
    minAlleleFraction = NULL,
    score = NULL,
    minHeterozygosity = 0,
    minAlleleHeterozygosity = 0,
    index = FALSE,
    file = NULL) {
    ### A VCF object is used as given. A path is read from disk.
    if (inherits(vcfFile, "VCF")) {
        SNVs <- vcfFile
    } else {
        SNVs <- readVcf(file = vcfFile)
    }
    ### Detecting available INFO and GENO fields.
    info_fields <- colnames(info(x = SNVs))
    geno_fields <- names(geno(x = SNVs))
    ### Multi-stage filtering.
    SNVs <- .applyVariantFilters(
        SNVs = SNVs,
        gr = regions,
        depth = depth,
        vaf = minAlleleFraction,
        score = score,
        heterozyg = minHeterozygosity,
        heterozyg1 = minAlleleHeterozygosity,
        info_fields = info_fields,
        geno_fields = geno_fields
    )
    ### Replace "." with "PASS" in the FILTER field.
    SNVs <- .replaceFilterPass(SNVs)
    ### Optional VCF file. The object is always returned
    if (!is.null(file)) {
        .writeFilteredVcf(SNVs, file, index)
    }
    SNVs
}

#' Apply the requested variant filters
#'
#' Apply each cut when its INFO or GENO field is present.
#'
#' @param SNVs A \code{CollapsedVCF}
#' @param gr A \code{GRanges}, a region-file path, or \code{NULL}
#' @param depth Minimum INFO/DP
#' @param vaf Minimum allele fraction, or \code{NULL}
#' @param score Minimum QUAL, or \code{NULL}
#' @param heterozyg Minimum MMsum/DP
#' @param heterozyg1 Minimum largest MM count divided by DP
#' @param info_fields INFO field names present in \code{SNVs}
#' @param geno_fields GENO field names present in \code{SNVs}
#' @return The filtered \code{CollapsedVCF}
#' @keywords internal
#' @noRd
.applyVariantFilters <- function(
    SNVs, gr, depth, vaf, score, heterozyg, heterozyg1,
    info_fields, geno_fields
) {
    if (!is.null(x = gr)) {
        SNVs <- .filterByGenomicLocation(SNVs, gr)
    }
    if (!is.null(x = score)) {
        SNVs <- .filterByQual(SNVs, score)
    }
    if (depth > 1 && "DP" %in% info_fields) {
        SNVs <- .filterByDepth(SNVs, depth)
    }
    if (heterozyg > 0 && "MMsum" %in% info_fields) {
        SNVs <- .filterByTotalHeterozygosity(SNVs, heterozyg)
    }
    if (heterozyg1 > 0 && "MM" %in% info_fields) {
        SNVs <- .filterByFirstAlleleHeterozygosity(SNVs, heterozyg1)
    }
    if (!is.null(x = vaf) && "AD" %in% geno_fields) {
        SNVs <- .filterByVaf(SNVs, vaf)
    }
    SNVs
}

#' Write the filtered VCF
#'
#' Write the filtered records, and bgzip them when \code{index} is
#' \code{TRUE}.
#'
#' @param SNVs A \code{CollapsedVCF}
#' @param file Output VCF path
#' @param index If \code{TRUE}, bgzip the file and write a tabix index
#' @return The path, invisibly
#' @keywords internal
#' @noRd
.writeFilteredVcf <- function(SNVs, file, index) {
    writeVcf(obj = SNVs, filename = file, index = index)
    invisible(file)
}

#' Filter variants that fall inside the requested intervals
#'
#' @param SNVs A \code{CollapsedVCF}
#' @param gr A \code{GRanges} or the path to a region file
#' @return The filtered \code{CollapsedVCF}
#' @keywords internal
#' @noRd
.filterByGenomicLocation <- function(SNVs, gr) {
    if (inherits(gr, "GRanges")) {
        intervals <- gr
    } else {
        intervals <- utils::read.table(
            file = gr,
            sep = "\t",
            header = TRUE,
            quote = "\"",
            as.is = TRUE
        )
        intervals <- makeGRangesFromDataFrame(df = intervals)
    }
    hits <- findOverlaps(
        query = rowRanges(x = SNVs),
        subject = intervals,
        type = "within",
        ignore.strand = TRUE
    )
    SNVs[queryHits(x = hits)]
}

#' Filter variants whose QUAL reaches the threshold
#'
#' @param SNVs A \code{CollapsedVCF}
#' @param score Minimum QUAL
#' @return The filtered \code{CollapsedVCF}
#' @keywords internal
#' @noRd
.filterByQual <- function(SNVs, score) {
    vals <- rowRanges(x = SNVs)$QUAL
    keep <- !is.na(vals) & vals >= score
    SNVs[keep]
}

#' Filter variants whose INFO/DP reaches the threshold
#'
#' @param SNVs A \code{CollapsedVCF}
#' @param depth Minimum DP
#' @return The filtered \code{CollapsedVCF}
#' @keywords internal
#' @noRd
.filterByDepth <- function(SNVs, depth) {
    vals <- info(x = SNVs)$DP
    keep <- !is.na(vals) & vals >= depth
    SNVs[keep]
}

#' Filter variants whose MMsum/DP reaches the threshold
#'
#' @param SNVs A \code{CollapsedVCF}
#' @param heterozyg Minimum MMsum divided by DP
#' @return The filtered \code{CollapsedVCF}
#' @keywords internal
#' @noRd
.filterByTotalHeterozygosity <- function(SNVs, heterozyg) {
    ratio <- info(x = SNVs)$MMsum / info(x = SNVs)$DP
    keep <- !is.na(ratio) & ratio >= heterozyg
    SNVs[keep]
}

#' Filter variants whose largest MM count divided by DP reaches the threshold
#'
#' @param SNVs A \code{CollapsedVCF}
#' @param heterozyg1 Minimum largest MM count divided by DP
#' @return The filtered \code{CollapsedVCF}
#' @keywords internal
#' @noRd
.filterByFirstAlleleHeterozygosity <- function(SNVs, heterozyg1) {
    MM <- vapply(
        strsplit(as.character(info(x = SNVs)$MM), split = ","),
        function(y) max(as.numeric(y), na.rm = TRUE),
        numeric(1)
    )
    ratio <- MM / info(x = SNVs)$DP
    keep <- !is.na(ratio) & ratio >= heterozyg1
    SNVs[keep]
}

#' Filter variants whose GENO/AD allele fraction reaches the threshold
#'
#' Filter on the first alternate depth divided by the sum of the reference
#' depth and that alternate depth. Samples are reduced by the largest
#' fraction. Depth vectors of different lengths are read one cell at a
#' time.
#'
#' @param SNVs A \code{CollapsedVCF}
#' @param vaf Minimum allele fraction
#' @return The filtered \code{CollapsedVCF}
#' @keywords internal
#' @noRd
.filterByVaf <- function(SNVs, vaf) {
    af <- .alleleFractions(geno(x = SNVs)$AD)
    keep <- !is.na(af) & af >= vaf
    SNVs[keep]
}

#' Calculate the largest first-alternate fraction across samples
#'
#' @param ad GENO/AD matrix, one depth vector per sample
#' @return One fraction per variant
#' @keywords internal
#' @noRd
.alleleFractions <- function(ad) {
    if (is.null(dim(ad))) {
        return(vapply(ad, .twoAlleleFraction, numeric(1)))
    }
    nVar <- nrow(ad)
    nSam <- ncol(ad)
    af <- rep(NA_real_, nVar)
    for (i in seq_len(nVar)) {
        sampleAf <- vapply(seq_len(nSam), function(j) {
            .twoAlleleFraction(unlist(ad[i, j], use.names = FALSE))
        }, numeric(1))
        if (any(is.finite(sampleAf))) {
            af[i] <- max(sampleAf, na.rm = TRUE)
        }
    }
    af
}

#' Calculate the fraction from the first two allele depths
#'
#' @param counts Allele depths for one sample
#' @return The fraction, or \code{NA} when fewer than two depths are present
#' @keywords internal
#' @noRd
.twoAlleleFraction <- function(counts) {
    counts <- as.numeric(counts)
    if (length(counts) < 2L || anyNA(counts[seq_len(2L)])) {
        return(NA_real_)
    }
    total <- counts[[1L]] + counts[[2L]]
    if (!is.finite(total) || total <= 0) {
        return(NA_real_)
    }
    counts[[2L]] / total
}

#' Replace a missing FILTER value with PASS
#'
#' @param SNVs A \code{CollapsedVCF}
#' @return The same object with \code{.} written as \code{PASS}
#' @keywords internal
#' @noRd
.replaceFilterPass <- function(SNVs) {
    fixed_SNVs <- fixed(x = SNVs)
    fixed_SNVs$FILTER[fixed_SNVs$FILTER == "."] <- "PASS"
    fixed(x = SNVs) <- fixed_SNVs
    SNVs
}


#' Benchmark called variants against a truth set
#'
#' Benchmark called variants by chromosome, position and allele.
#'
#' @details
#' Records are split into SNV and indel classes by the length of REF and
#' ALT. Metrics are reported for each class and for all records together.
#' Precision is \code{TP / (TP + FP)}. Recall is \code{TP / (TP + FN)}.
#' F1 is their harmonic mean.
#' Precision and F1 are \code{NA} when the query has no variants of that
#' class. Recall is 0 when the query is empty and the truth set is not.
#' MCC uses \code{nPositions}, the number of positions that could have
#' been called. True negatives are \code{nPositions - TP - FP - FN}.
#' With the default \code{nPositions = NULL}, \code{TN} and \code{MCC} are
#' \code{NA}.
#'
#' @param refVcf object of class \code{VCF}, or a character string giving
#'     the path to the truth VCF.
#' @param queryVcf object of class \code{VCF}, or a character string giving
#'     the path to the called VCF.
#' @param featureTable a logical value, \code{TRUE} or \code{FALSE}.
#'     If \code{TRUE}, attach a per-variant table as the
#'     \code{featureTable} attribute.
#'     Default value is \code{FALSE}.
#' @param nPositions integer giving the number of positions at which a
#'     variant could have been called. Default value is \code{NULL}, which
#'     leaves \code{TN} and \code{MCC} as \code{NA}.
#' @param file character string giving the path to a CSV file for the
#'     per-variant table. Default value is \code{NULL}, which skips that
#'     file. A path also builds the table when \code{featureTable} is
#'     \code{FALSE}.
#' @return data.frame object with rows \code{SNVs}, \code{INDELs} and
#'     \code{ALL}, and with columns:
#' \describe{
#'     \item{TP}{true positives.}
#'     \item{FP}{false positives.}
#'     \item{FN}{false negatives.}
#'     \item{TN}{true negatives. \code{NA} when \code{nPositions} is
#'         \code{NULL}.}
#'     \item{Precision}{\code{TP / (TP + FP)}.}
#'     \item{Recall}{\code{TP / (TP + FN)}.}
#'     \item{F1}{harmonic mean of precision and recall.}
#'     \item{MCC}{Matthews correlation coefficient. \code{NA} when
#'         \code{nPositions} is \code{NULL}.}
#' }
#' The \code{featureTable} attribute, when built, is a data.frame with
#' columns:
#' \describe{
#'     \item{CHROM}{chromosome name.}
#'     \item{POS}{position.}
#'     \item{REF}{called reference allele.}
#'     \item{REF.truth}{truth reference allele.}
#'     \item{ALT}{alternate allele.}
#'     \item{type}{\code{SNP} or \code{INDEL}.}
#'     \item{tag}{\code{TP}, \code{FP} or \code{FN}.}
#' }
#' @seealso
#' \code{\link{filterVariants}}, \code{\link{exportSnvsToVcf}}
#' @examples
#' ex <- system.file("extdata", package = "huGSVspliceR")
#' workDir <- tempdir()
#' file.copy(
#'     file.path(ex, "test_truth.vcf"),
#'     file.path(workDir, "ref.vcf"),
#'     overwrite = TRUE
#' )
#' file.copy(
#'     file.path(ex, "test_query.vcf"),
#'     file.path(workDir, "query.vcf"),
#'     overwrite = TRUE
#' )
#' benchmarkVariants(
#'     refVcf = file.path(workDir, "ref.vcf"),
#'     queryVcf = file.path(workDir, "query.vcf")
#' )
#' @export
benchmarkVariants <- function(
    refVcf,
    queryVcf,
    featureTable = FALSE,
    nPositions = NULL,
    file = NULL
) {
    ### A VCF object is converted in memory. A path is read from disk.
    truth <- .benchmarkInput(refVcf)
    test <- .benchmarkInput(queryVcf)
    ### Development of the metrics.
    metrics <- rbind(
        SNVs = .getBenchmarkMetrics(
            truth_keys = truth[type == "SNP", key],
            test_keys = test[type == "SNP", key],
            nPositions = nPositions
        ),
        INDELs = .getBenchmarkMetrics(
            truth_keys = truth[type == "INDEL", key],
            test_keys = test[type == "INDEL", key],
            nPositions = nPositions
        ),
        ALL = .getBenchmarkMetrics(
            truth_keys = truth$key,
            test_keys = test$key,
            nPositions = nPositions
        )
    )
    ### Optional per-variant table. A file is written only when requested
    if (isTRUE(x = featureTable) || !is.null(file)) {
        features <- .benchmarkFeatureTable(truth, test)
        attr(metrics, "featureTable") <- features
        if (!is.null(file)) {
            utils::write.csv(x = features, file = file, row.names = FALSE)
        }
    }
    metrics
}

#' Prepare one VCF argument as the benchmark table
#'
#' @param input A VCF object or a file name
#' @return A data.table of variant keys
#' @keywords internal
#' @noRd
.benchmarkInput <- function(input) {
    if (inherits(input, "VCF")) {
        alt <- VariantAnnotation::alt(input)
        n <- lengths(alt)
        records <- data.frame(
            CHROM = rep(as.character(GenomicRanges::seqnames(
                SummarizedExperiment::rowRanges(input)
            )), n),
            POS = rep(BiocGenerics::start(
                SummarizedExperiment::rowRanges(input)
            ), n),
            REF = rep(as.character(VariantAnnotation::ref(input)), n),
            ALT = as.character(unlist(alt)),
            stringsAsFactors = FALSE
        )
        return(.readVcfAsDataTable(records))
    }
    .readVcfAsDataTable(input)
}

#' Read VCF records into a matching table
#'
#' Read VCF records and split multi-allelic ALT values. A record is an SNV
#' when both REF and ALT are one base, and an indel otherwise. The match
#' key is \code{chrom:pos_REF>ALT}.
#'
#' @param input A VCF path or a data.frame with the VCF columns
#' @return A data.table with \code{key} and \code{type}
#' @keywords internal
#' @noRd
.readVcfAsDataTable <- function(input) {
    if (is.character(x = input) && file.exists(x = input)) {
        if (file.size(input) == 0) {
            stop("VCF file is empty: ", input)
        }
        vcf <- fread(
            input,
            skip = "##",
            header = TRUE,
            sep = "\t",
            data.table = TRUE
        )
        if (ncol(vcf) < 8 || nrow(vcf) == 0) {
            stop("VCF file contains no variant records: ", input)
        }
        colnames(x = vcf)[seq_len(8)] <- c(
            "CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"
        )
    } else if (is.data.frame(x = input)) {
        vcf <- as.data.table(x = input)
    } else {
        stop("Input data must be a path to a file or data frame.")
    }
    vcf <- vcf[, .(ALT = unlist(x = strsplit(x = ALT, split = ","))),
        by = .(CHROM, POS = as.integer(x = POS), REF)
    ]
    vcf[, type := ifelse(
        nchar(x = REF) == 1 & nchar(x = ALT) == 1,
        "SNP", "INDEL"
    )]
    vcf[, key := paste0(CHROM, ":", POS, "_", REF, ">", ALT)]
    vcf
}

#' Get overlap counts between truth keys and called keys
#'
#' @param truth_keys Character vector of truth keys
#' @param test_keys Character vector of called keys
#' @param nPositions Number of eligible positions, or \code{NULL}
#' @return A one-row data.frame of TP, FP, FN, TN, precision, recall, F1
#'     and MCC
#' @keywords internal
#' @noRd
.getBenchmarkMetrics <- function(truth_keys, test_keys, nPositions = NULL) {
    truth_keys <- unique(truth_keys)
    test_keys <- unique(test_keys)
    TP <- sum(test_keys %in% truth_keys)
    FP <- sum(!test_keys %in% truth_keys)
    FN <- sum(!truth_keys %in% test_keys)
    precision <- if ((TP + FP) == 0) NA else TP / (TP + FP)
    recall <- if ((TP + FN) == 0) NA else TP / (TP + FN)
    f1 <- if (is.na(x = precision) || is.na(x = recall) ||
        (precision + recall) == 0) {
        NA
    } else {
        2 * precision * recall / (precision + recall)
    }
    TN <- NA_integer_
    mcc <- NA_real_
    if (!is.null(nPositions)) {
        if (length(nPositions) != 1L || !is.numeric(nPositions) ||
            !is.finite(nPositions) || nPositions < 0) {
            stop("nPositions must be one non-negative number")
        }
        TN <- as.integer(nPositions) - as.integer(TP + FP + FN)
        if (TN < 0L) {
            stop("nPositions is smaller than TP + FP + FN")
        }
        denom <- sqrt(as.numeric(TP + FP) * (TP + FN) * (TN + FP) * (TN + FN))
        mcc <- if (!is.finite(denom) || denom == 0) {
            NA_real_
        } else {
            (as.numeric(TP) * TN - as.numeric(FP) * FN) / denom
        }
    }
    data.frame(
        TP = as.integer(x = TP),
        FP = as.integer(x = FP),
        FN = as.integer(x = FN),
        TN = TN,
        Precision = round(x = precision, digits = 4),
        Recall = round(x = recall, digits = 4),
        F1 = round(x = f1, digits = 4),
        MCC = round(x = mcc, digits = 4)
    )
}

#' Label each variant as TP, FP or FN
#'
#' Label every truth or query record as a true positive, false positive
#' or false negative.
#'
#' @param truth data.table of truth variants
#' @param test data.table of called variants
#' @return A data.frame with a \code{tag} column
#' @keywords internal
#' @noRd
.benchmarkFeatureTable <- function(truth, test) {
    merged <- merge(
        truth[, .(key, CHROM, POS, REF, ALT, type)],
        test[, .(key, CHROM, POS, REF, ALT, type)],
        by = "key", all = TRUE, suffixes = c(".truth", ".test")
    )
    merged[, tag := fifelse(
        !is.na(x = CHROM.truth) & !is.na(x = CHROM.test), "TP",
        fifelse(is.na(x = CHROM.truth) & !is.na(x = CHROM.test), "FP", "FN")
    )]
    clean <- data.frame(
        CHROM = fifelse(
            is.na(merged$CHROM.test),
            merged$CHROM.truth,
            merged$CHROM.test
        ),
        POS = fifelse(
            is.na(merged$POS.test),
            merged$POS.truth,
            merged$POS.test
        ),
        REF = merged$REF.test,
        REF.truth = merged$REF.truth,
        ALT = merged$ALT.test,
        type = fifelse(
            is.na(merged$type.test),
            merged$type.truth,
            merged$type.test
        ),
        tag = merged$tag
    )
    clean
}
