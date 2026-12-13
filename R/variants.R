#' Filter variants in a VCF object
#'
#' Keep variants that pass region, score, depth and allele-fraction cuts.
#'
#' @details
#' A depth filter uses INFO/DP and runs only when that field is present
#' and \code{depth} is greater than 1.
#' \code{minHeterozygosity} is INFO/MMsum divided by INFO/DP.
#' \code{minAlleleHeterozygosity} uses the largest INFO/MM count divided
#' by INFO/DP. A value of 0 skips either filter.
#' \code{minAlleleFraction} uses the GENO/AD allele counts and runs only
#' when that field is present.
#' A FILTER value of \code{.} is replaced by \code{PASS}.
#' \code{file = NULL} returns the object and does not write a file.
#'
#' @param vcfFile A \code{VCF} object or the path of a VCF file
#' @param regions A \code{GRanges}, or the path of a tab-delimited file
#'     with columns \code{seqnames}, \code{start} and \code{end}.
#'     \code{NULL}, the default, does not restrict the ranges
#' @param depth Minimum INFO/DP. Default value is 1, which does not drop
#'     sites
#' @param minAlleleFraction Minimum allele fraction from GENO/AD.
#'     \code{NULL}, the default, skips this filter
#' @param score Minimum QUAL. \code{NULL}, the default, skips this filter
#' @param minHeterozygosity Minimum INFO/MMsum divided by INFO/DP.
#'     Default value is 0
#' @param minAlleleHeterozygosity Minimum largest INFO/MM count divided by
#'     INFO/DP. Default value is 0
#' @param index If \code{TRUE}, bgzip the file and write a tabix index.
#'     Used only when \code{file} is not \code{NULL}. Default value is
#'     \code{FALSE}
#' @param file VCF path. \code{NULL}, the default, does not write a file
#' @return A \code{CollapsedVCF} of the variants that passed. The same
#'     object is written when \code{file} is not \code{NULL}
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
#' @importFrom VariantAnnotation readVcf writeVcf
#' @importFrom GenomicRanges makeGRangesFromDataFrame findOverlaps
#' @importFrom S4Vectors queryHits
#' @importFrom SummarizedExperiment rowRanges
#' @importFrom VariantAnnotation geno info fixed "fixed<-"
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
    geno_fields <- rownames(geno(x = SNVs))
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
        geno_fields = geno_fields,
        workDir = NULL
    )
    ### Replace "." with "PASS" in the FILTER field.
    SNVs <- .replaceFilterPass(SNVs)
    ### Optional VCF file. The object is always returned
    if (!is.null(file)) {
        .writeFilteredVcf(SNVs, file, index)
    }
    SNVs
}

#' Resolve the working directory and the VCF directory
#'
#' @param vcfDir Directory of the VCF file, or \code{NULL}
#' @param workDir Working directory, or \code{NULL} for \code{getwd}
#' @return A list with \code{workDir} and \code{vcfDir}
#' @keywords internal
#' @noRd
.resolveVariantPaths <- function(vcfDir, workDir) {
    if (is.null(x = workDir)) {
        workDir <- getwd()
    }
    list(
        workDir = workDir,
        vcfDir = if (is.null(x = vcfDir)) {
            workDir
        } else {
            paste(workDir, vcfDir, sep = "/")
        }
    )
}

#' Apply the requested variant filters
#'
#' Each cut runs only when its INFO or GENO field is present.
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
#' @param workDir Unused. Kept so callers can pass a directory
#' @return The filtered \code{CollapsedVCF}
#' @keywords internal
#' @noRd
.applyVariantFilters <- function(
    SNVs, gr, depth, vaf, score, heterozyg, heterozyg1,
    info_fields, geno_fields, workDir
) {
    if (!is.null(x = gr)) {
        SNVs <- .filterByGenomicLocation(SNVs, gr, workDir)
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

#' Apply INFO filters used by GATK
#'
#' Each comparison runs only when that INFO field is present.
#'
#' @param SNVs A \code{CollapsedVCF}
#' @param qd Minimum QD, or \code{NULL}
#' @param mq Minimum MQ, or \code{NULL}
#' @param sor Maximum SOR, or \code{NULL}
#' @param fs Maximum FS, or \code{NULL}
#' @param mqrs Minimum MQRankSum, or \code{NULL}
#' @param rpps Minimum ReadPosRankSum, or \code{NULL}
#' @param info_fields INFO field names present in \code{SNVs}
#' @return The filtered \code{CollapsedVCF}
#' @keywords internal
#' @noRd
.applyGatkInfoFilters <- function(
    SNVs, qd, mq, sor, fs, mqrs, rpps,
    info_fields
) {
    if (!is.null(x = qd) && "QD" %in% info_fields) {
        SNVs <- .filterByInfoGreater(SNVs, "QD", qd)
    }
    if (!is.null(x = mq) && "MQ" %in% info_fields) {
        SNVs <- .filterByInfoGreater(SNVs, "MQ", mq)
    }
    if (!is.null(x = sor) && "SOR" %in% info_fields) {
        SNVs <- .filterByInfoLess(SNVs, "SOR", sor)
    }
    if (!is.null(x = fs) && "FS" %in% info_fields) {
        SNVs <- .filterByInfoLess(SNVs, "FS", fs)
    }
    if (!is.null(x = mqrs) && "MQRankSum" %in% info_fields) {
        SNVs <- .filterByInfoGreater(SNVs, "MQRankSum", mqrs)
    }
    if (!is.null(x = rpps) && "ReadPosRankSum" %in% info_fields) {
        SNVs <- .filterByInfoGreater(SNVs, "ReadPosRankSum", rpps)
    }
    SNVs
}

#' Write the filtered VCF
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

#' Keep variants that fall inside the requested intervals
#'
#' @param SNVs A \code{CollapsedVCF}
#' @param gr A \code{GRanges} or the path of a region file
#' @param workDir Unused
#' @return The filtered \code{CollapsedVCF}
#' @keywords internal
#' @noRd
.filterByGenomicLocation <- function(SNVs, gr, workDir) {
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

#' Keep variants whose QUAL reaches the threshold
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

#' Keep variants whose INFO/DP reaches the threshold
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

#' Keep variants whose MMsum/DP reaches the threshold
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

#' Keep variants whose largest MM count divided by DP reaches the threshold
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

#' Keep variants whose GENO/AD allele fraction reaches the threshold
#'
#' @param SNVs A \code{CollapsedVCF}
#' @param vaf Minimum allele fraction
#' @return The filtered \code{CollapsedVCF}
#' @keywords internal
#' @noRd
.filterByVaf <- function(SNVs, vaf) {
    ad <- geno(x = SNVs)$AD
    ad_mat <- do.call(rbind, ad)
    if (ncol(ad_mat) < 2) {
        return(SNVs)
    }
    ref <- ad_mat[, 1]
    alt <- ad_mat[, 2]
    af <- alt / (ref + alt)
    af[is.na(x = af)] <- 0
    keep <- !is.na(af) & af >= vaf
    SNVs[keep]
}

#' Keep variants whose INFO field is at least the threshold
#'
#' @param SNVs A \code{CollapsedVCF}
#' @param field INFO field name
#' @param threshold Minimum value
#' @return The filtered \code{CollapsedVCF}
#' @keywords internal
#' @noRd
.filterByInfoGreater <- function(SNVs, field, threshold) {
    vals <- info(x = SNVs)[[field]]
    keep <- !is.na(vals) & vals >= threshold
    SNVs[keep]
}

#' Keep variants whose INFO field is at most the threshold
#'
#' @param SNVs A \code{CollapsedVCF}
#' @param field INFO field name
#' @param threshold Maximum value
#' @return The filtered \code{CollapsedVCF}
#' @keywords internal
#' @noRd
.filterByInfoLess <- function(SNVs, field, threshold) {
    vals <- info(x = SNVs)[[field]]
    keep <- !is.na(vals) & vals <= threshold
    SNVs[keep]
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


#' Compare called variants with a truth set
#'
#' Count true positives, false positives and false negatives by chromosome,
#' position and allele.
#'
#' @details
#' Records are split into SNV and indel classes by the length of REF and
#' ALT. Metrics are reported for each class and for all records together.
#' Precision is \code{TP / (TP + FP)}. Recall is \code{TP / (TP + FN)}.
#' F1 is their harmonic mean.
#' Precision and F1 are \code{NA} when the query has no variants of that
#' class. Recall is 0 in that case when the truth set is not empty.
#' MCC needs \code{nPositions}, the number of positions that could have
#' been called. True negatives are \code{nPositions - TP - FP - FN}.
#' Without \code{nPositions}, \code{TN} and \code{MCC} are \code{NA}.
#'
#' @param refVcf A \code{VCF} object or the path of the truth VCF
#' @param queryVcf A \code{VCF} object or the path of the called VCF
#' @param featureTable If \code{TRUE}, attach a per-variant table as the
#'     \code{featureTable} attribute. Default value is \code{FALSE}
#' @param nPositions Number of positions at which a variant could have been
#'     called. \code{NULL}, the default, leaves \code{TN} and \code{MCC}
#'     as \code{NA}
#' @param file CSV path for the per-variant table. \code{NULL}, the default,
#'     does not write that table. A path also builds the table when
#'     \code{featureTable} is \code{FALSE}
#' @return A data.frame with rows \code{SNVs}, \code{INDELs} and \code{ALL}.
#'     Columns are \code{TP}, \code{FP}, \code{FN}, \code{TN},
#'     \code{Precision}, \code{Recall}, \code{F1} and \code{MCC}.
#'     The per-variant table is the \code{featureTable} attribute when it
#'     is built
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
#' @importFrom data.table fread as.data.table data.table fifelse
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

#' Turn one VCF argument into the benchmark table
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
#' Multi-allelic ALT values are split. A record is an SNV when both REF
#' and ALT are one base, and an indel otherwise. The match key is
#' \code{chrom:pos_REF>ALT}.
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

#' Count overlap between truth keys and called keys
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
