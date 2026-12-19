read_vcf_body <- function(path) {
    lines <- readLines(path)
    lines <- lines[!startsWith(lines, "#")]
    read.delim(
        text = paste(lines, collapse = "\n"),
        header = FALSE,
        sep = "\t",
        col.names = c(
            "CHROM", "POS", "ID", "REF", "ALT",
            "QUAL", "FILTER", "INFO"
        )
    )
}

run_table_caller <- function(criteria, output, model = "log_reg",
    probability = FALSE) {
    fr <- system.file("extdata", "test_pileup.csv", package = "huGSVspliceR")
    td <- tempfile(paste0("call-", criteria, "-"))
    dir.create(td)
    ex_before <- list.files(system.file(
        "extdata",
        package = "huGSVspliceR"
    ))
    sites <- callSnvs(
        sites = makeSiteTable(fr),
        criteria = criteria,
        model = model,
        probability = probability,
        file = file.path(td, paste0(output, ".vcf"))
    )
    expect_s4_class(sites, "RangedSummarizedExperiment")
    score <- if (criteria == "ml") "ML_Prediction" else criteria
    expect_true(score %in% colnames(SummarizedExperiment::rowData(sites)))
    ex_after <- list.files(system.file(
        "extdata",
        package = "huGSVspliceR"
    ))
    expect_identical(ex_after, ex_before)
    td
}

test_that("callSnvs defaults to the binomial test", {
    fr <- system.file("extdata", "test_pileup.csv", package = "huGSVspliceR")
    skip_if(fr == "", "test pileup not available")
    sites <- makeSiteTable(fr)
    default <- callSnvs(sites, adjust = "none")
    named <- callSnvs(sites, criteria = "binomial", adjust = "none")
    cols <- colnames(SummarizedExperiment::rowData(default))
    expect_true("binomial" %in% cols)
    expect_false("entropy" %in% cols)
    expect_equal(
        SummarizedExperiment::rowData(default)$binomial,
        SummarizedExperiment::rowData(named)$binomial
    )
})

test_that("callSNVs fisher records the three pileup sites", {
    fr <- system.file("extdata", "test_pileup.csv", package = "huGSVspliceR")
    skip_if(fr == "", "test pileup not available")
    td <- run_table_caller("fisher", "sites")
    body <- read_vcf_body(file.path(td, "sites.vcf"))
    expect_equal(body$CHROM, rep("chr1", 3))
    expect_equal(body$POS, c(100, 200, 300))
    expect_equal(body$REF, c("A", "C", "G"))
    expect_equal(body$ALT, c("G", "G", "T"))
    expect_true(all(is.finite(body$QUAL)))
    expect_true(all(body$QUAL >= 0))
    strongest <- body$QUAL[body$POS == 200]
    expect_true(strongest >= max(body$QUAL[body$POS != 200]))
})

test_that("callSNVs binomial QUAL is a positive Phred score", {
    fr <- system.file("extdata", "test_pileup.csv", package = "huGSVspliceR")
    skip_if(fr == "", "test pileup not available")
    td <- run_table_caller("binomial", "sites")
    body <- read_vcf_body(file.path(td, "sites.vcf"))
    expect_equal(nrow(body), 3)
    expect_true(all(is.finite(body$QUAL)))
    expect_true(all(body$QUAL > 0))
})

test_that("callSNVs counting stores the reference-read ratio", {
    fr <- system.file("extdata", "test_pileup.csv", package = "huGSVspliceR")
    skip_if(fr == "", "test pileup not available")
    td <- run_table_caller("counting", "sites")
    body <- read_vcf_body(file.path(td, "sites.vcf"))
    row <- body[body$POS == 100, ]
    expect_equal(row$REF, "A")
    expect_equal(row$QUAL, 0.8)
})

test_that("callSNVs entropy and poisson write one row per pileup site", {
    fr <- system.file("extdata", "test_pileup.csv", package = "huGSVspliceR")
    skip_if(fr == "", "test pileup not available")
    for (criteria in c("entropy", "poisson")) {
        td <- run_table_caller(criteria, "sites")
        body <- read_vcf_body(file.path(td, "sites.vcf"))
        expect_equal(body$POS, c(100, 200, 300))
        expect_true(all(body$QUAL >= 0))
    }
})

test_that("the classifier keeps a site with no reads", {
    sites <- makeSiteTable(data.frame(
        position = c("chr1:1", "chr1:2"),
        reference = c("A", "A"),
        A = c(0L, 10L),
        C = c(0L, 10L),
        G = 0L,
        T = 0L,
        stringsAsFactors = FALSE
    ))
    scored <- callSnvs(sites, criteria = "ml")
    prob <- SummarizedExperiment::rowData(scored)$ML_Probability
    pred <- SummarizedExperiment::rowData(scored)$ML_Prediction
    expect_equal(nrow(scored), 2L)
    expect_true(is.na(prob[[1L]]))
    expect_true(is.finite(prob[[2L]]))
    expect_true(is.na(pred[[1L]]))
    expect_true(pred[[2L]] %in% c(0L, 1L))
})

test_that("callSNVs log_reg writes probabilities between 0 and 1", {
    fr <- system.file("extdata", "test_pileup.csv", package = "huGSVspliceR")
    skip_if(fr == "", "test pileup not available")
    td <- run_table_caller("ml", "sites", probability = TRUE)
    body <- read_vcf_body(file.path(td, "sites.vcf"))
    expect_true(nrow(body) > 0)
    expect_true(all(body$QUAL >= 0 & body$QUAL <= 1))
})

test_that("callSNVs stops without sites for table-based criteria", {
    expect_error(
        callSnvs(criteria = "fisher", file = "x.vcf"),
        "sites is required"
    )
})

test_that("callSnvs rejects the removed GATK criterion", {
    expect_error(
        callSnvs(
            sites = data.frame(
                position = "chr1:1", reference = "A",
                A = 1L, C = 0L, G = 0L, T = 0L
            ),
            criteria = "gatk"
        ),
        "should be one of"
    )
})

test_that("callSnvs accepts a count file and a data.frame", {
    fr <- system.file("extdata", "test_pileup.csv", package = "huGSVspliceR")
    skip_if(fr == "", "test pileup not available")
    from_file <- callSnvs(sites = fr, criteria = "counting", adjust = "none")
    from_frame <- callSnvs(
        sites = data.frame(
            position = "chr1:1",
            reference = "A",
            A = 8L, C = 1L, G = 0L, T = 0L
        ),
        criteria = "counting",
        adjust = "none"
    )
    expect_s4_class(from_file, "RangedSummarizedExperiment")
    expect_s4_class(from_frame, "RangedSummarizedExperiment")
})

test_that("callSNVs stops on invalid criteria", {
    expect_error(
        callSnvs(sites = "x.csv", criteria = "unknown"),
        "'arg' should be one of"
    )
})

test_that("callSnvs keeps colData, metadata and seqinfo of a SummarizedExperiment", {
    fr <- system.file("extdata", "test_pileup.csv", package = "huGSVspliceR")
    skip_if(fr == "", "test pileup not available")
    sites <- makeSiteTable(fr, sample = "NA12878")
    SummarizedExperiment::colData(sites)$batch <- "run1"
    S4Vectors::metadata(sites)$source <- "toy"
    Seqinfo::seqlengths(sites) <- 1000
    scored <- callSnvs(sites, criteria = "binomial", adjust = "BH")
    expect_equal(SummarizedExperiment::colData(scored)$batch, "run1")
    expect_equal(S4Vectors::metadata(scored)$source, "toy")
    expect_equal(Seqinfo::seqlengths(scored)[["chr1"]], 1000)
    expect_true("binomial" %in% colnames(SummarizedExperiment::rowData(scored)))
    expect_true("p_adjust" %in% colnames(SummarizedExperiment::rowData(scored)))
    ml <- callSnvs(sites, criteria = "ml")
    expect_equal(SummarizedExperiment::colData(ml)$batch, "run1")
    expect_true("ML_Prediction" %in% colnames(SummarizedExperiment::rowData(ml)))
})

test_that("callSNVs keeps p-values on the site table and writes Phred QUAL", {
    fr <- system.file("extdata", "test_pileup.csv", package = "huGSVspliceR")
    skip_if(fr == "", "test pileup not available")
    td <- tempfile("call-se-")
    dir.create(td)
    scored <- callSnvs(
        sites = makeSiteTable(fr),
        criteria = "fisher",
        file = file.path(td, "sites.vcf")
    )
    expect_s4_class(scored, "RangedSummarizedExperiment")
    p <- SummarizedExperiment::rowData(scored)$fisher
    expect_true(all(p > 0 & p <= 1))
    body <- read_vcf_body(file.path(td, "sites.vcf"))
    qual <- -10 * log10(p)
    qual[is.infinite(qual)] <- 1000
    expect_equal(body$QUAL, round(qual, 4))
    expect_equal(body$POS, c(100, 200, 300))
})
