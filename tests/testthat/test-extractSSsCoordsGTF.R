test_that("a single Ensembl chromosome keeps its splice sites", {
    exons <- GenomicRanges::GRanges(
        c("1:10-30:+", "1:50-70:+"),
        type = "exon",
        transcript_id = "TX1"
    )
    res <- extractSpliceSitesFromGtf(exons)
    expect_equal(length(res$fiveSSs), 1L)
    expect_equal(length(res$threeSSs), 1L)
    expect_equal(as.character(GenomicRanges::seqnames(res$fiveSSs)), "chr1")
    expect_equal(as.character(GenomicRanges::seqnames(res$threeSSs)), "chr1")
})

test_that("Ensembl names of mixed length all receive a chr prefix", {
    exons <- GenomicRanges::GRanges(
        c("1:10-30:+", "1:50-70:+", "10:10-30:+", "10:50-70:+"),
        type = "exon",
        transcript_id = c("TX1", "TX1", "TX2", "TX2")
    )
    res <- extractSpliceSitesFromGtf(exons)
    expect_setequal(
        as.character(GenomicRanges::seqnames(res$fiveSSs)),
        c("chr1", "chr10")
    )
})

test_that("extractSpliceSitesFromGtf returns fiveSSs and threeSSs", {
    gtf <- system.file("extdata", "test_annotation.gtf", package = "huGSVspliceR")
    skip_if(gtf == "", "test GTF not available")
    res <- extractSpliceSitesFromGtf(exons = gtf)
    expect_s4_class(res, "GRangesList")
    expect_named(res, c("fiveSSs", "threeSSs"))
    expect_s4_class(res$fiveSSs, "GRanges")
    expect_s4_class(res$threeSSs, "GRanges")
})
