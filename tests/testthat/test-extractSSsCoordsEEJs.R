test_that("minReads uses every sample column after strand", {
    base <- data.frame(
        eej_id = c("J1", "J2", "J3"),
        gene_id = "GENE1",
        seqnames = "chr1",
        start = c(30L, 80L, 120L),
        end = c(50L, 100L, 140L),
        strand = "+",
        stringsAsFactors = FALSE
    )
    one <- base
    one$sample1 <- c(1L, 10L, 4L)
    keptOne <- extractSpliceSitesFromJunctions(one, minReads = 5)
    expect_equal(length(keptOne$fiveSSs), 1L)

    two <- base
    two$sample1 <- c(100L, 1L, 1L)
    two$sample2 <- c(1L, 1L, 9L)
    keptTwo <- extractSpliceSitesFromJunctions(two, minReads = 5)
    expect_equal(length(keptTwo$fiveSSs), 2L)

    three <- base[1, , drop = FALSE]
    three$sample1 <- 100L
    three$sample2 <- 1L
    three$sample3 <- 1L
    keptThree <- extractSpliceSitesFromJunctions(three, minReads = 5)
    expect_equal(length(keptThree$fiveSSs), 1L)

    low <- base[1, , drop = FALSE]
    low$sample1 <- 1L
    low$sample2 <- 1L
    low$sample3 <- 1L
    dropped <- extractSpliceSitesFromJunctions(low, minReads = 5)
    expect_equal(length(dropped$fiveSSs), 0L)
})

test_that("extractSpliceSitesFromJunctions returns fiveSSs and threeSSs", {
    eej <- system.file("extdata", "test_eejs.txt", package = "huGSVspliceR")
    skip_if(eej == "", "test EEJ not available")
    res <- extractSpliceSitesFromJunctions(junctions = eej, minReads = 5)
    expect_s4_class(res, "GRangesList")
    expect_named(res, c("fiveSSs", "threeSSs"))
    expect_s4_class(res$fiveSSs, "GRanges")
    expect_s4_class(res$threeSSs, "GRanges")
    expect_equal(length(res$fiveSSs), 2)
    expect_equal(length(res$threeSSs), 2)
})
