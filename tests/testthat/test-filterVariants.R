write_ad_vcf <- function(path, samples) {
    header <- c(
        "##fileformat=VCFv4.2",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
        "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">",
        "##contig=<ID=chr1,length=1000>"
    )
    cols <- paste(c(
        "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT",
        names(samples)
    ), collapse = "\t")
    n <- length(samples[[1]])
    rows <- vapply(seq_len(n), function(i) {
        paste(c(
            "chr1",
            c(100L, 200L, 300L)[i],
            ".",
            "A",
            c("G", "G,T", "C")[i],
            ".",
            "PASS",
            ".",
            "GT:AD",
            vapply(samples, function(sample) sample[[i]], character(1))
        ), collapse = "\t")
    }, character(1))
    writeLines(c(header, cols, rows), path)
}

test_that("minAlleleFraction accepts unequal depths and several samples", {
    td <- tempfile("vaf-")
    dir.create(td)
    path <- file.path(td, "ad.vcf")
    write_ad_vcf(path, list(
        S1 = c("0/1:10,10", "0/1:5,5,1", "0/1:90,1"),
        S2 = c("0/1:20,1", "0/1:8,0,0", "0/1:50,1")
    ))
    kept <- filterVariants(path, minAlleleFraction = 0.2)
    expect_equal(length(kept), 2L)
    expect_equal(BiocGenerics::start(kept), c(100L, 200L))
})

test_that("minAlleleFraction filters one sample by the first alternate", {
    td <- tempfile("vaf-one-")
    dir.create(td)
    path <- file.path(td, "ad.vcf")
    writeLines(c(
        "##fileformat=VCFv4.2",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
        "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">",
        "##contig=<ID=chr1,length=1000>",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
        "chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT:AD\t0/1:10,10",
        "chr1\t200\t.\tA\tC\t.\tPASS\t.\tGT:AD\t0/1:90,1"
    ), path)
    kept <- filterVariants(path, minAlleleFraction = 0.2)
    expect_equal(BiocGenerics::start(kept), 100L)
})

test_that("filterVariants filters by depth", {
    vcf <- system.file("extdata", "test_truth.vcf", package = "huGSVspliceR")
    skip_if(vcf == "", "test VCF not available")
    td <- tempdir()
    file.copy(vcf, file.path(td, "test.vcf"), overwrite = TRUE)
    res <- filterVariants(
        vcfFile = file.path(td, "test.vcf"),
        depth = 5
    )
    expect_s4_class(res, "CollapsedVCF")
    expect_equal(length(res), 2L)
})

test_that("filterVariants drops sites below the depth threshold", {
    vcf <- system.file("extdata", "test_truth.vcf", package = "huGSVspliceR")
    skip_if(vcf == "", "test VCF not available")
    td <- tempdir()
    file.copy(vcf, file.path(td, "test.vcf"), overwrite = TRUE)
    res <- filterVariants(
        vcfFile = file.path(td, "test.vcf"),
        depth = 100
    )
    expect_equal(length(res), 0L)
})

test_that("filterVariants filters by region", {
    vcf <- system.file("extdata", "test_truth.vcf", package = "huGSVspliceR")
    reg <- system.file("extdata", "test_regions.txt", package = "huGSVspliceR")
    skip_if(vcf == "" || reg == "", "test data not available")
    td <- tempdir()
    file.copy(vcf, file.path(td, "test.vcf"), overwrite = TRUE)
    file.copy(reg, file.path(td, "regions.txt"), overwrite = TRUE)
    res <- filterVariants(
        vcfFile = file.path(td, "test.vcf"),
        regions = file.path(td, "regions.txt")
    )
    expect_s4_class(res, "CollapsedVCF")
})

test_that("filterVariants sets FILTER to PASS", {
    vcf <- system.file("extdata", "test_truth.vcf", package = "huGSVspliceR")
    skip_if(vcf == "", "test VCF not available")
    td <- tempdir()
    file.copy(vcf, file.path(td, "test.vcf"), overwrite = TRUE)
    res <- filterVariants(
        vcfFile = file.path(td, "test.vcf"),
        depth = 1
    )
    filters <- as.character(fixed(res)$FILTER)
    expect_true(all(filters == "PASS" | filters == "."))
})

test_that("filterVariants writes filtered VCF", {
    vcf <- system.file("extdata", "test_truth.vcf", package = "huGSVspliceR")
    skip_if(vcf == "", "test VCF not available")
    td <- tempdir()
    file.copy(vcf, file.path(td, "test.vcf"), overwrite = TRUE)
    filtered <- file.path(td, "test.filtered.vcf")
    res <- filterVariants(
        vcfFile = file.path(td, "test.vcf"),
        depth = 1, file = filtered
    )
    expect_s4_class(res, "CollapsedVCF")
    expect_true(file.exists(filtered))
})
