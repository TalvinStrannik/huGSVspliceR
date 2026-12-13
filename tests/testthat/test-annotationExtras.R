test_that("summarizeSnvEffects reports a negative delta for a weakened donor", {
    skip_if_not_installed("VarCon")
    genome <- Biostrings::DNAStringSet(c(
        chr1 = paste(rep("A", 30), collapse = "")
    ))
    Biostrings::subseq(genome, start = 10, width = 9) <- "CAGGTAAGT"
    vcf <- exportSnvsToVcf(makeSiteTable(data.frame(
        position = "chr1:12",
        reference = "G",
        A = 0L, C = 8L, G = 2L, T = 0L,
        entropy = 0.01,
        stringsAsFactors = FALSE
    )), score = "entropy", phred = FALSE)
    effect <- summarizeSnvEffects(
        vcf, GenomicRanges::GRanges("chr1:10-18:+"), genome
    )
    expect_equal(S4Vectors::mcols(effect)$score_ref, 10.86)
    expect_lt(S4Vectors::mcols(effect)$delta, 0)
})

test_that("mixed splice-site widths report the length error", {
    donors <- Biostrings::DNAStringSet(c(
        donor = "CAGGTAAGT",
        short = "CAGGTAAG"
    ))
    expect_error(
        scoreSpliceSites(sequences = donors, siteType = 5),
        "Donor splice site sequences must be 9"
    )
    acceptors <- Biostrings::DNAStringSet(c(
        long = paste(rep("A", 23), collapse = ""),
        short = paste(rep("A", 9), collapse = "")
    ))
    expect_error(
        scoreSpliceSites(sequences = acceptors, siteType = 3),
        "Acceptor splice site sequences must be 23"
    )
})

test_that("scoreSpliceSites labels an unnamed DNAStringSet", {
    skip_if_not_installed("VarCon")
    unnamed <- Biostrings::DNAStringSet("CAGGTAAGT")
    expect_null(names(unnamed))
    scored <- scoreSpliceSites(unnamed, siteType = 5)
    named <- scoreSpliceSites(
        Biostrings::DNAStringSet(c(donor = "CAGGTAAGT")),
        siteType = 5
    )
    expect_equal(scored$ss_id, "1")
    expect_equal(scored$ss_seq, "CAGGTAAGT")
    expect_equal(scored$max.ent_score, named$max.ent_score)
    expect_equal(scored$max.ent_score, 10.86)
})

test_that("scoreSpliceSites scores a canonical donor site", {
    skip_if_not_installed("VarCon")
    sites <- Biostrings::DNAStringSet(c(donor = "CAGGTAAGT"))
    scores <- scoreSpliceSites(sequences = sites, siteType = 5)
    expect_equal(scores$ss_seq, "CAGGTAAGT")
    expect_equal(scores$max.ent_score, 10.86)
})

test_that("extractSpliceSiteSequences returns the hg38 bases", {
    skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg38")
    seqs <- extractSpliceSiteSequences(
        spliceSites = GenomicRanges::GRanges("chr1:100000-100008:+")
    )
    expect_s4_class(seqs, "DNAStringSet")
    expect_equal(unname(as.character(seqs)), "CACTAAGCA")
})

write_splice_vcf <- function(path, pos, ref, alt) {
    writeLines(
        c(
            "##fileformat=VCFv4.2",
            "##contig=<ID=chr1,length=1000>",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
            paste("chr1", pos, ".", ref, alt, "10", "PASS", ".", sep = "\t")
        ),
        path
    )
}

toy_splice_genome <- function() {
    Biostrings::DNAStringSet(setNames(
        paste(rep("ACGT", 30), collapse = ""),
        "chr1"
    ))
}

test_that("applySnvsToSpliceSites keeps sequence columns once", {
    genome <- toy_splice_genome()
    exons <- GenomicRanges::GRanges(
        c("chr1:10-30:+", "chr1:50-70:+"),
        type = "exon",
        transcript_id = "TX1"
    )
    donor <- extractSpliceSitesFromGtf(exons)$fiveSSs[1]
    pos <- BiocGenerics::start(donor)
    ref <- as.character(Biostrings::subseq(
        genome[["chr1"]], start = pos, width = 1L
    ))
    alt <- setdiff(c("A", "C", "G", "T"), ref)[1]
    td <- tempfile("donor-")
    dir.create(td)
    write_splice_vcf(file.path(td, "splice.vcf"), pos, ref, alt)
    res <- applySnvsToSpliceSites(
        spliceSites = donor,
        vcfFile = file.path(td, "splice.vcf"),
        genome = genome
    )
    expect_true("transcript_id" %in% names(res$annotation))
    expect_equal(sum(names(res$annotation) == "transcript_id"), 1L)
    expect_equal(sum(names(res$annotation) == "seq_original"), 1L)
    expect_equal(sum(names(res$annotation) == "seq_corrected"), 1L)
    expect_false(any(grepl("\\.[0-9]+$", names(res$annotation))))
})

test_that("applySnvsToSpliceSites accepts a GRanges with no metadata", {
    genome <- toy_splice_genome()
    site <- GenomicRanges::GRanges("chr1:10-18:+")
    pos <- 12L
    ref <- as.character(Biostrings::subseq(
        genome[["chr1"]], start = pos, width = 1L
    ))
    alt <- setdiff(c("A", "C", "G", "T"), ref)[1]
    td <- tempfile("bare-")
    dir.create(td)
    write_splice_vcf(file.path(td, "splice.vcf"), pos, ref, alt)
    res <- applySnvsToSpliceSites(
        spliceSites = site,
        vcfFile = file.path(td, "splice.vcf"),
        genome = genome
    )
    expect_equal(substr(res$annotation$seq_corrected, pos - 10L + 1L, pos - 10L + 1L), alt)
    expect_equal(unname(as.character(res$sequences)), res$annotation$seq_corrected)
})

test_that("a minus-strand substitution is reverse-complemented around the edit", {
    genome <- toy_splice_genome()
    site <- GenomicRanges::GRanges("chr1:10-18:-")
    pos <- 12L
    genomic <- as.character(Biostrings::subseq(
        genome[["chr1"]], start = 10L, width = 9L
    ))
    ref <- substr(genomic, pos - 10L + 1L, pos - 10L + 1L)
    alt <- setdiff(c("A", "C", "G", "T"), ref)[1]
    td <- tempfile("minus-")
    dir.create(td)
    write_splice_vcf(file.path(td, "splice.vcf"), pos, ref, alt)
    res <- applySnvsToSpliceSites(
        spliceSites = site,
        vcfFile = file.path(td, "splice.vcf"),
        genome = genome
    )
    original <- as.character(Biostrings::reverseComplement(
        Biostrings::DNAString(genomic)
    ))
    edited <- genomic
    substr(edited, pos - 10L + 1L, pos - 10L + 1L) <- alt
    expected <- as.character(Biostrings::reverseComplement(
        Biostrings::DNAString(edited)
    ))
    expect_equal(res$annotation$seq_original, original)
    expect_equal(res$annotation$seq_corrected, expected)
    expect_equal(unname(as.character(res$sequences)), expected)
})

test_that("introduceSNVtoSSs substitutes the alternate base", {
    skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg38")
    genome <- getExportedValue(
        "BSgenome.Hsapiens.UCSC.hg38",
        "BSgenome.Hsapiens.UCSC.hg38"
    )
    pos <- 100000L
    ref <- as.character(BSgenome::getSeq(
        genome,
        GenomicRanges::GRanges("chr1", IRanges::IRanges(pos, pos))
    ))
    alt <- setdiff(c("A", "C", "G", "T"), ref)[1]
    td <- tempfile("splice-")
    dir.create(td)
    writeLines(
        c(
            "##fileformat=VCFv4.2",
            "##contig=<ID=chr1,length=248956422>",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
            paste("chr1", pos, ".", ref, alt, "10", "PASS", ".", sep = "\t")
        ),
        file.path(td, "splice.vcf")
    )
    res <- applySnvsToSpliceSites(
        spliceSites = GenomicRanges::GRanges(
            "chr1:99995-100010:+",
            ss_id = "ss1",
            gene_id = "GENE1",
            transcript_id = "TX1"
        ),
        vcfFile = file.path(td, "splice.vcf")
    )
    expect_equal(substr(res$annotation$seq_original, 6, 6), ref)
    expect_equal(substr(res$annotation$seq_corrected, 6, 6), alt)
    expect_equal(
        unname(as.character(res$sequences)),
        res$annotation$seq_corrected
    )
})

test_that("predictCodingChanges stops when the OrgDb package is missing", {
    skip_if(requireNamespace("org.Hs.eg.db", quietly = TRUE))
    td <- tempfile("aa-")
    dir.create(td)
    writeLines(
        c(
            "##fileformat=VCFv4.2",
            "##contig=<ID=chr1,length=1000>",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
            paste("chr1", 100, ".", "A", "G", "10", "PASS", ".", sep = "\t")
        ),
        file.path(td, "coding.vcf")
    )
    write.table(
        data.frame(
            transcript_id = "TX",
            gene_id = "GENE",
            protein_id = "PROT",
            pdb_id = NA_character_,
            swissprot = NA_character_,
            trembl = NA_character_
        ),
        file = file.path(td, "proteins.txt"),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )
    expect_error(
        predictCodingChanges(
            vcfFile = file.path(td, "coding.vcf"),
            proteins = file.path(td, "proteins.txt")
        ),
        "org.Hs.eg.db"
    )
})
