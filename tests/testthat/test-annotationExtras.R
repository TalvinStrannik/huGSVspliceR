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
    expect_s4_class(res, "GRanges")
    expect_true("transcript_id" %in% names(S4Vectors::mcols(res)))
    expect_equal(sum(names(S4Vectors::mcols(res)) == "transcript_id"), 1L)
    expect_equal(sum(names(S4Vectors::mcols(res)) == "seq_original"), 1L)
    expect_equal(sum(names(S4Vectors::mcols(res)) == "seq_corrected"), 1L)
    expect_s4_class(res$seq_original, "DNAStringSet")
    expect_s4_class(res$seq_corrected, "DNAStringSet")
    expect_false(any(grepl("\\.[0-9]+$", names(S4Vectors::mcols(res)))))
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
    expect_equal(
        substr(as.character(res$seq_corrected), pos - 10L + 1L, pos - 10L + 1L),
        alt
    )
    expect_s4_class(res$seq_corrected, "DNAStringSet")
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
    expect_equal(as.character(res$seq_original), original)
    expect_equal(as.character(res$seq_corrected), expected)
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
    expect_equal(substr(as.character(res$seq_original), 6, 6), ref)
    expect_equal(substr(as.character(res$seq_corrected), 6, 6), alt)
    expect_s4_class(res$seq_corrected, "DNAStringSet")
})

test_that("protein identifiers are joined on the transcript id", {
    anno <- data.frame(
        Ensembl_gene_IDs = c("GENE_HIT", "GENE_ONLY"),
        Ensembl_tx_names = c("TX_REAL", "TX_MISS"),
        SNV_CDS_loc = c(4, 5),
        ref_codon = c("ATG", "CCC"),
        alt_codon = c("AAG", "CGC"),
        protein_id = c("", ""),
        pdb_id = c("", ""),
        uniprot.swissprot_id = c("", ""),
        uniprot.trembl_id = c("", ""),
        stringsAsFactors = FALSE
    )
    pr <- data.frame(
        transcript_id = c("TX_REAL", "GENE_ONLY"),
        gene_id = c("GENE_HIT", "OTHER"),
        protein_id = c("PROT", "BAD"),
        pdb_id = c("1ABC", "9ZZZ"),
        swissprot = c("P12345", "Q00000"),
        trembl = c("A0A000", "B0B000"),
        stringsAsFactors = FALSE
    )
    out <- huGSVspliceR:::.joinProteinIds(anno, pr)
    expect_equal(out$protein_id, c("PROT", ""))
    expect_equal(out$pdb_id, c("1ABC", ""))
    expect_equal(out$uniprot.swissprot_id, c("P12345", ""))
    expect_equal(out$uniprot.trembl_id, c("A0A000", ""))
    expect_equal(out$SNV_CDS_loc, c(4, 5))
    expect_equal(out$ref_codon, c("ATG", "CCC"))
    expect_equal(out$alt_codon, c("AAG", "CGC"))
    expect_equal(out$Ensembl_gene_IDs, c("GENE_HIT", "GENE_ONLY"))
})

test_that("coding annotation columns are selected by name", {
    wanted <- c(
        "VARCODON.names", "REFAA", "VARAA",
        "snv_id", "seqnames", "start", "end", "width", "strand",
        "snv_ref", "snv_alt", "snv_qual",
        "Ensembl_gene_IDs", "Entrez_gene_IDs", "HUGO_gene_symbols",
        "Ensembl_tx_names",
        "SNV_CDS_loc", "ref_codon", "alt_codon",
        "protein_id", "pdb_id",
        "uniprot.swissprot_id", "uniprot.trembl_id"
    )
    frame <- data.frame(
        matrix("x", nrow = 1L, ncol = length(wanted) + 2L),
        stringsAsFactors = FALSE
    )
    colnames(frame) <- c(wanted, "GENEID", "CONSEQUENCE")
    frame <- frame[, rev(seq_len(ncol(frame))), drop = FALSE]
    out <- huGSVspliceR:::.reorderAaColumns(frame)
    expect_equal(colnames(out), wanted)
    expect_equal(ncol(out), 23L)
})

toy_coding_seq <- function() {
    "ATGCCCAAAGGGAAAAAAAAA"
}

toy_coding_txdb <- function(seq = toy_coding_seq(), txName = "TX1") {
    txdbmaker::makeTxDb(
        transcripts = data.frame(
            tx_id = 1L,
            tx_name = txName,
            tx_chrom = "chr1",
            tx_strand = "+",
            tx_start = 1L,
            tx_end = nchar(seq),
            gene_id = "GENE1",
            stringsAsFactors = FALSE
        ),
        splicings = data.frame(
            tx_id = 1L,
            exon_rank = 1L,
            exon_start = 1L,
            exon_end = nchar(seq),
            cds_start = 1L,
            cds_end = nchar(seq),
            stringsAsFactors = FALSE
        ),
        chrominfo = data.frame(
            chrom = "chr1",
            length = nchar(seq),
            is_circular = FALSE,
            genome = "toy",
            stringsAsFactors = FALSE
        )
    )
}

toy_coding_genes <- function() {
    data.frame(
        gene_id = "GENE1",
        ensembl = "ENSG00000000001",
        symbol = "TOY",
        stringsAsFactors = FALSE
    )
}

toy_coding_proteins <- function(txName = "TX1") {
    data.frame(
        transcript_id = txName,
        gene_id = "GENE1",
        protein_id = "PROT1",
        pdb_id = "1ABC",
        swissprot = "P11111",
        trembl = "A0A111",
        stringsAsFactors = FALSE
    )
}

write_coding_vcf <- function(path, seq, alt = "A") {
    writeLines(
        c(
            "##fileformat=VCFv4.2",
            sprintf("##contig=<ID=chr1,length=%s>", nchar(seq)),
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
            paste("chr1", 4L, ".", "C", alt, "10", "PASS", ".", sep = "\t"),
            paste("chr1", 6L, ".", "C", "T", "20", "PASS", ".", sep = "\t")
        ),
        path
    )
}

test_that("predictCodingChanges annotates one nonsynonymous codon", {
    skip_if_not_installed("txdbmaker")
    seq <- toy_coding_seq()
    td <- tempfile("aa-")
    dir.create(td)
    write_coding_vcf(file.path(td, "coding.vcf"), seq)
    out <- predictCodingChanges(
        vcfFile = file.path(td, "coding.vcf"),
        proteins = toy_coding_proteins(),
        OrgDb = toy_coding_genes(),
        TxDb = toy_coding_txdb(seq),
        genome = Biostrings::DNAStringSet(c(chr1 = seq))
    )
    expect_equal(colnames(out), huGSVspliceR:::.aaResultColumns())
    expect_equal(nrow(out), 1L)
    expect_equal(out$start, 4L)
    expect_equal(out$REFAA, "P")
    expect_equal(out$VARAA, "T")
    expect_equal(out$ref_codon, "CCC")
    expect_equal(out$alt_codon, "ACC")
    expect_equal(out$snv_ref, "C")
    expect_equal(out$snv_alt, "A")
    expect_equal(out$snv_qual, 10)
    expect_equal(out$Ensembl_gene_IDs, "ENSG00000000001")
    expect_equal(out$Entrez_gene_IDs, "GENE1")
    expect_equal(out$HUGO_gene_symbols, "TOY")
    expect_equal(out$Ensembl_tx_names, "TX1")
    expect_equal(out$protein_id, "PROT1")
    expect_equal(out$pdb_id, "1ABC")
    expect_equal(out$uniprot.swissprot_id, "P11111")
    expect_equal(out$uniprot.trembl_id, "A0A111")
})

test_that("a long transcript id is matched in full", {
    skip_if_not_installed("txdbmaker")
    seq <- toy_coding_seq()
    tx <- "ENST00000456328.2"
    td <- tempfile("aa-long-")
    dir.create(td)
    write_coding_vcf(file.path(td, "coding.vcf"), seq)
    out <- predictCodingChanges(
        vcfFile = file.path(td, "coding.vcf"),
        proteins = toy_coding_proteins(tx),
        OrgDb = toy_coding_genes(),
        TxDb = toy_coding_txdb(seq, tx),
        genome = Biostrings::DNAStringSet(c(chr1 = seq))
    )
    expect_equal(out$Ensembl_tx_names, tx)
    expect_equal(out$protein_id, "PROT1")
})

test_that("predictCodingChanges rejects a gene table with the wrong columns", {
    seq <- toy_coding_seq()
    td <- tempfile("aa-")
    dir.create(td)
    write_coding_vcf(file.path(td, "coding.vcf"), seq)
    expect_error(
        predictCodingChanges(
            vcfFile = file.path(td, "coding.vcf"),
            proteins = toy_coding_proteins(),
            OrgDb = data.frame(gene_id = "GENE1", symbol = "TOY"),
            TxDb = "not-a-txdb",
            genome = Biostrings::DNAStringSet(c(chr1 = seq))
        ),
        "gene_id, ensembl, symbol"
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
            proteins = file.path(td, "proteins.txt"),
            genome = Biostrings::DNAStringSet(c(chr1 = "ATGC"))
        ),
        "org.Hs.eg.db"
    )
})
