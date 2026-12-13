

#' Extract splice-site sequences from a reference genome
#'
#' Read the reference bases that cover each donor or acceptor range.
#'
#' @details
#' \code{spliceSites} is a \code{GRanges} or the path of a tab-delimited
#' file. The columns are \code{seqnames}, \code{start}, \code{end} and
#' \code{strand}. Extra columns are kept. Pass \code{fiveSSs} or
#' \code{threeSSs} from \code{extractSpliceSitesFromJunctions} or
#' \code{extractSpliceSitesFromGtf}.
#' Sequence names have the form \code{chr:start-end_str+}.
#'
#' @param spliceSites A \code{GRanges}, or the path of a tab-delimited file
#'     with columns \code{seqnames}, \code{start}, \code{end} and
#'     \code{strand}
#' @param genome A BSgenome, a DNAStringSet, or the name of a BSgenome
#'     package. Default value is \code{BSgenome.Hsapiens.UCSC.hg38}
#' @return A \code{DNAStringSet} of the splice-site sequences
#' @examples
#' if (requireNamespace("BSgenome.Hsapiens.UCSC.hg38", quietly = TRUE)) {
#'     coords <- GenomicRanges::GRanges("chr1:100000-100008:+")
#'     extractSpliceSiteSequences(spliceSites = coords)
#' }
#' @export
#' @importFrom BSgenome getSeq
#' @importFrom GenomicRanges makeGRangesFromDataFrame seqnames start
#'     end strand
#' @importFrom methods is
extractSpliceSiteSequences <- function(spliceSites,
    genome = "BSgenome.Hsapiens.UCSC.hg38") {
    ### Loading of the genomic coordinates of splice sites.
    coordsSSs <- .loadSpliceSiteCoords(spliceSites)
    genome_obj <- .resolveGenome(genome)
    seqSSs <- .sequenceFromGenome(genome_obj, coordsSSs)
    names(x = seqSSs) <- .spliceSiteSeqNames(coordsSSs)
    ### Returning the final object.
    return(seqSSs)
}

#' Load splice-site coordinates
#'
#' A \code{GRanges} is returned unchanged. A path is read as a
#' tab-delimited table.
#'
#' @param x A \code{GRanges} or a file path
#' @return A \code{GRanges}
#' @keywords internal
#' @noRd
.loadSpliceSiteCoords <- function(x) {
    if (is.object(x = x)) {
        return(x)
    }
    frt <- tools::file_ext(x = x)
    if (!frt %in% "txt") {
        stop("Invalid file format")
    }
    coordsSSs <- utils::read.table(
        file = x,
        sep = "\t",
        header = TRUE,
        quote = "\"",
        as.is = TRUE
    )
    makeGRangesFromDataFrame(
        df = coordsSSs,
        keep.extra.columns = TRUE
    )
}

#' Build splice-site sequence names
#'
#' Names have the form \code{chr:start-end_str+}.
#'
#' @param coordsSSs A \code{GRanges} of splice sites
#' @return A character vector
#' @keywords internal
#' @noRd
.spliceSiteSeqNames <- function(coordsSSs) {
    paste(
        paste(seqnames(x = coordsSSs),
            paste(start(x = coordsSSs),
                end(x = coordsSSs),
                sep = "-"
            ),
            sep = ":"
        ),
        strand(x = coordsSSs),
        sep = "_str"
    )
}

#' Extract splice sites from exon-exon junctions
#'
#' Turn each junction into a donor window and an acceptor window.
#'
#' @details
#' \code{start} is the last nucleotide of the upstream exon.
#' \code{end} is the first nucleotide of the downstream exon.
#' The donor window is 9 bp and the acceptor window is 23 bp, the widths
#' \code{scoreSpliceSites} expects. The window is placed on the exon
#' boundary and flipped for the minus strand.
#' Columns after \code{strand} are sample counts. A junction is kept when
#' at least one sample reaches \code{minReads}. A table with no count
#' columns is not filtered.
#'
#' @param junctions A data.frame or the path of a tab-delimited file.
#'     Columns are \code{eej_id}, \code{gene_id}, \code{seqnames},
#'     \code{start}, \code{end} and \code{strand}. Further columns are
#'     sample counts of reads that span the junction
#' @param minReads Minimum count in at least one sample column.
#'     \code{NULL} skips the filter. Default value is 5
#' @return A list with \code{fiveSSs} and \code{threeSSs}, each a
#'     \code{GRanges}
#' @examples
#' ex <- system.file("extdata", package = "huGSVspliceR")
#' extractSpliceSitesFromJunctions(junctions = file.path(ex, "test_eejs.txt"))
#' @export
#' @importFrom GenomicRanges makeGRangesFromDataFrame start end strand
#'     start<- end<-
#' @importFrom methods is
extractSpliceSitesFromJunctions <- function(junctions, minReads = 5) {
    ### A data.frame is already the junction table.
    if (is.data.frame(junctions)) {
        EEJs <- .filterJunctionsByMinReads(junctions, minReads)
        rownames(x = EEJs) <- NULL
        EEJs <- makeGRangesFromDataFrame(
            df = EEJs,
            keep.extra.columns = TRUE
        )
        return(.eejToSpliceSites(EEJs))
    }
    ### Retrieving and validation of the file extension.
    frt <- tools::file_ext(x = junctions)
    if (!frt %in% "txt") {
        stop("Invalid file format")
    }
    ### Loading of exon-exon junctions as an object of class GRanges.
    EEJs <- utils::read.table(
        file = junctions,
        sep = "\t",
        header = TRUE,
        quote = "\"",
        as.is = TRUE
    )
    EEJs <- .filterJunctionsByMinReads(EEJs, minReads)
    rownames(x = EEJs) <- NULL
    EEJs <- makeGRangesFromDataFrame(
        df = EEJs,
        keep.extra.columns = TRUE
    )
    ### Converting of genomic coordinates of exon-exon junctions
    #   in genomic coordinates of splice sites.
    .eejToSpliceSites(EEJs)
}

#' Keep junctions that reach minReads in at least one sample
#'
#' Columns after \code{strand} are sample counts. One count column is
#' kept as a matrix so the row sum has two dimensions. A table with no
#' count column is returned unchanged.
#'
#' @param EEJs Junction data.frame
#' @param minReads Minimum count, or \code{NULL} to skip the filter
#' @return The filtered data.frame
#' @keywords internal
#' @noRd
.filterJunctionsByMinReads <- function(EEJs, minReads) {
    if (is.null(minReads)) {
        return(EEJs)
    }
    strandCol <- match("strand", names(EEJs))
    if (is.na(strandCol) || strandCol >= ncol(EEJs)) {
        return(EEJs)
    }
    counts <- as.matrix(
        EEJs[, seq.int(strandCol + 1L, ncol(EEJs)), drop = FALSE]
    )
    mode(counts) <- "numeric"
    keep <- rowSums(counts >= minReads, na.rm = TRUE) >= 1
    EEJs[keep, , drop = FALSE]
}

#' Convert junction ranges to donor and acceptor windows
#'
#' A donor window is 9 bp and an acceptor window is 23 bp. The window is
#' placed on the exon boundary and flipped for the minus strand.
#'
#' @param EEJs A \code{GRanges} of exon-exon junctions
#' @return A list with \code{fiveSSs} and \code{threeSSs}
#' @keywords internal
#' @noRd
.eejToSpliceSites <- function(EEJs) {
    fiveSSs <- EEJs
    start(x = fiveSSs[strand(x = fiveSSs) == "+", ]) <-
        start(x = fiveSSs[strand(x = fiveSSs) == "+", ]) - 2
    end(x = fiveSSs[strand(x = fiveSSs) == "+", ]) <-
        start(x = fiveSSs[strand(x = fiveSSs) == "+", ]) + 8
    start(x = fiveSSs[strand(x = fiveSSs) == "-", ]) <-
        end(x = fiveSSs[strand(x = fiveSSs) == "-", ]) - 6
    end(x = fiveSSs[strand(x = fiveSSs) == "-", ]) <-
        start(x = fiveSSs[strand(x = fiveSSs) == "-", ]) + 8
    threeSSs <- EEJs
    start(x = threeSSs[strand(x = threeSSs) == "+", ]) <-
        end(x = threeSSs[strand(x = threeSSs) == "+", ]) - 20
    end(x = threeSSs[strand(x = threeSSs) == "+", ]) <-
        start(x = threeSSs[strand(x = threeSSs) == "+", ]) + 22
    start(x = threeSSs[strand(x = threeSSs) == "-", ]) <-
        start(x = threeSSs[strand(x = threeSSs) == "-", ]) - 2
    end(x = threeSSs[strand(x = threeSSs) == "-", ]) <-
        start(x = threeSSs[strand(x = threeSSs) == "-", ]) + 22
    list(fiveSSs = fiveSSs, threeSSs = threeSSs)
}


#' Extract splice sites from a GTF or GFF file
#'
#' Turn exon annotations into donor and acceptor ranges.
#'
#' @details
#' Exons are grouped by \code{transcript_id}, or by \code{Name} when that
#' column is missing. The gaps between those exons become the junctions.
#' Donor ranges are 9 bp and acceptor ranges are 23 bp.
#' Chromosome names are written in UCSC style. Only chromosomes 1-22, X,
#' Y and M are kept. \code{chrMT} is renamed to \code{chrM}.
#'
#' @param exons A \code{GRanges} of exons, or the path of a GTF, GFF3 or
#'     gzipped annotation file. Exon rows need a \code{transcript_id}
#' @return A list with \code{fiveSSs} and \code{threeSSs}, each a
#'     \code{GRanges}. Both ranges are sorted
#' @examples
#' ex <- system.file("extdata", package = "huGSVspliceR")
#' extractSpliceSitesFromGtf(exons = file.path(ex, "test_annotation.gtf"))
#' @export
#' @importFrom rtracklayer import
#' @importFrom GenomicRanges makeGRangesListFromDataFrame
#'     makeGRangesFromDataFrame
#' @importFrom GenomicRanges start end strand start<- end<-
#'     elementMetadata
#' @importFrom IRanges setdiff
#' @importFrom S4Vectors colnames
#' @importFrom methods as
extractSpliceSitesFromGtf <- function(exons) {
    ### A GRanges of exons is already the annotation.
    if (inherits(exons, "GRanges")) {
        EEJs <- .normalizeGtfExons(exons)
        SSs <- .eejToSpliceSites(EEJs)
        return(list(
            fiveSSs = sort(x = SSs$fiveSSs),
            threeSSs = sort(x = SSs$threeSSs)
        ))
    }
    ### Retrieving and validation of the file extension.
    frt <- tools::file_ext(x = exons)
    if (!frt %in% c("gtf", "gff3", "gz")) {
        stop("Invalid file format")
    }
    ### Loading of exon-exon junctions as an object of class GRanges.
    EEJs <- import(con = exons)
    EEJs <- .normalizeGtfExons(EEJs)
    ### Converting of genomic coordinates of exon-exon junctions
    #   in genomic coordinates of splice sites.
    SSs <- .eejToSpliceSites(EEJs)
    list(
        fiveSSs = sort(x = SSs$fiveSSs),
        threeSSs = sort(x = SSs$threeSSs)
    )
}

#' Turn exon rows into junction ranges
#'
#' Exons are grouped by transcript, and the gaps between them become
#' junctions. Chromosome names are written in UCSC style and restricted
#' to chromosomes 1-22, X, Y and M.
#'
#' @param EEJs A \code{GRanges} imported from GTF or GFF
#' @return A \code{GRanges} of junctions
#' @keywords internal
#' @noRd
.normalizeGtfExons <- function(EEJs) {
    EEJs <- EEJs[gsub(
        pattern = ".+exon",
        replacement = "exon",
        x = EEJs$type
    ) == "exon", ]
    if ("transcript_id" %in%
        colnames(x = elementMetadata(x = EEJs)) == "TRUE") {
        splitField <- "transcript_id"
    } else {
        splitField <- "Name"
    }
    EEJs <- makeGRangesListFromDataFrame(
        df = as.data.frame(x = EEJs),
        split.field = splitField,
        keep.extra.columns = FALSE
    )
    EEJs <- unlist(x = setdiff(x = range(x = EEJs), EEJs))
    start(x = EEJs) <- start(x = EEJs) - 1
    end(x = EEJs) <- end(x = EEJs) + 1
    EEJs$transcript_id <- names(x = EEJs)
    names(x = EEJs) <- NULL
    EEJs <- as.data.frame(EEJs, stringsAsFactors = FALSE)
    EEJs$seqnames <- as.character(x = EEJs$seqnames)
    bare <- !startsWith(EEJs$seqnames, "chr")
    EEJs$seqnames[bare] <- paste0("chr", EEJs$seqnames[bare])
    EEJs$seqnames[EEJs$seqnames == "chrMT"] <- "chrM"
    EEJs <- EEJs[
        EEJs$seqnames %in%
            c(paste0("chr", c(seq_len(22), "X", "Y", "M"))),
    ]
    EEJs$strand <- as.character(x = EEJs$strand)
    EEJs <- EEJs[!duplicated(x = EEJs), ]
    rownames(x = EEJs) <- NULL
    makeGRangesFromDataFrame(df = EEJs, keep.extra.columns = TRUE)
}


#' Predict amino-acid changes for coding SNVs
#'
#' Annotate nonsynonymous substitutions with gene, transcript and protein
#' identifiers.
#'
#' @details
#' \code{VariantAnnotation::predictCoding} places each SNV on the coding
#' sequence. Only rows with consequence \code{nonsynonymous} are kept.
#' Gene symbols and Ensembl gene identifiers come from \code{OrgDb}.
#' Transcript names come from \code{TxDb}.
#' Protein, PDB and UniProt identifiers are copied from columns 3 to 6 of
#' \code{proteins} where \code{Ensembl_tx_names} matches the first column.
#' The codon columns are not part of that match.
#' Multi-allelic records are expanded to one row per ALT allele.
#'
#' @param vcfFile A \code{VCF} object or the path of a VCF file
#' @param proteins A data.frame or the path of a tab-delimited table.
#'     The first column is the transcript identifier used for the join.
#'     Columns 3 to 6 are the protein identifier, the PDB identifier and
#'     the two UniProt identifiers
#' @param OrgDb Name of an OrgDb package. Default value is
#'     \code{org.Hs.eg.db}
#' @param TxDb Name of a TxDb package. Default value is
#'     \code{TxDb.Hsapiens.UCSC.hg38.knownGene}
#' @param genome Name of a BSgenome package. Default value is
#'     \code{BSgenome.Hsapiens.UCSC.hg38}
#' @return A data.frame of nonsynonymous substitutions. Columns include
#'     the SNV, the reference and alternate codon and amino acid, and the
#'     gene, transcript and protein identifiers
#' @examples
#' ready <- all(vapply(
#'     c(
#'         "BSgenome.Hsapiens.UCSC.hg38",
#'         "org.Hs.eg.db",
#'         "TxDb.Hsapiens.UCSC.hg38.knownGene"
#'     ),
#'     requireNamespace,
#'     logical(1),
#'     quietly = TRUE
#' ))
#' if (ready) {
#'     txdb <- getExportedValue(
#'         "TxDb.Hsapiens.UCSC.hg38.knownGene",
#'         "TxDb.Hsapiens.UCSC.hg38.knownGene"
#'     )
#'     genome <- getExportedValue(
#'         "BSgenome.Hsapiens.UCSC.hg38",
#'         "BSgenome.Hsapiens.UCSC.hg38"
#'     )
#'     cds <- GenomicFeatures::cdsBy(txdb, by = "tx")
#'     ok <- vapply(cds, function(gr) {
#'         as.character(BiocGenerics::strand(gr)[1]) == "+" &&
#'             sum(IRanges::width(gr)) >= 3
#'     }, logical(1))
#'     gr <- cds[[which(ok)[1]]]
#'     pos <- BiocGenerics::start(gr)[1]
#'     chr <- as.character(GenomicRanges::seqnames(gr)[1])
#'     chrLen <- unname(Seqinfo::seqlengths(genome)[chr])
#'     ref <- as.character(BSgenome::getSeq(
#'         genome,
#'         GenomicRanges::GRanges(chr, IRanges::IRanges(pos, pos))
#'     ))
#'     alt <- paste(setdiff(c("A", "C", "G", "T"), ref), collapse = ",")
#'     workDir <- tempdir()
#'     writeLines(
#'         c(
#'             "##fileformat=VCFv4.2",
#'             sprintf("##contig=<ID=%s,length=%s>", chr, chrLen),
#'             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
#'             paste(chr, pos, ".", ref, alt, "10", "PASS", ".", sep = "\t")
#'         ),
#'         file.path(workDir, "coding.vcf")
#'     )
#'     write.table(
#'         data.frame(
#'             transcript_id = "TX",
#'             gene_id = "GENE",
#'             protein_id = "PROT",
#'             pdb_id = NA_character_,
#'             swissprot = NA_character_,
#'             trembl = NA_character_
#'         ),
#'         file = file.path(workDir, "proteins.txt"),
#'         sep = "\t",
#'         quote = FALSE,
#'         row.names = FALSE
#'     )
#'     predictCodingChanges(
#'         vcfFile = file.path(workDir, "coding.vcf"),
#'         proteins = file.path(workDir, "proteins.txt")
#'     )
#' }
#' @export
#' @importFrom VariantAnnotation readVcf alt alt<- predictCoding
#' @importFrom SummarizedExperiment rowRanges
#' @importFrom Biostrings DNAStringSetList
#' @importFrom GenomicRanges start seqnames
#' @importFrom BiocGenerics "%in%" match
#' @importFrom AnnotationDbi mapIds
predictCodingChanges <- function(
    vcfFile,
    proteins,
    OrgDb = "org.Hs.eg.db",
    TxDb = "TxDb.Hsapiens.UCSC.hg38.knownGene",
    genome = "BSgenome.Hsapiens.UCSC.hg38"
) {
    ### Checking of required packages.
    models <- .loadPreTrainedModels(OrgDb, TxDb, genome)
    ### A VCF object is expanded in memory. A path is read from disk.
    if (inherits(vcfFile, "VCF")) {
        vcf <- .expandCodingVcf(vcfFile)
    } else {
        vcf <- .expandCodingVcf(readVcf(file = vcfFile))
    }
    ### A data.frame is the protein table. A path is read from disk.
    if (is.data.frame(proteins)) {
        pr <- proteins
        rownames(pr) <- pr[, 1]
    } else {
        pr <- .loadProteinAnnotations(proteins)
    }
    ### Prediction of amino acid coding changes.
    AAs <- predictCoding(
        query = vcf,
        subject = models$txDb,
        seqSource = models$genome
    )
    AAs <- AAs[AAs$CONSEQUENCE == "nonsynonymous", ]
    ### Annotation.
    .buildAaAnnotationFrame(AAs, models$txDb, models$orgDb, pr)
}

#' Read a VCF and expand multi-allelic ALT alleles
#'
#' @param path Path of a VCF file
#' @return A \code{CollapsedVCF} with one record per ALT allele
#' @keywords internal
#' @noRd
.loadCodingVcf <- function(path) {
    .expandCodingVcf(readVcf(file = path))
}

#' Expand a coding VCF to one record per ALT allele
#'
#' @param vcf A VCF object
#' @return The expanded VCF
#' @keywords internal
#' @noRd
.expandCodingVcf <- function(vcf) {
    ALT <- as.character(x = unlist(x = rowRanges(x = vcf)$ALT))
    vcf <- vcf[
        rep(
            x = seq_along(vcf),
            times = lengths(x = rowRanges(x = vcf)$ALT)
        ),
    ]
    alt(x = vcf) <- DNAStringSetList(strsplit(x = ALT, split = ""))
    vcf
}

#' Read a protein-identifier table
#'
#' The first column becomes the row names.
#'
#' @param proteins Path of a tab-delimited table
#' @return A data.frame
#' @keywords internal
#' @noRd
.loadProteinAnnotations <- function(proteins) {
    pr <- utils::read.table(
        file = proteins,
        sep = "\t",
        header = TRUE,
        quote = "\"",
        as.is = TRUE
    )
    rownames(x = pr) <- pr[, 1]
    pr
}

#' Load OrgDb, TxDb and BSgenome packages
#'
#' @param OrgDb Name of an OrgDb package
#' @param TxDb Name of a TxDb package
#' @param genome Name of a BSgenome package
#' @return A list with \code{txDb}, \code{orgDb} and \code{genome}
#' @keywords internal
#' @noRd
.loadPreTrainedModels <- function(OrgDb, TxDb, genome) {
    for (pkg in c(genome, OrgDb, TxDb)) {
        if (!requireNamespace(pkg, quietly = TRUE)) {
            stop(
                "Package '", pkg, "' is required but not installed. ",
                "Install it with BiocManager::install('", pkg, "')."
            )
        }
    }
    list(
        txDb = get(x = TxDb, envir = asNamespace(TxDb)),
        orgDb = get(x = OrgDb, envir = asNamespace(OrgDb)),
        genome = get(x = genome, envir = asNamespace(genome))
    )
}

#' Assemble the amino-acid annotation table
#'
#' Identifier, codon and amino-acid columns are added, then protein
#' identifiers are copied from \code{pr} where the transcript matches.
#'
#' @param AAs Result of \code{predictCoding}
#' @param txDb A TxDb object
#' @param orgDb An OrgDb object
#' @param pr Protein-identifier table
#' @return A data.frame
#' @keywords internal
#' @noRd
.buildAaAnnotationFrame <- function(AAs, txDb, orgDb, pr) {
    AAs <- .addAaIdentifierColumns(AAs, txDb, orgDb)
    AAs <- .addAaCodonColumns(AAs)
    AAs <- .reorderAaColumns(AAs)
    AAs$seqnames <- as.character(x = AAs$seqnames)
    AAs$strand <- as.character(x = AAs$strand)
    .joinProteinIds(AAs, pr)
}

#' Copy protein identifiers onto matching transcripts
#'
#' The first column of \code{pr} is the transcript id. Columns 3 to 6 are
#' written into \code{protein_id}, \code{pdb_id},
#' \code{uniprot.swissprot_id} and \code{uniprot.trembl_id}
#'
#' @param AAs Annotation data.frame
#' @param pr Protein-identifier table
#' @return \code{AAs} with protein columns filled where the transcript matches
#' @keywords internal
#' @noRd
.joinProteinIds <- function(AAs, pr) {
    dest <- c(
        "protein_id", "pdb_id",
        "uniprot.swissprot_id", "uniprot.trembl_id"
    )
    if (ncol(pr) < 6L) {
        stop(
            "proteins needs a transcript id in column 1 and ",
            "protein identifiers in columns 3 to 6"
        )
    }
    hit <- match(
        as.character(AAs$Ensembl_tx_names),
        as.character(pr[[1L]])
    )
    ok <- !is.na(hit)
    if (!any(ok)) {
        return(AAs)
    }
    for (i in seq_along(dest)) {
        vals <- as.character(AAs[[dest[[i]]]])
        vals[ok] <- as.character(pr[[i + 2L]][hit[ok]])
        AAs[[dest[[i]]]] <- vals
    }
    AAs
}

#' Add SNV and gene-identifier columns
#'
#' Ensembl, Entrez and HUGO identifiers are looked up with \code{mapIds}.
#'
#' @param AAs Result of \code{predictCoding}
#' @param txDb A TxDb object
#' @param orgDb An OrgDb object
#' @return The same object with the identifier columns added
#' @keywords internal
#' @noRd
.addAaIdentifierColumns <- function(AAs, txDb, orgDb) {
    AAs$snv_id <- names(x = AAs)
    AAs$snv_ref <- as.character(x = AAs$REF)
    AAs$snv_alt <- as.character(x = unlist(x = AAs$ALT))
    AAs$snv_qual <- AAs$QUAL
    AAs$Ensembl_gene_IDs <- mapIds(
        x = orgDb,
        keys = AAs$GENEID,
        column = "ENSEMBL",
        keytype = "ENTREZID",
        multiVals = "first"
    )
    AAs$Entrez_gene_IDs <- AAs$GENEID
    AAs$HUGO_gene_symbols <- mapIds(
        x = orgDb,
        keys = AAs$GENEID,
        column = "SYMBOL",
        keytype = "ENTREZID",
        multiVals = "first"
    )
    AAs$Ensembl_tx_names <- mapIds(
        x = txDb,
        keys = AAs$TXID,
        column = "TXNAME",
        keytype = "TXID",
        multiVals = "first"
    )
    AAs$Ensembl_tx_names <- substr(
        x = AAs$Ensembl_tx_names,
        start = 1,
        stop = 15
    )
    AAs
}

#' Add codon and amino-acid columns
#'
#' Protein, PDB and UniProt columns are left empty for the later join.
#'
#' @param AAs Annotation object with the identifier columns already added
#' @return The same object with the codon and amino-acid columns added
#' @keywords internal
#' @noRd
.addAaCodonColumns <- function(AAs) {
    AAs$SNV_CDS_loc <- start(x = AAs$CDSLOC)
    AAs$ref_codon <- as.vector(x = as.character(x = AAs$REFCODON))
    AAs$alt_codon <- as.vector(x = as.character(x = AAs$VARCODON))
    AAs$protein_id <- ""
    AAs$pdb_id <- ""
    AAs$uniprot.swissprot_id <- ""
    AAs$uniprot.trembl_id <- ""
    AAs$SNV_prot_loc <- as.vector(x = unlist(x = AAs$PROTEINLOC))
    AAs$ref_aa <- as.vector(x = as.character(x = AAs$REFAA))
    AAs$alt_aa <- as.vector(x = as.character(x = AAs$VARAA))
    AAs
}

#' Columns returned by predictCodingChanges
#'
#' @return Column names in result order
#' @keywords internal
#' @noRd
.aaResultColumns <- function() {
    c(
        "VARCODON.names", "REFAA", "VARAA",
        "snv_id", "seqnames", "start", "end", "width", "strand",
        "snv_ref", "snv_alt", "snv_qual",
        "Ensembl_gene_IDs", "Entrez_gene_IDs", "HUGO_gene_symbols",
        "Ensembl_tx_names",
        "SNV_CDS_loc", "ref_codon", "alt_codon",
        "protein_id", "pdb_id",
        "uniprot.swissprot_id", "uniprot.trembl_id"
    )
}

#' Reorder the amino-acid annotation columns
#'
#' Columns are chosen by name, in the order written by
#' \code{predictCodingChanges}
#'
#' @param AAs Annotation object with the identifier and codon columns
#' @return A data.frame
#' @keywords internal
#' @noRd
.reorderAaColumns <- function(AAs) {
    frame <- data.frame(AAs)
    wanted <- .aaResultColumns()
    missing <- setdiff(wanted, colnames(frame))
    if (length(missing) > 0L) {
        stop(
            "Coding annotation is missing columns: ",
            paste(missing, collapse = ", ")
        )
    }
    frame[, wanted, drop = FALSE]
}


#' Substitute SNVs into splice-site sequences
#'
#' Replace the reference base at each overlapping SNV and return the
#' corrected sequence.
#'
#' @details
#' Sites and VCF records are paired by overlap, ignoring strand.
#' A site on the minus strand is reverse-complemented before the
#' substitution and again afterwards, so both stored sequences stay on
#' the genomic strand.
#' The function warns and returns \code{NULL} when nothing overlaps.
#' Multi-allelic records are expanded to one allele each.
#'
#' @param spliceSites A \code{GRanges}, or the path of a tab-delimited file
#'     with columns \code{seqnames}, \code{start}, \code{end} and
#'     \code{strand}
#' @param vcfFile A \code{VCF} object or the path of a VCF file
#' @param genome A BSgenome, a DNAStringSet, or the name of a BSgenome
#'     package. Default value is \code{BSgenome.Hsapiens.UCSC.hg38}
#' @return A list with \code{annotation} and \code{sequences}.
#'     \code{annotation} is a data.frame that includes \code{seq_original}
#'     and \code{seq_corrected}. \code{sequences} is a \code{DNAStringSet}
#'     of the corrected sequences. \code{NULL} when nothing overlaps
#' @examples
#' if (requireNamespace("BSgenome.Hsapiens.UCSC.hg38", quietly = TRUE)) {
#'     genome <- getExportedValue(
#'         "BSgenome.Hsapiens.UCSC.hg38",
#'         "BSgenome.Hsapiens.UCSC.hg38"
#'     )
#'     pos <- 100000L
#'     ref <- as.character(BSgenome::getSeq(
#'         genome,
#'         GenomicRanges::GRanges("chr1", IRanges::IRanges(pos, pos))
#'     ))
#'     alt <- setdiff(c("A", "C", "G", "T"), ref)[1]
#'     workDir <- tempdir()
#'     writeLines(
#'         c(
#'             "##fileformat=VCFv4.2",
#'             "##contig=<ID=chr1,length=248956422>",
#'             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
#'             paste("chr1", pos, ".", ref, alt, "10", "PASS", ".", sep = "\t")
#'         ),
#'         file.path(workDir, "splice.vcf")
#'     )
#'     applySnvsToSpliceSites(
#'         spliceSites = GenomicRanges::GRanges(
#'             "chr1:99995-100010:+",
#'             ss_id = "ss1",
#'             gene_id = "GENE1",
#'             transcript_id = "TX1"
#'         ),
#'         vcfFile = file.path(workDir, "splice.vcf")
#'     )
#' }
#' @export
#' @importFrom VariantAnnotation readVcf
#' @importFrom SummarizedExperiment rowRanges
#' @importFrom GenomicRanges makeGRangesFromDataFrame findOverlaps
#' @importFrom S4Vectors queryHits subjectHits
#' @importFrom GenomicRanges start end strand seqnames
#' @importFrom Biostrings DNAStringSet reverseComplement
applySnvsToSpliceSites <- function(spliceSites,
    vcfFile,
    genome = "BSgenome.Hsapiens.UCSC.hg38") {
    ### A VCF object is expanded in memory. A path is read from disk.
    if (inherits(vcfFile, "VCF")) {
        vcf <- .expandAltRanges(vcfFile)
    } else {
        vcf <- .expandAltRanges(readVcf(file = vcfFile))
    }
    ### Loading of the genomic coordinates of splice sites.
    spl.sites <- .loadSpliceSites(spliceSites)
    ### Find overlaps between splice sites and SNVs.
    hits <- findOverlaps(
        query = spl.sites,
        subject = vcf,
        type = "any",
        ignore.strand = TRUE
    )
    if (length(x = hits) == 0) {
        warning("No matches were found between splice sites and SNVs.")
        return(invisible(NULL))
    }
    spl.sites <- spl.sites[queryHits(x = hits)]
    vcf <- vcf[subjectHits(x = hits)]
    ### Correction of the splice site sequences.
    spl.sites <- .correctSpliceSiteSequences(
        spl.sites, vcf, genome
    )
    ### Returning the final object.
    .buildIntroducedSpliceSiteResult(spl.sites)
}

#' Load splice-site ranges for sequence editing
#'
#' A \code{GRanges} is returned unchanged. A path is read as a
#' tab-delimited table.
#'
#' @param x A \code{GRanges} or a file path
#' @return A \code{GRanges}
#' @keywords internal
#' @noRd
.loadSpliceSites <- function(x) {
    if (is.object(x = x)) {
        return(x)
    }
    frt <- tools::file_ext(x = x)
    if (!frt %in% "txt") {
        stop("Invalid file format")
    }
    spl.sites <- utils::read.table(
        file = x,
        sep = "\t",
        header = TRUE,
        quote = "\"",
        as.is = TRUE
    )
    makeGRangesFromDataFrame(df = spl.sites, keep.extra.columns = TRUE)
}

#' Pair the annotation table with the corrected sequences
#'
#' @param spl.sites A \code{GRanges} with \code{seq_corrected}
#' @return A list with \code{annotation} and \code{sequences}
#' @keywords internal
#' @noRd
.buildIntroducedSpliceSiteResult <- function(spl.sites) {
    anno <- data.frame(spl.sites)
    seqCols <- c("seq_original", "seq_corrected")
    if (!all(seqCols %in% names(anno))) {
        stop("seq_original and seq_corrected are required")
    }
    other <- setdiff(names(anno), seqCols)
    anno <- anno[, c(other, seqCols), drop = FALSE]
    seqSSs <- DNAStringSet(x = anno$seq_corrected)
    names(x = seqSSs) <- paste(
        paste(seqnames(x = spl.sites),
            paste(start(x = spl.sites),
                end(x = spl.sites),
                sep = "-"
            ),
            sep = ":"
        ),
        strand(x = spl.sites),
        sep = "_str"
    )
    list(annotation = anno, sequences = seqSSs)
}

#' Read ALT alleles from a VCF file
#'
#' @param path Path of a VCF file
#' @return A \code{GRanges} with an \code{ALT} column
#' @keywords internal
#' @noRd
.loadSnvAltFromVcf <- function(path) {
    .expandAltRanges(readVcf(file = path))
}

#' Expand ALT alleles of a VCF into one range per allele
#'
#' @param vcf A VCF object
#' @return A GRanges with an ALT column
#' @keywords internal
#' @noRd
.expandAltRanges <- function(vcf) {
    vcf <- rowRanges(x = vcf)[, "ALT"]
    ALT <- as.character(x = unlist(x = vcf$ALT))
    vcf <- vcf[rep(x = seq_along(vcf), times = lengths(x = vcf$ALT)), ]
    vcf$ALT <- ALT
    vcf
}

#' Substitute one ALT base into each splice-site sequence
#'
#' Minus-strand sequences are reverse-complemented around the substitution.
#'
#' @param spl.sites A \code{GRanges} of splice sites
#' @param vcf A \code{GRanges} with an \code{ALT} column
#' @param genome A BSgenome, a DNAStringSet, or a BSgenome package name
#' @return The same ranges with \code{seq_original} and \code{seq_corrected}
#' @keywords internal
#' @noRd
.correctSpliceSiteSequences <- function(spl.sites, vcf, genome) {
    spl.sites$seq_original <- extractSpliceSiteSequences(
        spliceSites = spl.sites,
        genome = genome
    )
    spl.sites$seq_original <- as.character(x = spl.sites$seq_original)
    spl.sites$seq_corrected <- spl.sites$seq_original
    rev_compl <- as.character(x = strand(x = spl.sites)) == "-"
    spl.sites$seq_corrected[rev_compl] <-
        reverseComplement(
            x = DNAStringSet(x = spl.sites$seq_corrected[rev_compl])
        )
    if (length(x = spl.sites) != length(x = vcf)) {
        stop(
            "The list of splice sites to be corrected and the list ",
            "of relevant SNVs differ in length."
        )
    }
    substr(
        x = spl.sites$seq_corrected,
        start = start(x = vcf) - start(x = spl.sites) + 1,
        stop = start(x = vcf) - start(x = spl.sites) + 1
    ) <- vcf$ALT
    spl.sites$seq_corrected[rev_compl] <-
        reverseComplement(
            x = DNAStringSet(x = spl.sites$seq_corrected[rev_compl])
        )
    spl.sites
}


#' Score splice sites with MaxEntScan
#'
#' Score donor or acceptor sequences with the MaxEntScan model in VarCon.
#'
#' @details
#' A donor sequence (\code{siteType = 5}) is 9 nucleotides.
#' An acceptor sequence (\code{siteType = 3}) is 23 nucleotides.
#' Only A, C, G and T are accepted.
#' \code{alt} is scored with the same model. \code{delta} is
#' \code{score_alt} minus \code{max.ent_score}.
#' Duplicate rows are dropped.
#' An unnamed \code{DNAStringSet} is labelled \code{1}, \code{2}, and so on.
#'
#' @param sequences A \code{DNAStringSet}, or the path of a FASTA file.
#'     Names may be missing. \code{extractSpliceSiteSequences} returns a
#'     suitable object
#' @param siteType \code{5} for a donor or \code{3} for an acceptor
#' @param alt Optional alternate sequences, one for each reference
#'     sequence. \code{NULL}, the default, scores only \code{sequences}
#' @return A data.frame with \code{ss_id}, \code{ss_seq} and
#'     \code{max.ent_score}. When \code{alt} is supplied, the columns
#'     \code{score_alt} and \code{delta} are added
#' @examples
#' if (requireNamespace("VarCon", quietly = TRUE)) {
#'     donor <- Biostrings::DNAStringSet(c(donor = "CAGGTAAGT"))
#'     scoreSpliceSites(sequences = donor, siteType = 5)
#' }
#' @export
#' @importFrom Biostrings readDNAStringSet width uniqueLetters
#' @importFrom methods is
scoreSpliceSites <- function(sequences, siteType, alt = NULL) {
    seqSSs <- .loadSpliceSiteSequences(sequences)
    .validateSpliceSiteSequences(seqSSs, siteType)
    scores <- .maxEntScan(seqSSs, siteType)
    table <- .assembleScoreTable(seqSSs, scores)
    if (is.null(alt)) {
        return(table)
    }
    altSeq <- .loadSpliceSiteSequences(alt)
    .validateSpliceSiteSequences(altSeq, siteType)
    if (length(altSeq) != length(seqSSs)) {
        stop("alt must contain one sequence for every reference sequence")
    }
    table$score_alt <- .maxEntScan(altSeq, siteType)
    table$delta <- table$score_alt - table$max.ent_score
    table
}

#' Load splice-site sequences
#'
#' A \code{DNAStringSet} is returned unchanged. A FASTA path is read
#' with \code{readDNAStringSet}.
#'
#' @param x A \code{DNAStringSet} or a file path
#' @return A \code{DNAStringSet}
#' @keywords internal
#' @noRd
.loadSpliceSiteSequences <- function(x) {
    if (is.object(x = x)) {
        return(x)
    }
    frt <- tools::file_ext(x = x)
    if (!frt %in% c("fa", "fasta")) {
        stop("Invalid file format")
    }
    readDNAStringSet(
        filepath = x,
        format = frt
    )
}

#' Check splice-site type, length and alphabet
#'
#' Donors must be 9 nucleotides and acceptors 23. Letters outside
#' A, C, G and T are rejected.
#'
#' @param seqSSs A \code{DNAStringSet}
#' @param type \code{5} or \code{3}
#' @return Invisible \code{NULL}
#' @keywords internal
#' @noRd
.validateSpliceSiteSequences <- function(seqSSs, type) {
    if (!type %in% c(3, 5)) {
        stop(
            "Invalid type of splice sites. ",
            "The entered type of splice sites must be numeric value 3 ",
            "or 5."
        )
    }
    expected <- if (type == 3) 23L else 9L
    widths <- unique(width(seqSSs))
    if (length(widths) != 1L || widths != expected) {
        if (type == 3) {
            stop(
                "Incorrect length of splice sites. ",
                "Acceptor splice site sequences must be 23 in length."
            )
        }
        stop(
            "Incorrect length of splice sites. ",
            "Donor splice site sequences must be 9 in length."
        )
    }
    if (!all(uniqueLetters(x = seqSSs) %in%
        c("a", "c", "g", "t", "G", "C", "T", "A"))) {
        hasN <- grepl("[^acgtACGT]", as.character(seqSSs))
        if (any(hasN)) {
            stop(
                "Sequences contain invalid characters (N or other): ",
                paste(names(seqSSs)[hasN], collapse = ", "),
                ". Remove these sequences before scoring."
            )
        }
    }
    invisible(NULL)
}

#' Resolve a genome argument to an object getSeq can read
#'
#' @param genome A BSgenome, a DNAStringSet, or a BSgenome package name
#' @return The genome object
#' @keywords internal
#' @noRd
.resolveGenome <- function(genome) {
    if (is.character(genome) && length(genome) == 1L) {
        if (!requireNamespace(genome, quietly = TRUE)) {
            stop(
                "Package ", genome, " is not installed. ",
                "Install it with BiocManager::install('", genome, "')"
            )
        }
        genome <- get(genome, envir = asNamespace(genome))
    }
    if (!is(genome, "BSgenome") && !is(genome, "DNAStringSet")) {
        stop(
            "genome must be a BSgenome, a DNAStringSet, ",
            "or a BSgenome package name"
        )
    }
    genome
}

#' Read splice-site sequences from a genome object
#'
#' @param genome A BSgenome or DNAStringSet
#' @param coords GRanges of the sites
#' @return A DNAStringSet
#' @keywords internal
#' @noRd
.sequenceFromGenome <- function(genome, coords) {
    if (is(genome, "DNAStringSet")) {
        chrom <- as.character(seqnames(coords))
        missing <- setdiff(unique(chrom), names(genome))
        if (length(missing) > 0L) {
            stop(
                "Genome has no sequence for: ",
                paste(missing, collapse = ", ")
            )
        }
        seqs <- as.character(genome[chrom])
        out <- substring(seqs, start(coords), end(coords))
        neg <- as.character(strand(coords)) == "-"
        if (any(neg)) {
            out[neg] <- as.character(reverseComplement(DNAStringSet(out[neg])))
        }
        out <- DNAStringSet(out)
    } else {
        out <- getSeq(genome, coords)
    }
    names(out) <- .spliceSiteSeqNames(coords)
    out
}

#' MaxEntScan scores from VarCon
#'
#' @param seqSSs DNAStringSet of donor or acceptor sequences
#' @param type 5 or 3
#' @return A numeric vector
#' @keywords internal
#' @noRd
.maxEntScan <- function(seqSSs, type) {
    if (!requireNamespace("VarCon", quietly = TRUE)) {
        stop(
            "Package VarCon is required for scoreSpliceSites. ",
            "Install it with BiocManager::install('VarCon')"
        )
    }
    as.numeric(VarCon::calculateMaxEntScanScore(as.character(seqSSs), type))
}

#' Assemble the MaxEntScan score table
#'
#' @param seqSSs DNAStringSet of sequences
#' @param scores Numeric scores
#' @return A data.frame with ss_id, ss_seq and max.ent_score
#' @keywords internal
#' @noRd
.assembleScoreTable <- function(seqSSs, scores) {
    ids <- names(seqSSs)
    if (is.null(ids)) {
        ids <- as.character(seq_along(seqSSs))
    }
    scores <- cbind(
        ids,
        as.vector(as.character(seqSSs)),
        scores
    )
    colnames(scores) <- c("ss_id", "ss_seq", "max.ent_score")
    scores <- data.frame(scores, stringsAsFactors = FALSE)
    scores[, 3] <- as.numeric(scores[, 3])
    scores[!duplicated(scores), ]
}

#' Summarise how called SNVs change splice-site strength
#'
#' Overlap called SNVs with donor and acceptor sites and report the
#' MaxEntScan score before and after the substitution.
#'
#' @details
#' \code{sites} is the list returned by \code{extractSpliceSitesFromGtf} or
#' \code{extractSpliceSitesFromJunctions}, or one \code{GRanges} of sites that
#' already have the MaxEnt width (9 for a donor, 23 for an acceptor).
#' A single \code{GRanges} is treated as a donor when every range has width
#' 9 and as an acceptor when every range has width 23.
#' \code{calls} is a \code{CollapsedVCF} or the path of a VCF file.
#' \code{genome} is a BSgenome, a DNAStringSet, or the name of a BSgenome
#' package. The human package name is only the default elsewhere.
#' The numeric score is calculated by \code{VarCon::calculateMaxEntScanScore}.
#'
#' @param calls A \code{CollapsedVCF} or a VCF path
#' @param sites Splice-site ranges, or a list with \code{fiveSSs} and
#'     \code{threeSSs}
#' @param genome A BSgenome, a DNAStringSet, or a BSgenome package name
#' @return A \code{GRanges} with \code{score_ref}, \code{score_alt} and
#'     \code{delta}. An empty range is returned when nothing overlaps
#' @examples
#' if (requireNamespace("VarCon", quietly = TRUE)) {
#'     genome <- Biostrings::DNAStringSet(
#'         c(chr1 = paste(rep("A", 30), collapse = ""))
#'     )
#'     Biostrings::subseq(genome, start = 10, width = 9) <- "CAGGTAAGT"
#'     sites <- GenomicRanges::GRanges("chr1:10-18:+")
#'     vcf <- exportSnvsToVcf(makeSiteTable(data.frame(
#'         position = "chr1:12",
#'         reference = "G",
#'         A = 0L, C = 8L, G = 2L, T = 0L,
#'         entropy = 0.01,
#'         stringsAsFactors = FALSE
#'     )), score = "entropy", phred = FALSE)
#'     summarizeSnvEffects(vcf, sites, genome)
#' }
#' @export
summarizeSnvEffects <- function(calls, sites, genome) {
    groups <- .spliceSiteGroups(sites)
    vcf <- .callsAsVcf(calls)
    pieces <- lapply(groups, function(group) {
        .effectForSites(group$sites, group$type, vcf, genome)
    })
    pieces <- pieces[!vapply(pieces, is.null, logical(1))]
    if (length(pieces) == 0L) {
        warning("No matches were found between splice sites and SNVs")
        return(GenomicRanges::GRanges())
    }
    unlist(GenomicRanges::GRangesList(pieces), use.names = FALSE)
}

#' Split splice sites into donor and acceptor groups
#'
#' @param sites A list or a GRanges
#' @return A list of lists with sites and type
#' @keywords internal
#' @noRd
.spliceSiteGroups <- function(sites) {
    if (is.list(sites) && !is(sites, "GRanges")) {
        groups <- list()
        if (!is.null(sites$fiveSSs)) {
            groups[[length(groups) + 1L]] <- list(
                sites = sites$fiveSSs, type = 5L
            )
        }
        if (!is.null(sites$threeSSs)) {
            groups[[length(groups) + 1L]] <- list(
                sites = sites$threeSSs, type = 3L
            )
        }
        if (length(groups) == 0L) {
            stop("sites must contain fiveSSs, threeSSs, or be a GRanges")
        }
        return(groups)
    }
    ranges <- .loadSpliceSites(sites)
    width <- unique(BiocGenerics::width(ranges))
    type <- if (identical(width, 9L)) {
        5L
    } else if (identical(width, 23L)) {
        3L
    } else {
        stop("A GRanges of splice sites must be all width 9 or all width 23")
    }
    list(list(sites = ranges, type = type))
}

#' Write a VCF object to a temporary file when needed
#'
#' @param calls A CollapsedVCF or a file path
#' @return A list with vcfFile and workDir
#' @keywords internal
#' @noRd
.callsAsVcf <- function(calls) {
    if (is.character(calls) && length(calls) == 1L) {
        if (!file.exists(calls)) {
            stop("VCF file not found: ", calls)
        }
        return(VariantAnnotation::readVcf(calls))
    }
    if (!is(calls, "VCF")) {
        stop("calls must be a CollapsedVCF or a VCF path")
    }
    calls
}

#' Score one donor or acceptor set against a VCF file
#'
#' @param sites GRanges of splice sites
#' @param type 5 or 3
#' @param vcfFile VCF file name
#' @param genome Genome object or package name
#' @return A GRanges, or NULL when nothing overlaps
#' @keywords internal
#' @noRd
.effectForSites <- function(sites, type, vcfFile, genome) {
    spl.sites <- .loadSpliceSites(sites)
    vcf <- .expandAltRanges(vcfFile)
    hits <- GenomicRanges::findOverlaps(
        query = spl.sites,
        subject = vcf,
        type = "any",
        ignore.strand = TRUE
    )
    if (length(hits) == 0L) {
        return(NULL)
    }
    spl.sites <- .correctSpliceSiteSequences(
        spl.sites[S4Vectors::queryHits(hits)],
        vcf[S4Vectors::subjectHits(hits)],
        genome
    )
    ref <- DNAStringSet(spl.sites$seq_original)
    alt <- DNAStringSet(spl.sites$seq_corrected)
    scoreRef <- .maxEntScan(ref, type)
    scoreAlt <- .maxEntScan(alt, type)
    out <- GenomicRanges::GRanges(
        seqnames = GenomicRanges::seqnames(spl.sites),
        ranges = IRanges::IRanges(
            start = GenomicRanges::start(spl.sites),
            end = GenomicRanges::end(spl.sites)
        ),
        strand = GenomicRanges::strand(spl.sites)
    )
    S4Vectors::mcols(out) <- S4Vectors::DataFrame(
        site_type = ifelse(type == 5L, "donor", "acceptor"),
        score_ref = scoreRef,
        score_alt = scoreAlt,
        delta = scoreAlt - scoreRef
    )
    out
}
