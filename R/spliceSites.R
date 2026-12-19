

#' Extract splice-site sequences from a reference genome
#'
#' Extract the reference sequence that covers each donor or acceptor range.
#'
#' @details
#' A donor is the exon-intron boundary at the start of an intron.
#' An acceptor is the intron-exon boundary at the end of that intron.
#' Use the \code{fiveSSs} or \code{threeSSs} object returned by
#' \code{\link{extractSpliceSitesFromJunctions}} or
#' \code{\link{extractSpliceSitesFromGtf}}. Sequence names have the form
#' \code{chr:start-end_str+}.
#'
#' @param spliceSites object of class \code{GRanges}, or a character string
#'     giving the path to a tab-delimited file. This file should include
#'     four mandatory fields: i) \code{seqnames} - chromosome name;
#'     ii) \code{start} - start coordinate; iii) \code{end} - end
#'     coordinate; iv) \code{strand} - strand. Extra columns are kept.
#' @param genome object of class \code{BSgenome} or \code{DNAStringSet}, or
#'     a character string giving the name of a BSgenome package.
#'     Default value is \code{"BSgenome.Hsapiens.UCSC.hg38"}.
#' @return object of class \code{DNAStringSet} with the extracted
#'     splice-site sequences.
#' @seealso
#' \code{\link{scoreSpliceSites}},
#' \code{\link{extractSpliceSitesFromGtf}},
#' \code{\link{extractSpliceSitesFromJunctions}}
#' @examples
#' genome <- Biostrings::DNAStringSet(
#'     c(chr1 = "ACGTACGTACGTACGTACGT")
#' )
#' extractSpliceSiteSequences(
#'     spliceSites = GenomicRanges::GRanges("chr1:1-9:+"),
#'     genome = genome
#' )
#' @export
#' @importFrom BSgenome getSeq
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
#' Load a \code{GRanges} unchanged, or read a path as a tab-delimited table.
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
#' Build sequence names of the form \code{chr:start-end_str+}.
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
#' Extract a donor window and an acceptor window from each exon-exon
#' junction.
#'
#' @details
#' \code{start} is the last nucleotide of the upstream exon.
#' \code{end} is the first nucleotide of the downstream exon.
#' The donor window is 9 bp and the acceptor window is 23 bp, the widths
#' \code{\link{scoreSpliceSites}} expects. The window is placed on the exon
#' boundary and flipped for the minus strand.
#' Columns after \code{strand} are sample counts. A junction is kept when
#' at least one sample reaches \code{minReads}. A table with no count
#' columns is left unfiltered.
#'
#' @param junctions data.frame, or a character string giving the path to a
#'     tab-delimited TXT file. This file should include six mandatory
#'     fields: i) \code{eej_id} - junction identifier; ii) \code{gene_id} -
#'     gene identifier; iii) \code{seqnames} - chromosome name;
#'     iv) \code{start} - last nucleotide of the upstream exon;
#'     v) \code{end} - first nucleotide of the downstream exon;
#'     vi) \code{strand} - strand. Further columns are sample counts of
#'     reads that span the junction. Valid format is \code{"txt"}.
#' @param minReads integer giving the minimum count in at least one sample
#'     column. \code{NULL} skips the filter. Default value is 5.
#' @return named object of class \code{GRangesList} with two elements:
#' \describe{
#'     \item{fiveSSs}{donor splice sites. Each range is 9 bp.}
#'     \item{threeSSs}{acceptor splice sites. Each range is 23 bp.}
#' }
#' @seealso
#' \code{\link{extractSpliceSitesFromGtf}},
#' \code{\link{extractSpliceSiteSequences}},
#' \code{\link{scoreSpliceSites}}
#' @examples
#' ex <- system.file("extdata", package = "huGSVspliceR")
#' extractSpliceSitesFromJunctions(junctions = file.path(ex, "test_eejs.txt"))
#' @export
extractSpliceSitesFromJunctions <- function(junctions, minReads = 5) {
    ### A data.frame is already the junction table.
    if (is.data.frame(junctions)) {
        EEJs <- .filterJunctionsByMinReads(junctions, minReads)
        rownames(x = EEJs) <- NULL
        EEJs <- makeGRangesFromDataFrame(
            df = EEJs,
            keep.extra.columns = TRUE
        )
        return(.asSpliceSiteList(.eejToSpliceSites(EEJs)))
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
    .asSpliceSiteList(.eejToSpliceSites(EEJs))
}

#' Filter junctions by the minimum read count
#'
#' Filter junctions so that at least one sample reaches \code{minReads}.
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
#' Convert each junction to a donor window of 9 bp and an acceptor window
#' of 23 bp. The window is placed on the exon boundary and flipped for
#' the minus strand.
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

#' Wrap donor and acceptor ranges in a named GRangesList
#'
#' @param SSs A list with \code{fiveSSs} and \code{threeSSs}
#' @param sortSites Sort each element when TRUE
#' @return A named GRangesList
#' @keywords internal
#' @noRd
.asSpliceSiteList <- function(SSs, sortSites = FALSE) {
    fiveSSs <- SSs$fiveSSs
    threeSSs <- SSs$threeSSs
    if (isTRUE(sortSites)) {
        fiveSSs <- sort(x = fiveSSs)
        threeSSs <- sort(x = threeSSs)
    }
    GenomicRanges::GRangesList(fiveSSs = fiveSSs, threeSSs = threeSSs)
}


#' Extract splice sites from a GTF or GFF file
#'
#' Extract donor and acceptor ranges from exon annotations.
#'
#' @details
#' Exons are grouped by \code{transcript_id}, or by \code{Name} when that
#' column is missing. The gaps between those exons become the junctions.
#' Donor ranges are 9 bp and acceptor ranges are 23 bp.
#' Chromosome names are written in UCSC style. Chromosomes 1-22, X, Y and
#' M are kept. \code{chrMT} is renamed to \code{chrM}.
#'
#' @param exons object of class \code{GRanges} with exon rows, or a
#'     character string giving the path to a GTF, GFF3 or gzipped
#'     annotation file. Exon rows need a \code{transcript_id} field.
#'     Valid formats are \code{"gtf"}, \code{"gff3"} and \code{"gz"}.
#' @return named object of class \code{GRangesList} with two sorted
#'     elements of class \code{GRanges}:
#' \describe{
#'     \item{fiveSSs}{donor splice sites. Each range is 9 bp.}
#'     \item{threeSSs}{acceptor splice sites. Each range is 23 bp.}
#' }
#' @seealso
#' \code{\link{extractSpliceSitesFromJunctions}},
#' \code{\link{extractSpliceSiteSequences}},
#' \code{\link{scoreSpliceSites}}
#' @examples
#' ex <- system.file("extdata", package = "huGSVspliceR")
#' extractSpliceSitesFromGtf(exons = file.path(ex, "test_annotation.gtf"))
#' @export
#' @importFrom rtracklayer import
#' @importFrom IRanges setdiff
extractSpliceSitesFromGtf <- function(exons) {
    ### A GRanges of exons is already the annotation.
    if (inherits(exons, "GRanges")) {
        EEJs <- .normalizeGtfExons(exons)
        SSs <- .eejToSpliceSites(EEJs)
        return(.asSpliceSiteList(SSs, sortSites = TRUE))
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
    .asSpliceSiteList(SSs, sortSites = TRUE)
}

#' Normalize exon rows into junction ranges
#'
#' Normalize exons into the gaps between them. Exons are grouped by
#' transcript. Chromosome names are written in UCSC style and restricted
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
    hasTranscript <- "transcript_id" %in%
        colnames(elementMetadata(EEJs))
    if (isTRUE(hasTranscript)) {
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
#' Predict nonsynonymous amino-acid changes and attach gene, transcript
#' and protein identifiers.
#'
#' @details
#' \code{VariantAnnotation::predictCoding} places each SNV on the coding
#' sequence. Rows with consequence \code{nonsynonymous} are kept.
#' Gene symbols and Ensembl gene identifiers come from \code{OrgDb}.
#' An \code{OrgDb} is queried by Entrez gene id. That is the gene id
#' stored by \code{TxDb.Hsapiens.UCSC.hg38.knownGene}. A TxDb that stores
#' Ensembl gene ids does not resolve symbols on this path. Pass a
#' data.frame with \code{gene_id}, \code{ensembl} and \code{symbol} to
#' match those ids directly.
#' Transcript names come from \code{TxDb} and are matched in full.
#' Protein, PDB and UniProt identifiers are copied from columns 3 to 6 of
#' \code{proteins} where the transcript identifier in column 1 matches
#' \code{Ensembl_tx_names}.
#' Multi-allelic records are expanded to one row per ALT allele.
#' \code{OrgDb}, \code{TxDb} and \code{genome} take the annotation object
#' or the name of the package that provides it. \code{genome} also takes
#' a \code{DNAStringSet} named by chromosome. \code{OrgDb} also takes a
#' data.frame with columns \code{gene_id}, \code{ensembl} and
#' \code{symbol}. \code{gene_id} is matched to the gene id on \code{TxDb}.
#'
#' @param vcfFile object of class \code{VCF}, or a character string giving
#'     the path to a VCF file.
#' @param proteins data.frame, or a character string giving the path to a
#'     tab-delimited table. This table should include six fields:
#'     i) transcript identifier, used for the join;
#'     ii) gene identifier;
#'     iii) protein identifier;
#'     iv) PDB identifier;
#'     v) UniProt Swiss-Prot identifier;
#'     vi) UniProt TrEMBL identifier.
#' @param OrgDb object of class \code{OrgDb}, the name of an OrgDb
#'     package, or a data.frame with columns \code{gene_id},
#'     \code{ensembl} and \code{symbol}. An \code{OrgDb} is queried by
#'     Entrez gene id. Default value is \code{"org.Hs.eg.db"}.
#' @param TxDb object of class \code{TxDb}, or a character string giving
#'     the name of a TxDb package. Default value is
#'     \code{"TxDb.Hsapiens.UCSC.hg38.knownGene"}.
#' @param genome object of class \code{BSgenome} or \code{DNAStringSet}, or
#'     a character string giving the name of a BSgenome package.
#'     Default value is \code{"BSgenome.Hsapiens.UCSC.hg38"}.
#' @return data.frame object of nonsynonymous substitutions with columns:
#' \describe{
#'     \item{VARCODON.names}{names attached to the variant codon.}
#'     \item{REFAA}{reference amino acid.}
#'     \item{VARAA}{alternate amino acid.}
#'     \item{snv_id}{variant identifier.}
#'     \item{seqnames}{chromosome name.}
#'     \item{start}{start coordinate.}
#'     \item{end}{end coordinate.}
#'     \item{width}{width of the variant.}
#'     \item{strand}{strand.}
#'     \item{snv_ref}{reference allele.}
#'     \item{snv_alt}{alternate allele.}
#'     \item{snv_qual}{QUAL value from the VCF.}
#'     \item{Ensembl_gene_IDs}{Ensembl gene identifier.}
#'     \item{Entrez_gene_IDs}{Entrez gene identifier.}
#'     \item{HUGO_gene_symbols}{HGNC gene symbol.}
#'     \item{Ensembl_tx_names}{transcript name.}
#'     \item{SNV_CDS_loc}{position of the variant in the coding sequence.}
#'     \item{ref_codon}{reference codon.}
#'     \item{alt_codon}{alternate codon.}
#'     \item{protein_id}{protein identifier from \code{proteins}.}
#'     \item{pdb_id}{PDB identifier from \code{proteins}.}
#'     \item{uniprot.swissprot_id}{UniProt Swiss-Prot identifier.}
#'     \item{uniprot.trembl_id}{UniProt TrEMBL identifier.}
#' }
#' @seealso
#' \code{\link{exportSnvsToVcf}}, \code{\link{filterVariants}}
#' @examples
#' if (requireNamespace("txdbmaker", quietly = TRUE)) {
#'     seq <- "ATGCCCAAAGGGAAAAAAAAA"
#'     genome <- Biostrings::DNAStringSet(c(chr1 = seq))
#'     txdb <- txdbmaker::makeTxDb(
#'         transcripts = data.frame(
#'             tx_id = 1L,
#'             tx_name = "TX1",
#'             tx_chrom = "chr1",
#'             tx_strand = "+",
#'             tx_start = 1L,
#'             tx_end = nchar(seq),
#'             gene_id = "GENE1"
#'         ),
#'         splicings = data.frame(
#'             tx_id = 1L,
#'             exon_rank = 1L,
#'             exon_start = 1L,
#'             exon_end = nchar(seq),
#'             cds_start = 1L,
#'             cds_end = nchar(seq)
#'         ),
#'         chrominfo = data.frame(
#'             chrom = "chr1",
#'             length = nchar(seq),
#'             is_circular = FALSE,
#'             genome = "toy"
#'         )
#'     )
#'     workDir <- tempfile("coding-")
#'     dir.create(workDir)
#'     writeLines(
#'         c(
#'             "##fileformat=VCFv4.2",
#'             sprintf("##contig=<ID=chr1,length=%s>", nchar(seq)),
#'             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
#'             paste("chr1", 4L, ".", "C", "A", "10", "PASS", ".", sep = "\t")
#'         ),
#'         file.path(workDir, "coding.vcf")
#'     )
#'     predictCodingChanges(
#'         vcfFile = file.path(workDir, "coding.vcf"),
#'         proteins = data.frame(
#'             transcript_id = "TX1",
#'             gene_id = "GENE1",
#'             protein_id = "PROT1",
#'             pdb_id = "1ABC",
#'             swissprot = "P11111",
#'             trembl = "A0A111"
#'         ),
#'         OrgDb = data.frame(
#'             gene_id = "GENE1",
#'             ensembl = "ENSG00000000001",
#'             symbol = "TOY"
#'         ),
#'         TxDb = txdb,
#'         genome = genome
#'     )
#' }
#' @export
#' @importFrom SummarizedExperiment rowRanges
#' @importFrom AnnotationDbi mapIds
predictCodingChanges <- function(
    vcfFile,
    proteins,
    OrgDb = "org.Hs.eg.db",
    TxDb = "TxDb.Hsapiens.UCSC.hg38.knownGene",
    genome = "BSgenome.Hsapiens.UCSC.hg38"
) {
    ### Resolve annotation objects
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

#' Load a coding VCF and expand multi-allelic ALT alleles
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
#' Expand multi-allelic ALT alleles so that each allele is one record.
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

#' Load a protein-identifier table
#'
#' Load a tab-delimited protein table and use the first column as the
#' row names.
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

#' Load OrgDb, TxDb and genome annotations
#'
#' Accept a package name or the annotation object. A gene table is also
#' accepted for \code{OrgDb}. Genome is resolved before the other two so a
#' missing OrgDb package fails before a TxDb is loaded.
#'
#' @param OrgDb An OrgDb, a package name, or a gene table
#' @param TxDb A TxDb or a package name
#' @param genome A BSgenome, a DNAStringSet, or a BSgenome package name
#' @return A list with \code{txDb}, \code{orgDb} and \code{genome}
#' @keywords internal
#' @noRd
.loadPreTrainedModels <- function(OrgDb, TxDb, genome) {
    list(
        genome = .resolveGenome(genome),
        orgDb = .resolveOrgDb(OrgDb),
        txDb = .resolveTxDb(TxDb)
    )
}

#' Load one annotation object from its package
#'
#' @param pkg Package name, also the name of the exported object
#' @return The exported annotation object
#' @keywords internal
#' @noRd
.loadNamedAnnotation <- function(pkg) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
        stop(
            "Package '", pkg, "' is required but not installed. ",
            "Install it with BiocManager::install('", pkg, "')."
        )
    }
    get(x = pkg, envir = asNamespace(pkg))
}

#' Resolve a TxDb package name or object
#'
#' @param txDb A TxDb or the name of a TxDb package
#' @return A TxDb object
#' @keywords internal
#' @noRd
.resolveTxDb <- function(txDb) {
    if (is.character(txDb)) {
        if (length(txDb) != 1L || is.na(txDb)) {
            stop("TxDb must be one TxDb package name or a TxDb object")
        }
        txDb <- .loadNamedAnnotation(txDb)
    }
    if (!is(txDb, "TxDb")) {
        stop("TxDb must be one TxDb package name or a TxDb object")
    }
    txDb
}

#' Resolve an OrgDb package name, object or gene table
#'
#' A data.frame must have columns \code{gene_id}, \code{ensembl} and
#' \code{symbol}.
#'
#' @param orgDb An OrgDb, a package name, or a gene table
#' @return An OrgDb object or the gene table
#' @keywords internal
#' @noRd
.resolveOrgDb <- function(orgDb) {
    if (is.data.frame(orgDb)) {
        need <- c("gene_id", "ensembl", "symbol")
        missing <- setdiff(need, colnames(orgDb))
        if (length(missing) > 0L) {
            stop(
                "OrgDb data.frame needs columns ",
                paste(need, collapse = ", ")
            )
        }
        return(orgDb)
    }
    if (is.character(orgDb)) {
        if (length(orgDb) != 1L || is.na(orgDb)) {
            stop(
                "OrgDb must be an OrgDb package name, an OrgDb object, ",
                "or a data.frame with columns gene_id, ensembl and symbol"
            )
        }
        orgDb <- .loadNamedAnnotation(orgDb)
    }
    if (!is(orgDb, "OrgDb")) {
        stop(
            "OrgDb must be an OrgDb package name, an OrgDb object, ",
            "or a data.frame with columns gene_id, ensembl and symbol"
        )
    }
    orgDb
}

#' Build the amino-acid annotation table
#'
#' Build the annotation table by adding identifier, codon and amino-acid
#' columns, then copying protein identifiers from \code{pr} where the
#' transcript matches.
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

#' Join protein identifiers onto matching transcripts
#'
#' Join protein identifiers where the first column of \code{pr} matches
#' the transcript id. Columns 3 to 6 are written into \code{protein_id},
#' \code{pdb_id}, \code{uniprot.swissprot_id} and
#' \code{uniprot.trembl_id}.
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

#' Look up Ensembl and symbol columns for gene ids
#'
#' An OrgDb is queried with \code{mapIds}. A gene table is matched on
#' \code{gene_id}, and the first row wins.
#'
#' @param geneIds Gene ids from \code{predictCoding}
#' @param orgDb An OrgDb object or a gene table
#' @return A list with \code{ensembl} and \code{symbol}
#' @keywords internal
#' @noRd
.lookupGeneIds <- function(geneIds, orgDb) {
    if (is.data.frame(orgDb)) {
        hit <- match(as.character(geneIds), as.character(orgDb$gene_id))
        return(list(
            ensembl = unname(as.character(orgDb$ensembl)[hit]),
            symbol = unname(as.character(orgDb$symbol)[hit])
        ))
    }
    list(
        ensembl = unname(as.character(mapIds(
            x = orgDb,
            keys = geneIds,
            column = "ENSEMBL",
            keytype = "ENTREZID",
            multiVals = "first"
        ))),
        symbol = unname(as.character(mapIds(
            x = orgDb,
            keys = geneIds,
            column = "SYMBOL",
            keytype = "ENTREZID",
            multiVals = "first"
        )))
    )
}

#' Add SNV and gene-identifier columns
#'
#' Add Ensembl, Entrez and HUGO identifiers. An OrgDb is queried by
#' Entrez id with \code{mapIds}. A gene table is matched on \code{gene_id}.
#'
#' @param AAs Result of \code{predictCoding}
#' @param txDb A TxDb object
#' @param orgDb An OrgDb object or a gene table
#' @return The same object with the identifier columns added
#' @keywords internal
#' @noRd
.addAaIdentifierColumns <- function(AAs, txDb, orgDb) {
    AAs$snv_id <- names(x = AAs)
    AAs$snv_ref <- as.character(x = AAs$REF)
    AAs$snv_alt <- as.character(x = unlist(x = AAs$ALT))
    AAs$snv_qual <- AAs$QUAL
    genes <- .lookupGeneIds(AAs$GENEID, orgDb)
    AAs$Ensembl_gene_IDs <- genes$ensembl
    AAs$Entrez_gene_IDs <- AAs$GENEID
    AAs$HUGO_gene_symbols <- genes$symbol
    AAs$Ensembl_tx_names <- unname(as.character(mapIds(
        x = txDb,
        keys = AAs$TXID,
        column = "TXNAME",
        keytype = "TXID",
        multiVals = "first"
    )))
    AAs
}

#' Add codon and amino-acid columns
#'
#' Add codon and amino-acid columns. Protein, PDB and UniProt columns are
#' left empty for the later join.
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

#' List the columns returned by predictCodingChanges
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
#' Reorder columns by name, in the order written by
#' \code{predictCodingChanges}.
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


#' Apply SNVs to splice-site sequences
#'
#' Apply each of the overlapping SNVs to the reference splice-site sequence.
#'
#' @details
#' Sites and VCF records are paired by overlap, ignoring strand.
#' A site on the minus strand is reverse-complemented before the
#' substitution and again afterwards, so both stored sequences stay on
#' the genomic strand.
#' The function warns and returns an empty \code{GRanges} when nothing overlaps.
#' Multi-allelic records are expanded to one allele each.
#'
#' @param spliceSites object of class \code{GRanges}, or a character string
#'     giving the path to a tab-delimited file. This file should include
#'     four mandatory fields: i) \code{seqnames} - chromosome name;
#'     ii) \code{start} - start coordinate; iii) \code{end} - end
#'     coordinate; iv) \code{strand} - strand. Valid format is \code{"txt"}.
#' @param vcfFile object of class \code{VCF}, or a character string giving
#'     the path to a VCF file.
#' @param genome object of class \code{BSgenome} or \code{DNAStringSet}, or
#'     a character string giving the name of a BSgenome package.
#'     Default value is \code{"BSgenome.Hsapiens.UCSC.hg38"}.
#' @return object of class \code{GRanges} with the overlapping sites.
#'     An empty \code{GRanges} is returned when nothing overlaps.
#'     Metadata columns copied from \code{spliceSites} are kept, then:
#' \describe{
#'     \item{seq_original}{\code{DNAStringSet} with the reference
#'         splice-site sequence.}
#'     \item{seq_corrected}{\code{DNAStringSet} with the sequence after
#'         the substitution.}
#' }
#' @seealso
#' \code{\link{extractSpliceSiteSequences}},
#' \code{\link{scoreSpliceSites}},
#' \code{\link{summarizeSnvEffects}}
#' @examples
#' genome <- Biostrings::DNAStringSet(
#'     c(chr1 = paste(rep("ACGT", 30), collapse = ""))
#' )
#' ref <- substr(as.character(genome[["chr1"]]), 12L, 12L)
#' alt <- setdiff(c("A", "C", "G", "T"), ref)[1]
#' workDir <- tempfile("splice-")
#' dir.create(workDir)
#' writeLines(
#'     c(
#'         "##fileformat=VCFv4.2",
#'         "##contig=<ID=chr1,length=120>",
#'         "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
#'         paste("chr1", 12L, ".", ref, alt, "10", "PASS", ".", sep = "\t")
#'     ),
#'     file.path(workDir, "splice.vcf")
#' )
#' applySnvsToSpliceSites(
#'     spliceSites = GenomicRanges::GRanges(
#'         "chr1:10-18:+",
#'         ss_id = "ss1",
#'         gene_id = "GENE1",
#'         transcript_id = "TX1"
#'     ),
#'     vcfFile = file.path(workDir, "splice.vcf"),
#'     genome = genome
#' )
#' @export
#' @importFrom SummarizedExperiment rowRanges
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
        return(.emptyIntroducedSpliceSites())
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
#' Load a \code{GRanges} unchanged, or read a path as a tab-delimited table.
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

#' Store the original and corrected sequences on the splice-site ranges
#'
#' @param spl.sites A \code{GRanges} with \code{seq_original} and
#'     \code{seq_corrected}
#' @return The same \code{GRanges} with those columns as \code{DNAStringSet}
#' @keywords internal
#' @noRd
.buildIntroducedSpliceSiteResult <- function(spl.sites) {
    seqCols <- c("seq_original", "seq_corrected")
    if (!all(seqCols %in% names(S4Vectors::mcols(spl.sites)))) {
        stop("seq_original and seq_corrected are required")
    }
    spl.sites$seq_original <- .asSpliceDna(spl.sites$seq_original)
    spl.sites$seq_corrected <- .asSpliceDna(spl.sites$seq_corrected)
    spl.sites
}

#' Convert splice-site sequences to a DNAStringSet
#'
#' @param sequences Character vector or DNAStringSet
#' @return A DNAStringSet
#' @keywords internal
#' @noRd
.asSpliceDna <- function(sequences) {
    if (methods::is(sequences, "DNAStringSet")) {
        return(sequences)
    }
    Biostrings::DNAStringSet(as.character(sequences))
}

#' Return an empty splice-site result with the sequence columns
#'
#' @return An empty GRanges
#' @keywords internal
#' @noRd
.emptyIntroducedSpliceSites <- function() {
    out <- GenomicRanges::GRanges()
    S4Vectors::mcols(out) <- S4Vectors::DataFrame(
        seq_original = Biostrings::DNAStringSet(),
        seq_corrected = Biostrings::DNAStringSet()
    )
    out
}

#' Load ALT alleles from a VCF file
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
#' Expand multi-allelic ALT alleles so that each allele is one range.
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

#' Correct each splice-site sequence with one ALT base
#'
#' Correct the reference base at the overlapping SNV. Minus-strand
#' sequences are reverse-complemented around the substitution.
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
    spl.sites$seq_original <- .asSpliceDna(spl.sites$seq_original)
    spl.sites$seq_corrected <- .asSpliceDna(spl.sites$seq_corrected)
    spl.sites
}


#' Score splice sites with MaxEntScan
#'
#' Score donor or acceptor sequences with the MaxEntScan model in the
#' package VarCon.
#'
#' @details
#' MaxEntScan scores how closely a sequence matches a splice-site motif.
#' A higher score is a stronger site.
#' A donor sequence (\code{siteType = 5}) is 9 nucleotides.
#' An acceptor sequence (\code{siteType = 3}) is 23 nucleotides.
#' Letters A, C, G and T are accepted.
#' \code{alt} is scored with the same model. \code{delta} is
#' \code{score_alt} minus \code{max.ent_score}.
#' Duplicate rows are dropped.
#' An unnamed \code{DNAStringSet} is labelled \code{1}, \code{2}, and so on.
#'
#' @param sequences object of class \code{DNAStringSet}, or a character
#'     string giving the path to a FASTA file. Names may be missing.
#'     \code{\link{extractSpliceSiteSequences}} returns a suitable object.
#'     Valid formats are \code{"fa"} and \code{"fasta"}.
#' @param siteType integer giving the splice-site type. \code{5} scores a
#'     donor. \code{3} scores an acceptor.
#' @param alt object of class \code{DNAStringSet}, or a character string
#'     giving the path to a FASTA file, with one alternate sequence for
#'     each reference sequence. Default value is \code{NULL}, which scores
#'     only \code{sequences}.
#' @return data.frame object with columns:
#' \describe{
#'     \item{ss_id}{sequence identifier.}
#'     \item{ss_seq}{splice-site sequence.}
#'     \item{max.ent_score}{MaxEntScan score of \code{ss_seq}.}
#'     \item{score_alt}{MaxEntScan score of the alternate sequence. Present
#'         when \code{alt} is supplied.}
#'     \item{delta}{\code{score_alt} minus \code{max.ent_score}. Present
#'         when \code{alt} is supplied.}
#' }
#' @references
#' Yeo G., Burge C. B. (2004). Maximum entropy modeling of short sequence
#' motifs with applications to RNA splicing signals. Journal of
#' Computational Biology 11, 377-394.
#' @seealso
#' \code{\link{extractSpliceSiteSequences}},
#' \code{\link{applySnvsToSpliceSites}},
#' \code{\link{summarizeSnvEffects}}
#' @examples
#' if (requireNamespace("VarCon", quietly = TRUE)) {
#'     donor <- Biostrings::DNAStringSet(c(donor = "CAGGTAAGT"))
#'     scoreSpliceSites(sequences = donor, siteType = 5)
#' }
#' @export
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
#' Load a \code{DNAStringSet} unchanged, or read a FASTA path with
#' \code{readDNAStringSet}.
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

#' Validate splice-site type, length and alphabet
#'
#' Validate that donors are 9 nucleotides, acceptors are 23 nucleotides,
#' and every letter is A, C, G or T.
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
#' Resolve a package name, a \code{BSgenome} or a \code{DNAStringSet} to
#' the object passed to \code{getSeq}.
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
#' Read the reference bases that cover each range.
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

#' Calculate MaxEntScan scores from VarCon
#'
#' Calculate one MaxEntScan score for each donor or acceptor sequence.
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
#' Assemble \code{ss_id}, \code{ss_seq} and \code{max.ent_score} into one
#' data.frame.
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

#' Summarize how called SNVs change splice-site strength
#'
#' Summarize the MaxEntScan score of each overlapping splice site before
#' and after the called substitution.
#'
#' @details
#' \code{sites} is the object of class \code{GRangesList} returned by
#' \code{\link{extractSpliceSitesFromGtf}} or
#' \code{\link{extractSpliceSitesFromJunctions}}, or one \code{GRanges} of
#' sites that already have the MaxEnt width (9 for a donor, 23 for an
#' acceptor). A single \code{GRanges} is treated as a donor when every
#' range has width 9 and as an acceptor when every range has width 23.
#' The numeric score is calculated by
#' \code{VarCon::calculateMaxEntScanScore} in the package VarCon.
#'
#' @param calls object of class \code{CollapsedVCF}, or a character string
#'     giving the path to a VCF file.
#' @param sites object of class \code{GRangesList} with \code{fiveSSs} and
#'     \code{threeSSs}, or one object of class \code{GRanges}. A single
#'     \code{GRanges} must be all width 9 or all width 23.
#' @param genome object of class \code{BSgenome} or \code{DNAStringSet}, or
#'     a character string giving the name of a BSgenome package.
#' @return object of class \code{GRanges}. An empty range is returned when
#'     nothing overlaps. Metadata columns:
#' \describe{
#'     \item{site_type}{\code{donor} or \code{acceptor}.}
#'     \item{score_ref}{MaxEntScan score of the reference sequence.}
#'     \item{score_alt}{MaxEntScan score after the substitution.}
#'     \item{delta}{\code{score_alt} minus \code{score_ref}.}
#' }
#' @references
#' Yeo G., Burge C. B. (2004). Maximum entropy modeling of short sequence
#' motifs with applications to RNA splicing signals. Journal of
#' Computational Biology 11, 377-394.
#' @seealso
#' \code{\link{applySnvsToSpliceSites}}, \code{\link{scoreSpliceSites}},
#' \code{\link{callSnvs}}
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
#' Split a site list or a \code{GRanges} into donor groups of width 9 and
#' acceptor groups of width 23.
#'
#' @param sites A list or a GRanges
#' @return A list of lists with sites and type
#' @keywords internal
#' @noRd
.spliceSiteGroups <- function(sites) {
    if (methods::is(sites, "GRangesList") ||
        (is.list(sites) && !is(sites, "GRanges"))) {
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

#' Read calls as a VCF object
#'
#' Read a path from disk, or return a VCF object as given.
#'
#' @param calls A CollapsedVCF or a file path
#' @return A VCF object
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

#' Score one donor or acceptor set against a VCF
#'
#' Score the MaxEntScan change for every site that overlaps a called SNV.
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
