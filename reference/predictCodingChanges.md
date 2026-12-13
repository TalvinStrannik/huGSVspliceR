# Predict amino acid coding changes for single nucleotide variants

Prediction of amino acid coding changes for single nucleotide variants.

## Usage

``` r
predictCodingChanges(
  vcfFile,
  proteins,
  OrgDb = "org.Hs.eg.db",
  TxDb = "TxDb.Hsapiens.UCSC.hg38.knownGene",
  genome = "BSgenome.Hsapiens.UCSC.hg38"
)
```

## Arguments

- vcfFile:

  character string giving the name of input VCF file.

- proteins:

  character string giving the name of TXT file in tab-delimited format
  with protein coding annotations of Ensembl transcripts. This file must
  contains the following IDs: Ensembl transcript IDs, Ensembl gene IDs,
  Ensembl protein \_IDs, PDB IDs, UniProtKB/Swiss-Prot IDs and
  UniProtKB/TrEMBL IDs.

- OrgDb:

  character string giving the name of the OrgDb data package with genome
  wide annotations. Default value is package org.Hs.eg.db.

- TxDb:

  character string giving the name of the TxDb data package with
  transcriptome wide annotations. Default value is package
  TxDb.Hsapiens.UCSC.hg38.knownGene.

- genome:

  character string giving the name of the BSgenome data package to be
  used for reference sequence extraction. Default value is package
  BSgenome.Hsapiens.UCSC.hg38.

## Value

object of class data frame with predicted and annotated amino acid
coding changes for single nucleotide variants.

## Author

Vasily V. Grinev.

## Examples

``` r
ready <- all(vapply(
    c(
        "BSgenome.Hsapiens.UCSC.hg38",
        "org.Hs.eg.db",
        "TxDb.Hsapiens.UCSC.hg38.knownGene"
    ),
    requireNamespace,
    logical(1),
    quietly = TRUE
))
#> 
if (ready) {
    txdb <- getExportedValue(
        "TxDb.Hsapiens.UCSC.hg38.knownGene",
        "TxDb.Hsapiens.UCSC.hg38.knownGene"
    )
    genome <- getExportedValue(
        "BSgenome.Hsapiens.UCSC.hg38",
        "BSgenome.Hsapiens.UCSC.hg38"
    )
    cds <- GenomicFeatures::cdsBy(txdb, by = "tx")
    ok <- vapply(cds, function(gr) {
        as.character(BiocGenerics::strand(gr)[1]) == "+" &&
            sum(IRanges::width(gr)) >= 3
    }, logical(1))
    gr <- cds[[which(ok)[1]]]
    pos <- BiocGenerics::start(gr)[1]
    chr <- as.character(GenomicRanges::seqnames(gr)[1])
    chrLen <- unname(Seqinfo::seqlengths(genome)[chr])
    ref <- as.character(BSgenome::getSeq(
        genome,
        GenomicRanges::GRanges(chr, IRanges::IRanges(pos, pos))
    ))
    alt <- paste(setdiff(c("A", "C", "G", "T"), ref), collapse = ",")
    workDir <- tempdir()
    writeLines(
        c(
            "##fileformat=VCFv4.2",
            sprintf("##contig=<ID=%s,length=%s>", chr, chrLen),
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
            paste(chr, pos, ".", ref, alt, "10", "PASS", ".", sep = "\t")
        ),
        file.path(workDir, "coding.vcf")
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
        file = file.path(workDir, "proteins.txt"),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )
    predictCodingChanges(
        vcfFile = file.path(workDir, "coding.vcf"),
        proteins = file.path(workDir, "proteins.txt")
    )
}
#> 'select()' returned 1:1 mapping between keys and columns
#> 'select()' returned 1:1 mapping between keys and columns
#> 'select()' returned 1:1 mapping between keys and columns
#> Warning: 'optional' argument was ignored
#>           snv_id snv_ref snv_alt snv_qual seqnames start   end width strand
#> 1 chr1:65565_A/C       A       G       10     chr1 65565 65565     1      +
#>   Ensembl_gene_IDs Entrez_gene_IDs HUGO_gene_symbols Ensembl_tx_names
#> 1  ENSG00000186092           79501             OR4F5  ENST00000641515
#>   SNV_CDS_loc ref_codon alt_codon protein_id pdb_id uniprot.swissprot_id
#> 1           1       ATG       GTG                                       
#>   uniprot.trembl_id SNV_prot_loc ref_aa alt_aa
#> 1                              1      M      V
```
