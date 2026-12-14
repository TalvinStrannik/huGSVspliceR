# Predict amino-acid changes for coding SNVs

Predict nonsynonymous amino-acid changes and attach gene, transcript and
protein identifiers.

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

  object of class `VCF`, or a character string giving the path of a VCF
  file.

- proteins:

  data.frame, or a character string giving the path of a tab-delimited
  table. This table should include six fields: i) transcript identifier,
  used for the join; ii) gene identifier; iii) protein identifier; iv)
  PDB identifier; v) UniProt Swiss-Prot identifier; vi) UniProt TrEMBL
  identifier.

- OrgDb:

  character string giving the name of an OrgDb package. Default value is
  `"org.Hs.eg.db"`.

- TxDb:

  character string giving the name of a TxDb package. Default value is
  `"TxDb.Hsapiens.UCSC.hg38.knownGene"`.

- genome:

  character string giving the name of a BSgenome package. Default value
  is `"BSgenome.Hsapiens.UCSC.hg38"`.

## Value

data.frame object of nonsynonymous substitutions with columns:

- VARCODON.names:

  names attached to the variant codon.

- REFAA:

  reference amino acid.

- VARAA:

  alternate amino acid.

- snv_id:

  variant identifier.

- seqnames:

  chromosome name.

- start:

  start coordinate.

- end:

  end coordinate.

- width:

  width of the variant.

- strand:

  strand.

- snv_ref:

  reference allele.

- snv_alt:

  alternate allele.

- snv_qual:

  QUAL value from the VCF.

- Ensembl_gene_IDs:

  Ensembl gene identifier.

- Entrez_gene_IDs:

  Entrez gene identifier.

- HUGO_gene_symbols:

  HGNC gene symbol.

- Ensembl_tx_names:

  transcript name.

- SNV_CDS_loc:

  position of the variant in the coding sequence.

- ref_codon:

  reference codon.

- alt_codon:

  alternate codon.

- protein_id:

  protein identifier from `proteins`.

- pdb_id:

  PDB identifier from `proteins`.

- uniprot.swissprot_id:

  UniProt Swiss-Prot identifier.

- uniprot.trembl_id:

  UniProt TrEMBL identifier.

## Details

[`VariantAnnotation::predictCoding`](https://rdrr.io/pkg/VariantAnnotation/man/predictCoding-methods.html)
places each SNV on the coding sequence. Rows with consequence
`nonsynonymous` are kept. Gene symbols and Ensembl gene identifiers come
from `OrgDb`. Transcript names come from `TxDb`. Protein, PDB and
UniProt identifiers are copied from columns 3 to 6 of `proteins` where
the transcript identifier in column 1 matches `Ensembl_tx_names`.
Multi-allelic records are expanded to one row per ALT allele.

## See also

[`exportSnvsToVcf`](https://talvinstrannik.github.io/huGSVspliceR/reference/exportSnvsToVcf.md),
[`filterVariants`](https://talvinstrannik.github.io/huGSVspliceR/reference/filterVariants.md)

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
#> Error in .reorderAaColumns(AAs): Coding annotation is missing columns: VARCODON.names
```
