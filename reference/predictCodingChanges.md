# Predict amino-acid changes for coding SNVs

Annotate nonsynonymous substitutions with gene, transcript and protein
identifiers.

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

  A `VCF` object or the path of a VCF file

- proteins:

  A data.frame or the path of a tab-delimited table. The first column is
  the transcript identifier used for the join. Columns 3 to 6 are the
  protein identifier, the PDB identifier and the two UniProt identifiers

- OrgDb:

  Name of an OrgDb package. Default value is `org.Hs.eg.db`

- TxDb:

  Name of a TxDb package. Default value is
  `TxDb.Hsapiens.UCSC.hg38.knownGene`

- genome:

  Name of a BSgenome package. Default value is
  `BSgenome.Hsapiens.UCSC.hg38`

## Value

A data.frame of nonsynonymous substitutions. Columns include the SNV,
the reference and alternate codon and amino acid, and the gene,
transcript and protein identifiers

## Details

[`VariantAnnotation::predictCoding`](https://rdrr.io/pkg/VariantAnnotation/man/predictCoding-methods.html)
places each SNV on the coding sequence. Only rows with consequence
`nonsynonymous` are kept. Gene symbols and Ensembl gene identifiers come
from `OrgDb`. Transcript names come from `TxDb`. Protein, PDB and
UniProt identifiers are copied from `proteins` when the transcript
identifier matches the first column of that table. Multi-allelic records
are expanded to one row per ALT allele.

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
