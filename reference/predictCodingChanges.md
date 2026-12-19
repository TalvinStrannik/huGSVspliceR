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

  object of class `VCF`, or a character string giving the path to a VCF
  file.

- proteins:

  data.frame, or a character string giving the path to a tab-delimited
  table. This table should include six fields: i) transcript identifier,
  used for the join; ii) gene identifier; iii) protein identifier; iv)
  PDB identifier; v) UniProt Swiss-Prot identifier; vi) UniProt TrEMBL
  identifier.

- OrgDb:

  object of class `OrgDb`, the name of an OrgDb package, or a data.frame
  with columns `gene_id`, `ensembl` and `symbol`. An `OrgDb` is queried
  by Entrez gene id. Default value is `"org.Hs.eg.db"`.

- TxDb:

  object of class `TxDb`, or a character string giving the name of a
  TxDb package. Default value is `"TxDb.Hsapiens.UCSC.hg38.knownGene"`.

- genome:

  object of class `BSgenome` or `DNAStringSet`, or a character string
  giving the name of a BSgenome package. Default value is
  `"BSgenome.Hsapiens.UCSC.hg38"`.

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
from `OrgDb`. An `OrgDb` is queried by Entrez gene id. That is the gene
id stored by `TxDb.Hsapiens.UCSC.hg38.knownGene`. A TxDb that stores
Ensembl gene ids does not resolve symbols on this path. Pass a
data.frame with `gene_id`, `ensembl` and `symbol` to match those ids
directly. Transcript names come from `TxDb` and are matched in full.
Protein, PDB and UniProt identifiers are copied from columns 3 to 6 of
`proteins` where the transcript identifier in column 1 matches
`Ensembl_tx_names`. Multi-allelic records are expanded to one row per
ALT allele. `OrgDb`, `TxDb` and `genome` take the annotation object or
the name of the package that provides it. `genome` also takes a
`DNAStringSet` named by chromosome. `OrgDb` also takes a data.frame with
columns `gene_id`, `ensembl` and `symbol`. `gene_id` is matched to the
gene id on `TxDb`.

## See also

[`exportSnvsToVcf`](https://talvinstrannik.github.io/huGSVspliceR/reference/exportSnvsToVcf.md),
[`filterVariants`](https://talvinstrannik.github.io/huGSVspliceR/reference/filterVariants.md)

## Examples

``` r
if (requireNamespace("txdbmaker", quietly = TRUE)) {
    seq <- "ATGCCCAAAGGGAAAAAAAAA"
    genome <- Biostrings::DNAStringSet(c(chr1 = seq))
    txdb <- txdbmaker::makeTxDb(
        transcripts = data.frame(
            tx_id = 1L,
            tx_name = "TX1",
            tx_chrom = "chr1",
            tx_strand = "+",
            tx_start = 1L,
            tx_end = nchar(seq),
            gene_id = "GENE1"
        ),
        splicings = data.frame(
            tx_id = 1L,
            exon_rank = 1L,
            exon_start = 1L,
            exon_end = nchar(seq),
            cds_start = 1L,
            cds_end = nchar(seq)
        ),
        chrominfo = data.frame(
            chrom = "chr1",
            length = nchar(seq),
            is_circular = FALSE,
            genome = "toy"
        )
    )
    workDir <- tempfile("coding-")
    dir.create(workDir)
    writeLines(
        c(
            "##fileformat=VCFv4.2",
            sprintf("##contig=<ID=chr1,length=%s>", nchar(seq)),
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
            paste("chr1", 4L, ".", "C", "A", "10", "PASS", ".", sep = "\t")
        ),
        file.path(workDir, "coding.vcf")
    )
    predictCodingChanges(
        vcfFile = file.path(workDir, "coding.vcf"),
        proteins = data.frame(
            transcript_id = "TX1",
            gene_id = "GENE1",
            protein_id = "PROT1",
            pdb_id = "1ABC",
            swissprot = "P11111",
            trembl = "A0A111"
        ),
        OrgDb = data.frame(
            gene_id = "GENE1",
            ensembl = "ENSG00000000001",
            symbol = "TOY"
        ),
        TxDb = txdb,
        genome = genome
    )
}
#> 'select()' returned 1:1 mapping between keys and columns
#>   VARCODON.names REFAA VARAA     snv_id seqnames start end width strand snv_ref
#> 1              1     P     T chr1:4_C/A     chr1     4   4     1      +       C
#>   snv_alt snv_qual Ensembl_gene_IDs Entrez_gene_IDs HUGO_gene_symbols
#> 1       A       10  ENSG00000000001           GENE1               TOY
#>   Ensembl_tx_names SNV_CDS_loc ref_codon alt_codon protein_id pdb_id
#> 1              TX1           4       CCC       ACC      PROT1   1ABC
#>   uniprot.swissprot_id uniprot.trembl_id
#> 1               P11111            A0A111
```
