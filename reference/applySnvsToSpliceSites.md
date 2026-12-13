# Substitute SNVs into splice-site sequences

Replace the reference base at each overlapping SNV and return the
corrected sequence.

## Usage

``` r
applySnvsToSpliceSites(
  spliceSites,
  vcfFile,
  genome = "BSgenome.Hsapiens.UCSC.hg38"
)
```

## Arguments

- spliceSites:

  A `GRanges`, or the path of a tab-delimited file with columns
  `seqnames`, `start`, `end` and `strand`

- vcfFile:

  A `VCF` object or the path of a VCF file

- genome:

  A BSgenome, a DNAStringSet, or the name of a BSgenome package. Default
  value is `BSgenome.Hsapiens.UCSC.hg38`

## Value

A list with `annotation` and `sequences`. `annotation` is a data.frame
that includes `seq_original` and `seq_corrected`. `sequences` is a
`DNAStringSet` of the corrected sequences. `NULL` when nothing overlaps

## Details

Sites and VCF records are paired by overlap, ignoring strand. A site on
the minus strand is reverse-complemented before the substitution and
again afterwards, so both stored sequences stay on the genomic strand.
The function warns and returns `NULL` when nothing overlaps.
Multi-allelic records are expanded to one allele each.

## Examples

``` r
if (requireNamespace("BSgenome.Hsapiens.UCSC.hg38", quietly = TRUE)) {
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
    workDir <- tempdir()
    writeLines(
        c(
            "##fileformat=VCFv4.2",
            "##contig=<ID=chr1,length=248956422>",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
            paste("chr1", pos, ".", ref, alt, "10", "PASS", ".", sep = "\t")
        ),
        file.path(workDir, "splice.vcf")
    )
    applySnvsToSpliceSites(
        spliceSites = GenomicRanges::GRanges(
            "chr1:99995-100010:+",
            ss_id = "ss1",
            gene_id = "GENE1",
            transcript_id = "TX1"
        ),
        vcfFile = file.path(workDir, "splice.vcf")
    )
}
#> $annotation
#>   seqnames start    end width strand ss_id gene_id     seq_original
#> 1     chr1 99995 100010    16      +   ss1   GENE1 ACACTCACTAAGCACA
#>      seq_corrected transcript_id
#> 1 ACACTAACTAAGCACA           TX1
#> 
#> $sequences
#> DNAStringSet object of length 1:
#>     width seq                                               names               
#> [1]    16 ACACTAACTAAGCACA                                  chr1:99995-100010...
#> 
```
