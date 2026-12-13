# Introduce single nucleotide variant(-s) to splice site(-s)

Introduction of single nucleotide variant(-s) into the splice site
sequence(-s).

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

  genomic coordinates of 5' or 3' splice sites. It can be the name of
  object of class GRanges (as output of
  extractSpliceSitesFromJunctions() or extractSpliceSitesFromGtf()
  function) or tab-delimited TXT file with the following fields: i)
  seqnames - name of chromosome or scaffold with prefix "chr"; ii)
  start - start coordinate of splice site; iii) end - end coordinate of
  splice site; iv) strand - strand information about splice site; v-...)
  ... - (optionally) any metadata. If TXT file, it should be in work
  directory.

- vcfFile:

  character string giving the name of input VCF file.

- genome:

  character string giving the name of the BSgenome data package to be
  used for reference sequence extraction. Default value is package
  BSgenome.Hsapiens.UCSC.hg38.

## Value

object of class list containing extended data frame with splice sites
and DNAStringSet with corrected splice site sequences.

## Author

Vasily V. Grinev, Nadzeya A. Boyeva.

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
