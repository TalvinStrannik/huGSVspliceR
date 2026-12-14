# Apply SNVs to splice-site sequences

Apply each overlapping SNV to the reference splice-site sequence.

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

  object of class `GRanges`, or a character string giving the path of a
  tab-delimited file. This file should include four mandatory fields: i)
  `seqnames` - chromosome name; ii) `start` - start coordinate; iii)
  `end` - end coordinate; iv) `strand` - strand. Valid format is
  `"txt"`.

- vcfFile:

  object of class `VCF`, or a character string giving the path of a VCF
  file.

- genome:

  object of class `BSgenome` or `DNAStringSet`, or a character string
  giving the name of a BSgenome package. Default value is
  `"BSgenome.Hsapiens.UCSC.hg38"`.

## Value

list with the corrected sites. `NULL` when nothing overlaps.

- annotation:

  data.frame object. Columns copied from `spliceSites` are kept, then
  `seq_original` (reference splice-site sequence) and `seq_corrected`
  (sequence after the substitution).

- sequences:

  object of class `DNAStringSet` with the corrected sequences. Names
  have the form `chr:start-end_str+`.

## Details

Sites and VCF records are paired by overlap, ignoring strand. A site on
the minus strand is reverse-complemented before the substitution and
again afterwards, so both stored sequences stay on the genomic strand.
The function warns and returns `NULL` when nothing overlaps.
Multi-allelic records are expanded to one allele each.

## See also

[`extractSpliceSiteSequences`](https://talvinstrannik.github.io/huGSVspliceR/reference/extractSpliceSiteSequences.md),
[`scoreSpliceSites`](https://talvinstrannik.github.io/huGSVspliceR/reference/scoreSpliceSites.md),
[`summarizeSnvEffects`](https://talvinstrannik.github.io/huGSVspliceR/reference/summarizeSnvEffects.md)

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
#>   seqnames start    end width strand ss_id gene_id transcript_id
#> 1     chr1 99995 100010    16      +   ss1   GENE1           TX1
#>       seq_original    seq_corrected
#> 1 ACACTCACTAAGCACA ACACTAACTAAGCACA
#> 
#> $sequences
#> DNAStringSet object of length 1:
#>     width seq                                               names               
#> [1]    16 ACACTAACTAAGCACA                                  chr1:99995-100010...
#> 
```
