# Apply SNVs to splice-site sequences

Apply each of the overlapping SNVs to the reference splice-site
sequence.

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

  object of class `GRanges`, or a character string giving the path to a
  tab-delimited file. This file should include four mandatory fields: i)
  `seqnames` - chromosome name; ii) `start` - start coordinate; iii)
  `end` - end coordinate; iv) `strand` - strand. Valid format is
  `"txt"`.

- vcfFile:

  object of class `VCF`, or a character string giving the path to a VCF
  file.

- genome:

  object of class `BSgenome` or `DNAStringSet`, or a character string
  giving the name of a BSgenome package. Default value is
  `"BSgenome.Hsapiens.UCSC.hg38"`.

## Value

object of class `GRanges` with the overlapping sites. An empty `GRanges`
is returned when nothing overlaps. Metadata columns copied from
`spliceSites` are kept, then:

- seq_original:

  `DNAStringSet` with the reference splice-site sequence.

- seq_corrected:

  `DNAStringSet` with the sequence after the substitution.

## Details

Sites and VCF records are paired by overlap, ignoring strand. A site on
the minus strand is reverse-complemented before the substitution and
again afterwards, so both stored sequences stay on the genomic strand.
The function warns and returns an empty `GRanges` when nothing overlaps.
Multi-allelic records are expanded to one allele each.

## See also

[`extractSpliceSiteSequences`](https://talvinstrannik.github.io/huGSVspliceR/reference/extractSpliceSiteSequences.md),
[`scoreSpliceSites`](https://talvinstrannik.github.io/huGSVspliceR/reference/scoreSpliceSites.md),
[`summarizeSnvEffects`](https://talvinstrannik.github.io/huGSVspliceR/reference/summarizeSnvEffects.md)

## Examples

``` r
genome <- Biostrings::DNAStringSet(
    c(chr1 = paste(rep("ACGT", 30), collapse = ""))
)
ref <- substr(as.character(genome[["chr1"]]), 12L, 12L)
alt <- setdiff(c("A", "C", "G", "T"), ref)[1]
workDir <- tempfile("splice-")
dir.create(workDir)
writeLines(
    c(
        "##fileformat=VCFv4.2",
        "##contig=<ID=chr1,length=120>",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
        paste("chr1", 12L, ".", ref, alt, "10", "PASS", ".", sep = "\t")
    ),
    file.path(workDir, "splice.vcf")
)
applySnvsToSpliceSites(
    spliceSites = GenomicRanges::GRanges(
        "chr1:10-18:+",
        ss_id = "ss1",
        gene_id = "GENE1",
        transcript_id = "TX1"
    ),
    vcfFile = file.path(workDir, "splice.vcf"),
    genome = genome
)
#> GRanges object with 1 range and 5 metadata columns:
#>       seqnames    ranges strand |       ss_id     gene_id transcript_id
#>          <Rle> <IRanges>  <Rle> | <character> <character>   <character>
#>   [1]     chr1     10-18      + |         ss1       GENE1           TX1
#>         seq_original  seq_corrected
#>       <DNAStringSet> <DNAStringSet>
#>   [1]      CGTACGTAC      CGAACGTAC
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome; no seqlengths
```
