# Extract of splice site sequences from a reference genome

Extraction of splice site sequences from the reference genome.

## Usage

``` r
extractSpliceSiteSequences(spliceSites, genome = "BSgenome.Hsapiens.UCSC.hg38")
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

- genome:

  character string giving the name of the BSgenome data package to be
  used for reference sequence extraction. Default value is package
  BSgenome.Hsapiens.UCSC.hg38.

## Value

object of class DNAStringSet containing splice site sequences.

## Author

Vasily V. Grinev, Nadzeya A. Boyeva.

## Examples

``` r
if (requireNamespace("BSgenome.Hsapiens.UCSC.hg38", quietly = TRUE)) {
    coords <- GenomicRanges::GRanges("chr1:100000-100008:+")
    extractSpliceSiteSequences(spliceSites = coords)
}
#> DNAStringSet object of length 1:
#>     width seq                                               names               
#> [1]     9 CACTAAGCA                                         chr1:100000-10000...
```
