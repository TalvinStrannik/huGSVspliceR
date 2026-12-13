# Filter of single nucleotide variations

This function performs multi-stage filtering of single nucleotide
variations given in the standard VCF format. It supports VCF files
produced by the callers in this package. Depth and heterozygosity
filters are applied when the corresponding INFO field is present.

## Usage

``` r
filterVariants(
  vcfFile,
  regions = NULL,
  depth = 1,
  minAlleleFraction = NULL,
  score = NULL,
  minHeterozygosity = 0,
  minAlleleHeterozygosity = 0,
  index = FALSE,
  file = NULL
)
```

## Arguments

- vcfFile:

  character string giving the name of input VCF file.

- regions:

  character string specifying the name of the tab-delimited TXT file
  containing coordinates of genomic location(-s) of interest. The
  default value is NULL. If so, this file must contains the following
  four fields: i) seqnames - the name of chromosome or scaffold with
  prefix "chr"; ii) start - start coordinate of genomic interval of
  interest; iii) end - end coordinate of genomic interval of
  interest; iv) strand - (optionally) strand information about genomic
  interval of interest. TXT file with genomic location(-s) must be in
  working directory.

- depth:

  integer value giving the threshold for the minimum sequencing depth
  (DP field). Default value is 1.

- minAlleleFraction:

  numeric value that specifies the threshold for the variant allele
  frequency calculated from the AD field (GENO). Default value is NULL.

- score:

  numeric value that specifies the threshold for the QUAL field. Default
  value is NULL.

- minHeterozygosity:

  numeric value that specifies the threshold for the total
  heterozygosity calculated by the fields MMsum and DP. Default value is
  0.

- minAlleleHeterozygosity:

  numeric value that specifies the threshold for the heterozygosity of
  first alternative allele calculated by the fields MM and DP. Default
  value is 0.

- index:

  logical argument, whether to bgzip the output file and generate a
  tabix index. Used only when `file` is not `NULL`.

- file:

  character string giving the path of the filtered VCF file. `NULL`, the
  default, does not write a file.

## Value

A `CollapsedVCF` with the variants that passed the filters. When `file`
is not `NULL`, that object is also written.

## Author

Vasily V. Grinev.

## Examples

``` r
ex <- system.file("extdata", package = "huGSVspliceR")
workDir <- tempdir()
file.copy(
    file.path(ex, "test_truth.vcf"),
    file.path(workDir, "test.vcf"),
    overwrite = TRUE
)
#> [1] TRUE
filterVariants(
    vcfFile = file.path(workDir, "test.vcf"),
    depth = 5
)
#> class: CollapsedVCF 
#> dim: 2 0 
#> rowRanges(vcf):
#>   GRanges with 5 metadata columns: paramRangeID, REF, ALT, QUAL, FILTER
#> info(vcf):
#>   DataFrame with 1 column: DP
#> info(header(vcf)):
#>       Number Type    Description
#>    DP 1      Integer Read Depth 
#> geno(vcf):
#>   List of length 0: 
```
