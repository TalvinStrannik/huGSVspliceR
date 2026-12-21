# Make a site table from a table or a file

Make a one-sample site table from a data.frame or a count file.

## Usage

``` r
makeSiteTable(data, sample = "sample")
```

## Arguments

- data:

  data.frame, a character string giving the path to a delimited count
  file, or an object of class `RangedSummarizedExperiment`. The table
  should include six mandatory fields: i) `position` - genomic position
  in the form `chrZ:coordinate`; ii) `reference` - reference base; iii)
  `A` - count of A; iv) `C` - count of C; v) `G` - count of G; vi) `T` -
  count of T.

- sample:

  character string giving the sample name stored as the single column
  name. Ignored when `data` is already a one-sample site table. Default
  value is `"sample"`.

## Value

object of class `RangedSummarizedExperiment`. Assays:

- A:

  count of base A.

- C:

  count of base C.

- G:

  count of base G.

- T:

  count of base T.

The `reference` column of `rowData` is the reference base. Further
columns of the input table are kept in `rowData`.

## Details

`position` has the form `chrZ:coordinate`. A table may use `seqnames`
and `start` instead of `position`. An existing site table is returned in
the same shape. This constructor supports one sample at a time: the A,
C, G and T assays of a `RangedSummarizedExperiment` must each have
exactly one column. For multi-sample input, subset to one column and
process each sample separately.

[`pileupBaseCounts`](https://talvinstrannik.github.io/huGSVspliceR/reference/pileupBaseCounts.md)
already returns this object. Counting and calling use the
`RangedSummarizedExperiment` this constructor returns.

## See also

[`pileupBaseCounts`](https://talvinstrannik.github.io/huGSVspliceR/reference/pileupBaseCounts.md),
[`callSnvs`](https://talvinstrannik.github.io/huGSVspliceR/reference/callSnvs.md)

## Examples

``` r
sites <- data.frame(
    position = c("chr1:1", "chr1:2"),
    reference = c("A", "C"),
    A = c(8L, 1L),
    C = c(1L, 9L),
    G = c(0L, 0L),
    T = c(0L, 0L),
    stringsAsFactors = FALSE
)
makeSiteTable(sites)
#> class: RangedSummarizedExperiment 
#> dim: 2 1 
#> metadata(0):
#> assays(4): A C G T
#> rownames(2): chr1:1 chr1:2
#> rowData names(1): reference
#> colnames(1): sample
#> colData names(0):
```
