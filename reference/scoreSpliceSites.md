# Score splice sites with MaxEntScan

Score donor or acceptor sequences with the MaxEntScan model in VarCon.

## Usage

``` r
scoreSpliceSites(sequences, siteType, alt = NULL)
```

## Arguments

- sequences:

  A `DNAStringSet`, or the path of a FASTA file. Names may be missing.
  `extractSpliceSiteSequences` returns a suitable object

- siteType:

  `5` for a donor or `3` for an acceptor

- alt:

  Optional alternate sequences, one for each reference sequence. `NULL`,
  the default, scores only `sequences`

## Value

A data.frame with `ss_id`, `ss_seq` and `max.ent_score`. When `alt` is
supplied, the columns `score_alt` and `delta` are added

## Details

A donor sequence (`siteType = 5`) is 9 nucleotides. An acceptor sequence
(`siteType = 3`) is 23 nucleotides. Only A, C, G and T are accepted.
`alt` is scored with the same model. `delta` is `score_alt` minus
`max.ent_score`. Duplicate rows are dropped. An unnamed `DNAStringSet`
is labelled `1`, `2`, and so on.

## Examples

``` r
if (requireNamespace("VarCon", quietly = TRUE)) {
    donor <- Biostrings::DNAStringSet(c(donor = "CAGGTAAGT"))
    scoreSpliceSites(sequences = donor, siteType = 5)
}
#>   ss_id    ss_seq max.ent_score
#> 1 donor CAGGTAAGT         10.86
```
