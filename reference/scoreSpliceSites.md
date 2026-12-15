# Score splice sites with MaxEntScan

Score donor or acceptor sequences with the MaxEntScan model in the
package VarCon.

## Usage

``` r
scoreSpliceSites(sequences, siteType, alt = NULL)
```

## Arguments

- sequences:

  object of class `DNAStringSet`, or a character string giving the path
  to a FASTA file. Names may be missing.
  [`extractSpliceSiteSequences`](https://talvinstrannik.github.io/huGSVspliceR/reference/extractSpliceSiteSequences.md)
  returns a suitable object. Valid formats are `"fa"` and `"fasta"`.

- siteType:

  integer giving the splice-site type. `5` scores a donor. `3` scores an
  acceptor.

- alt:

  object of class `DNAStringSet`, or a character string giving the path
  to a FASTA file, with one alternate sequence for each reference
  sequence. Default value is `NULL`, which scores only `sequences`.

## Value

data.frame object with columns:

- ss_id:

  sequence identifier.

- ss_seq:

  splice-site sequence.

- max.ent_score:

  MaxEntScan score of `ss_seq`.

- score_alt:

  MaxEntScan score of the alternate sequence. Present when `alt` is
  supplied.

- delta:

  `score_alt` minus `max.ent_score`. Present when `alt` is supplied.

## Details

MaxEntScan scores how closely a sequence matches a splice-site motif. A
higher score is a stronger site. A donor sequence (`siteType = 5`) is 9
nucleotides. An acceptor sequence (`siteType = 3`) is 23 nucleotides.
Letters A, C, G and T are accepted. `alt` is scored with the same model.
`delta` is `score_alt` minus `max.ent_score`. Duplicate rows are
dropped. An unnamed `DNAStringSet` is labelled `1`, `2`, and so on.

## References

Yeo G., Burge C. B. (2004). Maximum entropy modeling of short sequence
motifs with applications to RNA splicing signals. Journal of
Computational Biology 11, 377-394.

## See also

[`extractSpliceSiteSequences`](https://talvinstrannik.github.io/huGSVspliceR/reference/extractSpliceSiteSequences.md),
[`applySnvsToSpliceSites`](https://talvinstrannik.github.io/huGSVspliceR/reference/applySnvsToSpliceSites.md),
[`summarizeSnvEffects`](https://talvinstrannik.github.io/huGSVspliceR/reference/summarizeSnvEffects.md)

## Examples

``` r
if (requireNamespace("VarCon", quietly = TRUE)) {
    donor <- Biostrings::DNAStringSet(c(donor = "CAGGTAAGT"))
    scoreSpliceSites(sequences = donor, siteType = 5)
}
#>   ss_id    ss_seq max.ent_score
#> 1 donor CAGGTAAGT         10.86
```
