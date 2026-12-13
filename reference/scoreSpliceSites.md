# Score of splice sites

Scoring of the splice sites according to MaxEntScan models which are
available at http://hollywood.mit.edu/burgelab/maxent or
https://github.com/matthdsm/MaxEntScan.

## Usage

``` r
scoreSpliceSites(sequences, siteType, alt = NULL)
```

## Arguments

- sequences:

  splice site sequences in FASTA format. It can be the name of object of
  class DNAStringSet (as output, for example, of
  extractSpliceSiteSequences() function) or standard FA/FASTA file.

- siteType:

  integer value 5 or 3 for define of donor or acceptor splice sites,
  respectively.

- alt:

  Optional alternate-allele sequences of the same length as `sequences`.
  When supplied, the result also contains `score_alt` and `delta`

## Value

object of class data frame containing three fields: IDs of splice sites,
splice site sequences and MaxEntScan scores.

## Author

Vasily V. Grinev, Nadzeya A. Boyeva.

## Examples

``` r
if (requireNamespace("VarCon", quietly = TRUE)) {
    donor <- Biostrings::DNAStringSet(c(donor = "CAGGTAAGT"))
    scoreSpliceSites(sequences = donor, siteType = 5)
}
#>   ss_id    ss_seq max.ent_score
#> 1 donor CAGGTAAGT         10.86
```
