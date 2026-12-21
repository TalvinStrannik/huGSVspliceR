# huGSVspliceR: call SNVs and score their splice-site effect

Call the single-nucleotide variants from the A, C, G and T base counts
and score the effect of those variants on annotated splice sites of the
human genome.

## Details

The prefix hu marks the human genome. A donor splice site is the
exon-intron boundary at the start of an intron. An acceptor splice site
is the intron-exon boundary at the end of that intron. huGSVspliceR
links each called variant to the splice site it overlaps and reports the
MaxEntScan score before and after the substitution. MaxEntScan scores
how closely a short sequence matches a splice-site motif. The counting
function piles up A, C, G and T from a BAM file. Calling uses an exact
binomial test by default. An exact Poisson test, Fisher's exact test, a
Shannon entropy score and the reference-read fraction are alternatives.
A classifier saved by the package SNPSimulatoR can be used in place of
the statistical test. MaxEntScan scores are computed by the package
VarCon. Trimming of low-quality read ends, alignment and GATK
preprocessing are provided by the companion package huGSVcalleR.

## See also

[`pileupBaseCounts`](https://talvinstrannik.github.io/huGSVspliceR/reference/pileupBaseCounts.md),
[`makeSiteTable`](https://talvinstrannik.github.io/huGSVspliceR/reference/makeSiteTable.md),
[`callSnvs`](https://talvinstrannik.github.io/huGSVspliceR/reference/callSnvs.md),
[`exportSnvsToVcf`](https://talvinstrannik.github.io/huGSVspliceR/reference/exportSnvsToVcf.md),
[`filterVariants`](https://talvinstrannik.github.io/huGSVspliceR/reference/filterVariants.md),
[`benchmarkVariants`](https://talvinstrannik.github.io/huGSVspliceR/reference/benchmarkVariants.md),
[`extractSpliceSitesFromGtf`](https://talvinstrannik.github.io/huGSVspliceR/reference/extractSpliceSitesFromGtf.md),
[`extractSpliceSitesFromJunctions`](https://talvinstrannik.github.io/huGSVspliceR/reference/extractSpliceSitesFromJunctions.md),
[`extractSpliceSiteSequences`](https://talvinstrannik.github.io/huGSVspliceR/reference/extractSpliceSiteSequences.md),
[`applySnvsToSpliceSites`](https://talvinstrannik.github.io/huGSVspliceR/reference/applySnvsToSpliceSites.md),
[`scoreSpliceSites`](https://talvinstrannik.github.io/huGSVspliceR/reference/scoreSpliceSites.md),
[`summarizeSnvEffects`](https://talvinstrannik.github.io/huGSVspliceR/reference/summarizeSnvEffects.md),
[`predictCodingChanges`](https://talvinstrannik.github.io/huGSVspliceR/reference/predictCodingChanges.md),
[`loadSnvModel`](https://talvinstrannik.github.io/huGSVspliceR/reference/loadSnvModel.md)

## Author

**Maintainer**: Dzianis D. Sarnatski <denisiussarnatski@gmail.com>
([ORCID](https://orcid.org/0009-0006-4382-1062)) \[copyright holder\]

Authors:

- Dzianis D. Sarnatski <denisiussarnatski@gmail.com>
  ([ORCID](https://orcid.org/0009-0006-4382-1062)) \[copyright holder\]

- Vasily V. Grinev <Grinev_vv@bsu.by>
  ([ORCID](https://orcid.org/0000-0001-9981-7333)) \[copyright holder\]

- Ilia M. Ilyushonak <ilyushonakin@bsu.by>
  ([ORCID](https://orcid.org/0000-0002-5377-366X))

- Liudmila S. Varaniuk

- Mikalai M. Yatskou <Yatskou@bsu.by>
  ([ORCID](https://orcid.org/0009-0008-9734-2096)) \[copyright holder\]

- Viktor V. Skakun <skakun@bsu.by>

Other contributors:

- Belarusian State University \[funder\]
