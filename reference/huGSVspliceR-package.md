# huGSVspliceR: call SNVs and score their splice-site effect

Call single-nucleotide variants from A, C, G and T base counts and score
the change those variants make at annotated splice sites.

## Details

huGSVspliceR piles up A, C, G and T from a BAM file, calls SNVs with a
binomial test or an alternative statistical criterion, and scores the
overlapping splice sites with the MaxEntScan implementation in VarCon. A
classifier saved by SNPSimulatoR can be used in place of the statistical
test. Read trimming, alignment and GATK preprocessing are provided by
the companion package huGSVcalleR.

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
([ORCID](https://orcid.org/0009-0006-4382-1062))

Authors:

- Dzianis D. Sarnatski <denisiussarnatski@gmail.com>
  ([ORCID](https://orcid.org/0009-0006-4382-1062))

- Vasiliy V. Grinev <Grinev_vv@bsu.by>
  ([ORCID](https://orcid.org/0000-0001-9981-7333))

- Ilia M. Ilyushonak <ilyushonakin@bsu.by>
  ([ORCID](https://orcid.org/0000-0002-5377-366X))

- Liudmila S. Varaniuk

- Mikalai M. Yatskou <Yatskou@bsu.by>
  ([ORCID](https://orcid.org/0009-0008-9734-2096))

- Viktor V. Skakun <skakun@bsu.by>

Other contributors:

- Belarusian State University \[funder\]
