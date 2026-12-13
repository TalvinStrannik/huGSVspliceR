# huGSVspliceR: call SNVs and score their splice-site effect

Call single-nucleotide variants from base counts and report how those
variants change annotated splice sites.

## Details

huGSVspliceR counts A, C, G and T from a BAM file, calls SNVs with an
binomial test or an alternative statistical criterion, and scores the
overlapping splice sites with the MaxEntScan implementation in VarCon. A
classifier saved by SNPSimulatoR can be used in place of the statistical
test. Read trimming, alignment and GATK preprocessing live in the
companion package huGSVcalleR.

## See also

Useful links:

- <https://github.com/TalvinStrannik/huGSVspliceR>

- <https://talvinstrannik.github.io/huGSVspliceR/>

- Report bugs at <https://github.com/TalvinStrannik/huGSVspliceR/issues>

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
