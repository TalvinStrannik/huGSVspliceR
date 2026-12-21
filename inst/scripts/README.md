# Example and test files in inst/extdata

This note records where the files in `inst/extdata` come from, which
code rebuilds them, and under which terms the public NA12878 excerpt
may be redistributed.

## NA12878 chromosome 22 window

`na12878_chr22.bam`, `na12878_chr22.bam.bai`, `na12878_chr22.fa` and
`na12878_chr22.csv` are rebuilt by `prepare-package-data.R`.

The alignment is a window of the public 10x Genomics NA12878 phased BAM
on GRCh37:

https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/NA12878/10XGenomics/NA12878_phased_possorted_bam.bam

The matching index is the `.bai` file beside that BAM. The window is
`chr22:17038600-17039150`. Counts keep sites with total coverage of at
least 10, base quality 20 and mapping quality 20. The FASTA window is
taken from UCSC hg19 chromosome 22:

https://hgdownload.soe.ucsc.edu/goldenPath/hg19/chromosomes/chr22.fa.gz

The count table uses the sample name `NA12878`.

### Redistribution terms

Genome in a Bottle data are released without embargo. NIST asks users
to cite the dataset README and:

Zook JM, Catoe D, McDaniel J, et al. Extensive sequencing of seven
human genomes to characterize benchmark reference materials. Scientific
Data. 2016;3:160025. doi:10.1038/sdata.2016.25

NIST states that GIAB data may be reused freely:

https://www.nist.gov/programs-projects/faqs-genome-bottle

NIST data-use terms:

https://www.nist.gov/open/license

The 10x Genomics NA12878 files hosted on the GIAB FTP are the public
alignment used by Genome in a Bottle. The shipped BAM, FASTA and count
table are a small excerpt of those public files. Modified files should
say that they were cut from the public alignment, which this package
does in the vignette, `?pileupBaseCounts` and `prepare-package-data.R`.

## Bundled logistic regression

`log_reg.rds` is an `SNPModel` whose `model` is `log_reg`. The fit is a
binomial `glm` of `y ~ x_sum_norm + total`. The decision threshold is
0.5. The stored coefficients are:

- intercept: -6.27028664
- `x_sum_norm`: 74.49272361
- `total`: -0.02161019

The object matches `chr22Callers$log_reg` from SNPSimulatoR 0.99.0. The
[source script](https://github.com/TalvinStrannik/SNPSimulatoR/blob/2a2e0275d63432d455903148650adc2c5dabe5f1/inst/scripts/make-chr22-example.R)
in revision `2a2e027` rebuilds the caller:

1. Count the public 10x Genomics NA12878 BAM on GRCh37 chromosome 22
   at base quality 20 and mapping quality 20
2. Label SNP sites from the HG001 GRCh37 v4.2.1 benchmark
3. Draw a balanced non-SNP sample from the high-confidence regions
4. Fit the callers with `trainCallers(..., tune = TRUE, folds = 5, seed = 1)`

`trainCallers()` holds out 20 percent of each class. The `glm` stored
in `log_reg.rds` therefore has 5588 training rows, 2794 of each class.
The features are the non-reference fraction `x_sum_norm` and the site
coverage `total`. Prediction in huGSVspliceR uses
`stats::predict(..., type = "response")` and does not need SNPSimulatoR
to be installed.

To install this source revision from GitHub, run:

```r
BiocManager::install("TalvinStrannik/SNPSimulatoR@2a2e027")
```

To rebuild the training data and callers, run `Rscript
inst/scripts/make-chr22-example.R` from a checkout of that SNPSimulatoR
revision and install the rebuilt package. This step downloads the public
alignment, reference and benchmark data. From the huGSVspliceR root,
`Rscript inst/scripts/copy-log-reg.R` copies the installed caller into
`inst/extdata/log_reg.rds`.

The `glm` still stores its training frame. Scoring uses the
coefficients, not those rows.

## Toy test files

The `test*` files are synthetic fixtures written for the unit tests and
the help-page examples. They are not excerpts of a sequencing
experiment.

- `test.bam` and `test.bam.bai`: a coordinate-sorted BAM with one
  contig, `chr1` of length 1000, and four 20 bp reads named `read1` to
  `read4`. The reads start at 100, 200, 300 and 400. `read3` is on the
  reverse strand. Mapping quality is 60 except `read4`, which has 30
- `test_pileup.csv`: three sites, `chr1:100`, `chr1:200` and `chr1:300`,
  with reference bases A, C and G and small A/C/G/T counts
- `test_regions.txt`: one interval, `chr1:100-400`, plus strand
- `test_annotation.gtf`: two toy genes. `TX1` has exons `chr1:100-200`
  and `chr1:300-400` on the plus strand. `TX2` has one minus-strand exon
  `chr1:500-600`
- `test_eejs.txt`: two junctions, `chr1:100-200` plus strand with 10
  reads and `chr1:300-400` minus strand with 15 reads
- `test_truth.vcf`: SNVs at `chr1:100 A>G` and `chr1:200 C>T`
- `test_query.vcf`: SNVs at `chr1:100 A>G` and `chr1:300 G>A`

`make-test-data.R` rewrites the text fixtures. The BAM is a small
hand-built alignment with the header and reads listed above.
