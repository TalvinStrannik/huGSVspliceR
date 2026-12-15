# The huGSVspliceR package: User's manual

Abstract

huGSVspliceR calls the single-nucleotide variants from the A, C, G and T
coverage of a human genome and scores the effect of those variants on
annotated splice sites. The effect is the change in the MaxEntScan
score. Splice sites are the donor and acceptor ends of introns. They
come from exons or from exon-exon junctions.

This document describes the usage of the functions integrated in the
package and is meant to be a reference document for the end user.

The huGSVspliceR package is version 0.99.0, and the structure of its
functions may still change. Please report potential bugs and
incompatibilities to <denisiussarnatski@gmail.com>.

## Why this package

VariantAnnotation stores variants, Rsamtools piles up reads,
VariantTools and deepSNV call variants, and the package VarCon scores a
donor or an acceptor with MaxEntScan. MaxEntScan is a number for how
closely a short DNA sequence matches a splice-site motif. A higher score
is a stronger site. huGSVspliceR joins a called base to the splice site
it overlaps. It reports the MaxEntScan score of that site before and
after the base is written in. On the common human donor sequence
`CAGGTAAGT` the reference score is 10.86. The same model on `CACGTAAGT`
returns the score after the third base changes, and `delta` is the
difference.
[`callSnvs()`](https://talvinstrannik.github.io/huGSVspliceR/reference/callSnvs.md)
calls the variant whose base is written into the site. The default is an
exact binomial test of the non-reference count. An exact Poisson test,
Fisher’s exact test, a Shannon entropy score and the bundled logistic
regression are further ways to make that choice. Trimming of low-quality
read ends, alignment and GATK preprocessing stay in the companion
package [huGSVcalleR](https://github.com/TalvinStrannik/huGSVcalleR).

The package is aimed at human whole-genome or targeted DNA sequencing.
The default reference is `BSgenome.Hsapiens.UCSC.hg38`. Another genome
can be passed as a `BSgenome` or as a `DNAStringSet`.
`canonicalOnly = TRUE` keeps chromosomes 1-22, X, Y, M and MT.

The alignment in this manual is a window of the public 10x Genomics
NA12878 BAM, GRCh37 chromosome 22, positions 17038600-17039146. This
stretch has heterozygous sites at which about half the reads disagree
with the reference. Base quality and mapping quality are at least 20,
and coverage is at least 10. The full BAM is several gigabytes, so the
package ships only this limited window, its index and the matching
reference bases. `inst/scripts/prepare-package-data.R` rebuilds them
from `NA12878_phased_possorted_bam.bam` at
<https://ftp.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/NA12878/10XGenomics/>.
The window does not contain a splice junction, so the splice-site
section uses a two-exon gene typed below. Argument details are in the
help pages.

## Installing and loading the package

``` r

if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}
BiocManager::install("huGSVspliceR")
BiocManager::install("BSgenome.Hsapiens.UCSC.hg38")
```

``` r

library("huGSVspliceR")
```

## Counting nucleotide bases from a BAM file

[`pileupBaseCounts()`](https://talvinstrannik.github.io/huGSVspliceR/reference/pileupBaseCounts.md)
piles up A, C, G and T nucleotide coverage in `bamFile`. `gr` indicates
where to count. `"SeqInfo"` means every contig in the BAM header, a
`GRanges` is an explicit interval, and any other character value is the
path to a region file. The call below passes the chromosome 22 window.
`canonicalOnly = TRUE` keeps chromosomes 1-22, X, Y, M and MT and drops
other contigs. `baseq` is the minimum base quality and `mapq` is the
minimum mapping quality. Both are set to 20 by default. `coverage` drops
sites below that depth. `genome` supplies the reference base at each
genomic position. `threads` is the number of pileup workers. The FASTA
shipped with the package holds only the window, so those bases are
placed at the coordinate stored in the sequence name. The return value
is a one-sample site table. The four assays are the base counts.

``` r

fa <- system.file("extdata", "na12878_chr22.fa", package = "huGSVspliceR")
window <- Biostrings::readDNAStringSet(fa)
parts <- strsplit(sub("^chr22:", "", names(window)), "-", fixed = TRUE)[[1]]
winStart <- as.integer(parts[[1]])
winEnd <- as.integer(parts[[2]])
reference <- Biostrings::DNAStringSet(setNames(
    paste0(paste(rep("N", winStart - 1L), collapse = ""), as.character(window)),
    "chr22"
))
bam <- system.file("extdata", "na12878_chr22.bam", package = "huGSVspliceR")
counted <- pileupBaseCounts(
    bamFile = bam,
    gr = GenomicRanges::GRanges("chr22", IRanges::IRanges(winStart, winEnd)),
    canonicalOnly = TRUE,
    baseq = 20,
    mapq = 20,
    coverage = 10,
    genome = reference,
    threads = 1
)
counted
#> class: RangedSummarizedExperiment 
#> dim: 539 1 
#> metadata(0):
#> assays(4): A C G T
#> rownames(539): chr22:17038600 chr22:17038601 ... chr22:17039143
#>   chr22:17039146
#> rowData names(1): reference
#> colnames(1): na12878_chr22
#> colData names(0):
```

On a full experiment, supply the BAM path and
`genome = "BSgenome.Hsapiens.UCSC.hg38"`. Leave `gr` at its default,
`"SeqInfo"`, to scan the whole header. See
[`?pileupBaseCounts`](https://talvinstrannik.github.io/huGSVspliceR/reference/pileupBaseCounts.md)
for the remaining arguments.

## Site table

[`pileupBaseCounts()`](https://talvinstrannik.github.io/huGSVspliceR/reference/pileupBaseCounts.md)
returns a site table.
[`makeSiteTable()`](https://talvinstrannik.github.io/huGSVspliceR/reference/makeSiteTable.md)
makes one from a count file or a `data.frame` that is not yet that
object. The file below is a site table for that same window. Its columns
are `position` (`chrZ:coordinate`), `reference`, `A`, `C`, `G` and `T`.
`sample` is stored as the column name.

``` r

sites <- makeSiteTable(
    system.file("extdata", "na12878_chr22.csv", package = "huGSVspliceR"),
    sample = "NA12878"
)
sites
#> class: RangedSummarizedExperiment 
#> dim: 539 1 
#> metadata(0):
#> assays(4): A C G T
#> rownames(539): chr22:17038600 chr22:17038601 ... chr22:17039143
#>   chr22:17039146
#> rowData names(1): reference
#> colnames(1): NA12878
#> colData names(0):
```

## Calling

[`callSnvs()`](https://talvinstrannik.github.io/huGSVspliceR/reference/callSnvs.md)
calls a single-nucleotide variant on each row. `criteria` selects the
score:

- `binomial`, the default, is the exact test of the binomial
  distribution for the non-reference count. The null is
  `Binomial(depth, rate)` and the value is the upper tail.
- `poisson` is the exact Poisson test of that count. The null mean is
  `depth * rate` and the value is the upper tail.
- `fisher` is Fisher’s exact test of that count against an integer error
  sample whose alternate fraction is `rate`. That sample is calculated
  from `rate`. The value is the upper tail. A site with no alternate
  read returns 1.
- All three use `rate` as the probability that one read does not match
  the reference. The default is `0.001`.
- `entropy` is the Shannon entropy of the A, C, G and T fractions. The
  statistic is `2 * depth * entropy`, and the value is the upper tail of
  a chi-square with 4 degrees of freedom, one per base. A single base
  has p-value 1. A mixture has a p-value below 1.
- `counting` stores the fraction of reads that matches the reference. It
  is not a p-value.
- `ml` uses a classifier saved by the package SNPSimulatoR. That call is
  below.

The size of the Fisher error sample is described on the help page
[`?callSnvs`](https://talvinstrannik.github.io/huGSVspliceR/reference/callSnvs.md).

`adjust = "BH"` is the Benjamini-Hochberg correction. It adds a
`p_adjust` column for the binomial, poisson, fisher and entropy tests.
`adjust = "none"` keeps the raw p-values. Counting and the classifier
are not p-values, so they are not adjusted. `file` is an optional VCF
path. The table is returned either way.

``` r

called <- callSnvs(
    sites,
    criteria = "binomial",
    rate = 0.001,
    adjust = "BH"
)
significant <- as.vector(
    SummarizedExperiment::rowData(called)$p_adjust
) < 0.05
sum(significant)
#> [1] 27
head(SummarizedExperiment::rowData(called)[significant, ])
#> DataFrame with 6 rows and 3 columns
#>                     reference     binomial     p_adjust
#>                <DNAStringSet>    <numeric>    <numeric>
#> chr22:17038630              G 1.75027e-107 9.43394e-105
#> chr22:17038636              G  2.71338e-83  3.65627e-81
#> chr22:17038638              G  5.79393e-99  1.56147e-96
#> chr22:17038642              G  5.91467e-16  1.38609e-14
#> chr22:17038646              C  5.17458e-98  9.29700e-96
#> chr22:17038671              G  4.03079e-57  2.71575e-55
```

The call above is the default: a binomial test at `rate = 0.001`, with
Benjamini-Hochberg correction. Most counted sites have no non-reference
read, so the binomial p-value is 1. Twenty-seven sites stay below p =
0.05 after correction across the window.

`criteria = "ml"` uses a logistic regression saved by the package
SNPSimulatoR. `model = "log_reg"` is the default. It loads
`inst/extdata/log_reg.rds`, fitted on NA12878 chromosome 22 pileups. The
regression processes the reference-read fraction and the depth.
[`loadSnvModel()`](https://talvinstrannik.github.io/huGSVspliceR/reference/loadSnvModel.md)
loads that file, or any other `SNPModel`, and the object can be passed
as `model`.

`ML_Probability` is the probability that the site is a variant.
`ML_Prediction` is the class label: 1 when the probability is at least
the threshold stored in the model, 0.5 for this caller, and 0 otherwise.
`probability = TRUE` copies the probability into `ML_Prediction` as
well. The default is `FALSE`, so the class label is not the probability.

``` r

model <- loadSnvModel(system.file(
    "extdata", "log_reg.rds", package = "huGSVspliceR"
))
ml <- callSnvs(sites, criteria = "ml", model = model)
scores <- SummarizedExperiment::rowData(ml)
sum(scores$ML_Prediction == 1)
#> [1] 26
near <- order(abs(scores$ML_Probability - 0.5))
head(scores[near, c("ML_Probability", "ML_Prediction")])
#> DataFrame with 6 rows and 2 columns
#>                ML_Probability ML_Prediction
#>                     <numeric>     <integer>
#> chr22:17038642      0.3406000             0
#> chr22:17039146      0.7236988             1
#> chr22:17038855      0.0455107             0
#> chr22:17038917      0.0400471             0
#> chr22:17039033      0.0335797             0
#> chr22:17038920      0.0285119             0
```

Twenty-six sites are called. The rows in this example are the ones
closest to the threshold: one just above 0.5 and the next ones below it.

## VCF, filtering and benchmark

[`exportSnvsToVcf()`](https://talvinstrannik.github.io/huGSVspliceR/reference/exportSnvsToVcf.md)
exports scored sites to a `CollapsedVCF` object. `file` writes that
object to a VCF file when it is set. Sites with no alternate read are
omitted. `score` names the column written into `QUAL`. A p-value column
(for `entropy`, `binomial`, `poisson`, `fisher` or `p_adjust`) is
written as `-10 * log10(p)`. A p-value of 0 is written as 1000.
[`callSnvs()`](https://talvinstrannik.github.io/huGSVspliceR/reference/callSnvs.md)
uses the same encoding when `file` is set. `phred = TRUE` turns a
probability between 0 and 1, such as `ML_Probability`, into
`-10 * log10(1 - p)`. `counting` is the reference-read fraction and is
copied as that fraction. `phred = FALSE` copies a probability or a class
label. `file` writes the VCF when it is set.

[`filterVariants()`](https://talvinstrannik.github.io/huGSVspliceR/reference/filterVariants.md)
filters records by region, score, depth and allele fraction. `depth` is
the minimum `DP`. `score` is the minimum `QUAL`. `minHeterozygosity`
thresholds `MMsum / DP`, and `minAlleleHeterozygosity` thresholds
`MM / DP`, when those INFO fields are present. `minAlleleFraction`
thresholds the allele fraction from the `AD` genotype field. A filter
that needs a missing field is skipped. `regions` is a `GRanges` or the
path to an interval file. `index = TRUE` bgzips the file written by
`file` and builds a tabix index.

The call set written below is the binomial calls that pass the
correction. These records have no sample genotypes, so the variant
fields are shown as a table. `depth = 40` keeps the deeper records and
drops the shallower ones.

``` r

vcf <- exportSnvsToVcf(
    called[significant], score = "binomial"
)
kept <- filterVariants(vcfFile = vcf, depth = 40)
S4Vectors::DataFrame(
    pos = BiocGenerics::start(kept),
    REF = as.character(VariantAnnotation::ref(kept)),
    ALT = vapply(
        VariantAnnotation::alt(kept),
        function(allele) paste(as.character(allele), collapse = ","),
        character(1)
    ),
    DP = VariantAnnotation::info(kept)$DP
)
#> DataFrame with 10 rows and 4 columns
#>          pos         REF         ALT        DP
#>    <integer> <character> <character> <integer>
#> 1   17038630           G           A        98
#> 2   17038636           G           A        91
#> 3   17038638           G           A        86
#> 4   17038642           G           T        89
#> 5   17038646           C           T        79
#> 6   17038671           G           A        45
#> 7   17038766           C           T        41
#> 8   17038798           T           G        44
#> 9   17038816           G           C        46
#> 10  17038834           G           A        40
```

[`benchmarkVariants()`](https://talvinstrannik.github.io/huGSVspliceR/reference/benchmarkVariants.md)
benchmarks called variants against a truth set. Records match on
chromosome, position, REF and ALT. `refVcf` is the truth set and
`queryVcf` is the call set. Each one is a `VCF` object or a path.
`nPositions` is how many sites could have been called. True negatives
are that number minus true positives, false positives and false
negatives, and `MCC` is the Matthews correlation coefficient. Without
`nPositions`, `TN` and `MCC` are `NA`. `featureTable = TRUE` adds the
per-site label, and `file` writes that table. Here `refVcf` is the
logistic-regression calls and `queryVcf` is the binomial calls that pass
the correction. `nPositions` is the number of counted sites, so a site
that neither method called is a true negative. The function also returns
an indel row. Both call sets are single-nucleotide variants, so that row
is empty and is left out below.

``` r

truth <- exportSnvsToVcf(
    ml[scores$ML_Prediction == 1],
    score = "ML_Probability",
    phred = FALSE
)
benchmarkVariants(
    refVcf = truth,
    queryVcf = vcf,
    nPositions = nrow(called)
)["SNVs", ]
#>      TP FP FN  TN Precision Recall     F1    MCC
#> SNVs 26  2  1 510    0.9286  0.963 0.9455 0.9427
```

## Splice sites

A donor is the exon-intron boundary. `fiveSSs` stores those sites, and
each one is 9 bases. An acceptor is the intron-exon boundary. `threeSSs`
stores those sites, and each one is 23 bases.
[`extractSpliceSitesFromGtf()`](https://talvinstrannik.github.io/huGSVspliceR/reference/extractSpliceSitesFromGtf.md)
extracts donor and acceptor ranges from a GTF path or a `GRanges` of
exons with `type` and `transcript_id`.
[`extractSpliceSitesFromJunctions()`](https://talvinstrannik.github.io/huGSVspliceR/reference/extractSpliceSitesFromJunctions.md)
extracts the same windows from a junction table or its file. `start` is
the last base of the upstream exon and `end` is the first base of the
downstream exon. `minReads` is the minimum junction count. The gene
below is typed here. The NA12878 window above has no annotated junction.

``` r

exons <- GenomicRanges::GRanges(
    c("chr1:10-30:+", "chr1:50-70:+"),
    type = "exon",
    transcript_id = "TX1"
)
sitesFromExons <- extractSpliceSitesFromGtf(exons)
junctions <- data.frame(
    eej_id = "J1", gene_id = "GENE1", seqnames = "chr1",
    start = 30L, end = 50L, strand = "+", sample1 = 12L,
    stringsAsFactors = FALSE
)
sitesFromJunctions <- extractSpliceSitesFromJunctions(junctions, minReads = 5)
sitesFromExons
#> $fiveSSs
#> GRanges object with 1 range and 1 metadata column:
#>       seqnames    ranges strand | transcript_id
#>          <Rle> <IRanges>  <Rle> |   <character>
#>   [1]     chr1     28-36      + |           TX1
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome; no seqlengths
#> 
#> $threeSSs
#> GRanges object with 1 range and 1 metadata column:
#>       seqnames    ranges strand | transcript_id
#>          <Rle> <IRanges>  <Rle> |   <character>
#>   [1]     chr1     30-52      + |           TX1
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome; no seqlengths
```

`fiveSSs` holds the donors and `threeSSs` the acceptors.
[`extractSpliceSiteSequences()`](https://talvinstrannik.github.io/huGSVspliceR/reference/extractSpliceSiteSequences.md)
extracts those intervals from `genome`. The reference below is a short
`chr1` sequence long enough to cover the two exons.
[`scoreSpliceSites()`](https://talvinstrannik.github.io/huGSVspliceR/reference/scoreSpliceSites.md)
scores a donor of 9 bases when `siteType` is 5 and an acceptor of 23
bases when `siteType` is 3. `alt` is the same sites after a base change.
The result then also has `score_alt` and `delta`, the alternate score
minus the reference score.

``` r

toy <- Biostrings::DNAStringSet(
    setNames(paste(rep("ACGT", 30), collapse = ""), "chr1")
)
donors <- extractSpliceSiteSequences(sitesFromExons$fiveSSs, genome = toy)
scoreSpliceSites(sequences = donors, siteType = 5)
#>             ss_id    ss_seq max.ent_score
#> 1 chr1:28-36_str+ TACGTACGT          6.81
strong <- Biostrings::DNAStringSet(c(donor = "CAGGTAAGT"))
weaker <- Biostrings::DNAStringSet(c(donor = "CACGTAAGT"))
scoreSpliceSites(sequences = strong, siteType = 5, alt = weaker)
#>   ss_id    ss_seq max.ent_score score_alt delta
#> 1 donor CAGGTAAGT         10.86     10.16  -0.7
```

`CAGGTAAGT` is a common human donor sequence. The third base is changed
from G to C in `CACGTAAGT`.

[`applySnvsToSpliceSites()`](https://talvinstrannik.github.io/huGSVspliceR/reference/applySnvsToSpliceSites.md)
applies the called allele to each overlapping site.
[`summarizeSnvEffects()`](https://talvinstrannik.github.io/huGSVspliceR/reference/summarizeSnvEffects.md)
summarizes the MaxEntScan score before and after that substitution for
every donor and acceptor. `calls` is a `VCF` object or a path. `sites`
is the list from the extraction functions, or one `GRanges` of width 9
or 23.

``` r

donor <- sitesFromExons$fiveSSs[1]
pos <- BiocGenerics::start(donor)
ref <- as.character(Biostrings::subseq(toy, start = pos, width = 1L))
alt <- setdiff(c("A", "C", "G", "T"), ref)[1]
counts <- setNames(rep(0L, 4), c("A", "C", "G", "T"))
counts[ref] <- 2L
counts[alt] <- 18L
one <- makeSiteTable(data.frame(
    position = paste0("chr1:", pos),
    reference = ref,
    A = unname(counts["A"]), C = unname(counts["C"]),
    G = unname(counts["G"]), T = unname(counts["T"]),
    stringsAsFactors = FALSE
))
oneVcf <- exportSnvsToVcf(
    callSnvs(one),
    score = "binomial"
)
applySnvsToSpliceSites(spliceSites = donor, vcfFile = oneVcf, genome = toy)
#> $annotation
#>   seqnames start end width strand transcript_id seq_original seq_corrected
#> 1     chr1    28  36     9      +           TX1    TACGTACGT     AACGTACGT
#> 
#> $sequences
#> DNAStringSet object of length 1:
#>     width seq                                               names               
#> [1]     9 AACGTACGT                                         chr1:28-36_str+
summarizeSnvEffects(calls = oneVcf, sites = sitesFromExons, genome = toy)
#> GRanges object with 1 range and 4 metadata columns:
#>       seqnames    ranges strand |   site_type score_ref score_alt     delta
#>          <Rle> <IRanges>  <Rle> | <character> <numeric> <numeric> <numeric>
#>   [1]     chr1     28-36      + |       donor      6.81      9.51       2.7
#>   -------
#>   seqinfo: 1 sequence from an unspecified genome; no seqlengths
```

## Coding changes

[`predictCodingChanges()`](https://talvinstrannik.github.io/huGSVspliceR/reference/predictCodingChanges.md)
predicts the amino-acid change of each nonsynonymous SNV. `vcfFile` is a
`VCF` object or a path. `proteins` maps transcripts to proteins. It is a
`data.frame` or a path, and it needs `transcript_id` and `gene_id`.
`OrgDb` is the gene annotation, `TxDb` the transcript models, and
`genome` the reference sequence. The human hg38 packages are the
defaults. They are large, so this call is not run here. See
[`?predictCodingChanges`](https://talvinstrannik.github.io/huGSVspliceR/reference/predictCodingChanges.md).

``` r

predictCodingChanges(
    vcfFile = oneVcf,
    proteins = data.frame(
        transcript_id = "TX1", gene_id = "GENE1", protein_id = "PROT1",
        pdb_id = NA, swissprot = NA, trembl = NA
    )
)
```

## Citation

If you use huGSVspliceR in a scientific publication, cite the package.
`citation("huGSVspliceR")` prints the records from `inst/CITATION`.

``` r

citation("huGSVspliceR")
#> To cite huGSVspliceR in publications use:
#> 
#>   Grinev, V. V., Sarnatski, D. D., Ilyushonak, I. M., Varaniuk, L. S.,
#>   Yatskou, M. M. and Skakun, V. V. (2026). huGSVspliceR: Call SNVs from
#>   Base Counts and Score Splice Sites. Belarusian State University. R
#>   package version 0.99.0.
#>   https://github.com/TalvinStrannik/huGSVspliceR
#> 
#>   Yatskou, M. M., Smolyakova, E. V., Skakun, V. V. and Grinev, V. V.
#>   (2023). Detection of single nucleotide genetic polymorphism sites
#>   based on entropy. In: Applied Problems of Optics, Informatics,
#>   Radiophysics and Condensed Matter Physics, Minsk. pp. 191-193.
#> 
#>   Yatskou, M. M., Smolyakova, E. V., Skakun, V. V. and Grinev, V. V.
#>   (2023). Identification of single nucleotide genetic polymorphism
#>   sites using machine learning methods. Advances in Transdisciplinary
#>   Engineering, 42, 1031-1037. doi:10.3233/ATDE231044.
#> 
#> To see these entries in BibTeX format, use 'print(<citation>,
#> bibtex=TRUE)', 'toBibtex(.)', or set
#> 'options(citation.bibtex.max=999)'.
```

## References

Yatskou M. M., Smolyakova E. V., Skakun V. V., Grinev V. V. Detection of
single nucleotide genetic polymorphism sites based on entropy. In:
Applied Problems of Optics, Informatics, Radiophysics and Condensed
Matter Physics: Proceedings of the Seventh International Scientific and
Practical Conference, 18-19 May 2023, Minsk, Belarus. Minsk: A. N.
Sevchenko Institute of Applied Physical Problems, Belarusian State
University, 2023. pp. 191-193.

Yatskou M. M., Smolyakova E. V., Skakun V. V., Grinev V. V.
Identification of single nucleotide genetic polymorphism sites using
machine learning methods. Advances in Transdisciplinary Engineering.
2023;42:1031-1037. DOI: 10.3233/ATDE231044.

Yatskou M. M., Sarnatski D. D., Skakun V. V., Grinev V. V. Software
complex for simulation modelling of single nucleotide genetic
polymorphism sites. Informatika. 2025;22(2):81-94. DOI:
10.37661/1816-0301-2025-22-2-81-94.

Grinev V. V., Ilyushonak I. M., Sarnatski D. D., Boyeva N. A., Varaniuk
L. S., Yatskou M. M., Skakun V. V. Development of the R-package
huGSVcalleR for identification and annotation of single nucleotide
polymorphism sites in the human genome. In: Information Systems and
Technologies: Proceedings of the XI International Scientific Congress on
Informatics (CSIST-2025), 29-31 October 2025, Minsk, Belarus.
pp. 181-189.

## Session information

``` r

sessionInfo()
#> R version 4.6.2 (2026-10-29)
#> Platform: x86_64-pc-linux-gnu
#> Running under: Ubuntu 26.04.1 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
#> LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0
#> 
#> locale:
#>  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
#>  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
#>  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
#> [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
#> 
#> time zone: UTC
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] huGSVspliceR_0.99.0 BiocStyle_2.40.0   
#> 
#> loaded via a namespace (and not attached):
#>   [1] tidyselect_1.2.1            blob_1.3.0                 
#>   [3] dplyr_1.2.1                 farver_2.1.2               
#>   [5] Biostrings_2.80.2           S7_1.0.1                   
#>   [7] bitops_1.1-0                fastmap_1.2.0              
#>   [9] RCurl_1.98-1.20             VariantAnnotation_1.58.0   
#>  [11] GenomicAlignments_1.48.0    promises_1.5.0             
#>  [13] rpart_4.1.27                XML_3.99-0.25              
#>  [15] digest_0.6.39               mime_0.13                  
#>  [17] lifecycle_1.0.5             KEGGREST_1.52.2            
#>  [19] RSQLite_3.54.1              magrittr_2.0.5             
#>  [21] compiler_4.6.2              rlang_1.3.0                
#>  [23] sass_0.5.0                  tools_4.6.2                
#>  [25] yaml_2.3.12                 data.table_1.18.6.1        
#>  [27] rtracklayer_1.72.0          knitr_1.52                 
#>  [29] S4Arrays_1.12.1             bit_4.6.0                  
#>  [31] curl_8.3.0                  DelayedArray_0.38.2        
#>  [33] RColorBrewer_1.1-3          abind_1.4-8                
#>  [35] BiocParallel_1.48.0.1       BiocGenerics_0.58.1        
#>  [37] desc_1.4.3                  grid_4.6.2                 
#>  [39] stats4_4.6.2                shinyFiles_0.9.4           
#>  [41] xtable_1.8-8                ggplot2_4.0.5              
#>  [43] scales_1.4.0                SummarizedExperiment_1.42.0
#>  [45] cli_3.6.6                   rmarkdown_2.32             
#>  [47] crayon_1.5.3                ragg_1.6.0                 
#>  [49] generics_0.1.4              RcppParallel_6.2.1         
#>  [51] otel_0.3.0                  httr_1.4.9                 
#>  [53] rjson_0.2.23                DBI_1.4.0                  
#>  [55] cachem_1.1.0                parallel_4.6.2             
#>  [57] AnnotationDbi_1.74.0        BiocManager_1.30.27        
#>  [59] XVector_0.52.0              restfulr_0.0.17            
#>  [61] matrixStats_1.6.0           vctrs_0.7.4                
#>  [63] Matrix_1.7-6                jsonlite_2.0.0             
#>  [65] bookdown_0.48               IRanges_2.46.0             
#>  [67] S4Vectors_0.50.3            bit64_4.8.6                
#>  [69] GenomicFeatures_1.64.0      systemfonts_1.3.6          
#>  [71] jquerylib_0.1.4             glue_1.8.1                 
#>  [73] pkgdown_2.2.1               codetools_0.2-20           
#>  [75] gtable_0.3.6                VarCon_1.20.0              
#>  [77] later_1.4.8                 BiocIO_1.22.0              
#>  [79] GenomicRanges_1.64.0        shinycssloaders_1.1.0      
#>  [81] tibble_3.3.1                pillar_1.11.1              
#>  [83] htmltools_0.5.9             Seqinfo_1.2.0              
#>  [85] BSgenome_1.80.0             R6_2.6.1                   
#>  [87] textshaping_1.1.0           evaluate_1.0.5             
#>  [89] shiny_1.16.0                lattice_0.23-1             
#>  [91] Biobase_2.72.0              png_0.1-9                  
#>  [93] Rsamtools_2.28.0            cigarillo_1.2.1            
#>  [95] memoise_2.0.1               httpuv_1.6.17              
#>  [97] bslib_0.12.0                Rcpp_1.1.2                 
#>  [99] SparseArray_1.12.3          xfun_0.63                  
#> [101] fs_2.1.0                    MatrixGenerics_1.24.0      
#> [103] pkgconfig_2.0.3
```
