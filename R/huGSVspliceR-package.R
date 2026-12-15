#' huGSVspliceR: call SNVs and score their splice-site effect
#'
#' Call the single-nucleotide variants from the A, C, G and T base counts
#' and score the effect of those variants on annotated splice sites of the
#' human genome.
#'
#' @details
#' The prefix hu marks the human genome. A donor splice site is the
#' exon-intron boundary at the start of an intron. An acceptor splice site
#' is the intron-exon boundary at the end of that intron. huGSVspliceR
#' links each called variant to the splice site it overlaps and reports
#' the MaxEntScan score before and after the substitution. MaxEntScan
#' scores how closely a short sequence matches a splice-site motif. The
#' counting function piles up A, C, G and T from a BAM file. Calling uses
#' an exact binomial test by default. An exact Poisson test, Fisher's
#' exact test, a Shannon entropy score and the reference-read fraction are
#' alternatives. A classifier saved by the package SNPSimulatoR can be
#' used in place of the statistical test. MaxEntScan scores are computed
#' by the package VarCon. Trimming of low-quality read ends, alignment and
#' GATK preprocessing are provided by the companion package huGSVcalleR.
#'
#' @seealso
#' \code{\link{pileupBaseCounts}}, \code{\link{makeSiteTable}},
#' \code{\link{callSnvs}}, \code{\link{exportSnvsToVcf}},
#' \code{\link{filterVariants}}, \code{\link{benchmarkVariants}},
#' \code{\link{extractSpliceSitesFromGtf}},
#' \code{\link{extractSpliceSitesFromJunctions}},
#' \code{\link{extractSpliceSiteSequences}},
#' \code{\link{applySnvsToSpliceSites}},
#' \code{\link{scoreSpliceSites}}, \code{\link{summarizeSnvEffects}},
#' \code{\link{predictCodingChanges}}, \code{\link{loadSnvModel}}
#'
#' @name huGSVspliceR-package
#' @aliases huGSVspliceR
#' @useDynLib huGSVspliceR, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom RcppParallel RcppParallelLibs
#' @importFrom rpart rpart
#' @importFrom VarCon calculateMaxEntScanScore
#' @rawNamespace importFrom(BiocGenerics,
#'     "%in%",
#'     match)
#' @rawNamespace importFrom(Biostrings,
#'     DNAStringSet,
#'     DNAStringSetList,
#'     readDNAStringSet,
#'     reverseComplement,
#'     uniqueLetters,
#'     width)
#' @rawNamespace importFrom(GenomicRanges,
#'     "end<-",
#'     "start<-",
#'     elementMetadata,
#'     end,
#'     findOverlaps,
#'     makeGRangesFromDataFrame,
#'     makeGRangesListFromDataFrame,
#'     seqnames,
#'     start,
#'     strand)
#' @rawNamespace importFrom(S4Vectors,
#'     colnames,
#'     queryHits,
#'     subjectHits)
#' @rawNamespace importFrom(VariantAnnotation,
#'     "alt<-",
#'     "fixed<-",
#'     alt,
#'     fixed,
#'     geno,
#'     info,
#'     predictCoding,
#'     readVcf,
#'     writeVcf)
#' @rawNamespace importFrom(data.table,
#'     as.data.table,
#'     data.table,
#'     fifelse,
#'     fread)
#' @rawNamespace importFrom(methods,
#'     as,
#'     is)
#' @keywords internal
"_PACKAGE"
