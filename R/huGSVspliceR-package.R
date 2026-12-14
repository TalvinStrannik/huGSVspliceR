#' huGSVspliceR: call SNVs and score their splice-site effect
#'
#' Call single-nucleotide variants from A, C, G and T base counts and
#' score the change those variants make at annotated splice sites.
#'
#' @details
#' huGSVspliceR piles up A, C, G and T from a BAM file, calls SNVs with a
#' binomial test or an alternative statistical criterion, and scores the
#' overlapping splice sites with the MaxEntScan implementation in VarCon.
#' A classifier saved by SNPSimulatoR can be used in place of the
#' statistical test. Read trimming, alignment and GATK preprocessing are
#' provided by the companion package huGSVcalleR.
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
