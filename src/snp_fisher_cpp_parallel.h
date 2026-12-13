#ifndef SNP_FISHER_H
#define SNP_FISHER_H

#include <Rcpp.h>
#include <RcppParallel.h>

using namespace Rcpp;
using namespace RcppParallel;

// [[Rcpp::depends(RcppParallel)]]

// One-sided Fisher test of non-reference reads against rate
NumericVector snp_fisher_cpp_parallel(DataFrame& df_d, double rate,
                                       int threads);

#endif // SNP_FISHER_H
