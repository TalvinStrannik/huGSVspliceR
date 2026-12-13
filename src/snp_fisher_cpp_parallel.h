#ifndef SNP_FISHER_H
#define SNP_FISHER_H

#include <Rcpp.h>
#include <RcppParallel.h>

using namespace Rcpp;
using namespace RcppParallel;

// [[Rcpp::depends(RcppParallel)]]

// Function to compute fisher for SNPs
NumericVector snp_fisher_cpp_parallel(DataFrame& df_d, int threads);

#endif // SNP_FISHER_H
