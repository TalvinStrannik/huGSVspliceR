#include "snp_counting_cpp_parallel.h"
#include "utils.h"

 struct SNPCounting : public Worker
 {
   const std::vector<std::string>& reference;
   const std::vector<int>& A;
   const std::vector<int>& C;
   const std::vector<int>& G;
   const std::vector<int>& T;

   RVector<double> count;

   SNPCounting(const std::vector<std::string>& reference,
               const std::vector<int>& A, const std::vector<int>& C,
               const std::vector<int>& G, const std::vector<int>& T,
               NumericVector& count)
     : reference(reference), A(A), C(C), G(G), T(T),
       count(count) {}

   void operator()(size_t begin, size_t end)
   {
     for (size_t i = begin; i < end; ++i)
     {
       int i_A = (reference[i] == "A");
       int i_C = (reference[i] == "C");
       int i_G = (reference[i] == "G");
       int i_T = (reference[i] == "T");

       int total = A[i] + C[i] + G[i] + T[i];
       int ref_count = A[i] * i_A + C[i] * i_C + G[i] * i_G + T[i] * i_T;

       if (total != 0) {  // To avoid zero division
         count[i] = static_cast<double>(ref_count) / total;
       } else {
         count[i] = NA_REAL;  // If total == 0, return NA
       }
     }
   }
 };

//' Calculate the reference-read fraction at each site
//'
//' Calculate the reference count divided by the sum of A, C, G and
//' T. A site with no reads is \code{NA}.
//'
//' @param df_d A data.frame with \code{reference}, \code{A}, \code{C},
//'     \code{G} and \code{T}
//' @param threads RcppParallel workers. Default value is 1
//' @return A numeric vector, one fraction per row
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
NumericVector snp_counting_cpp_parallel(DataFrame& df_d, int threads = 1)
{
  int n = df_d.nrows();

  NumericVector count(n);

  BaseCounts counts = read_base_counts(df_d);
  SNPCounting snpCounting(counts.reference, counts.A, counts.C,
                          counts.G, counts.T, count);

  run_parallel(0, n, snpCounting, threads);

  return count;
}
