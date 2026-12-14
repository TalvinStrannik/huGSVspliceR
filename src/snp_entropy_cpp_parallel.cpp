#include "snp_entropy_cpp_parallel.h"
#include "utils.h"
#include <array>
#include <cmath>

struct SNPEntropyWorker : public Worker
{
  const std::vector<int>& A;
  const std::vector<int>& C;
  const std::vector<int>& G;
  const std::vector<int>& T;
  const bool p_value;
  RVector<double> results;
  std::vector<double>& chi;

  SNPEntropyWorker(const std::vector<int>& A, const std::vector<int>& C,
                   const std::vector<int>& G, const std::vector<int>& T,
                   const bool& p_value_arg, NumericVector& results,
                   std::vector<double>& chi)
    : A(A), C(C), G(G), T(T), p_value(p_value_arg),
      results(results), chi(chi) {}

  void operator()(std::size_t begin, std::size_t end)
  {
    for (std::size_t i = begin; i < end; ++i)
    {
     std::array<double, 4> SampleCite = {static_cast<double>(A[i]),
                                         static_cast<double>(C[i]),
                                         static_cast<double>(G[i]),
                                         static_cast<double>(T[i])};

     double NumOfCovers = SampleCite[0] +
       SampleCite[1] +
       SampleCite[2] +
       SampleCite[3];

      if (NumOfCovers == 0)
      {
        results[i] = 1.0;
        continue;
      }

       // Normalize SampleCite and compute entropy
       double entropy = 0.0;
       for (int k = 0; k < 4; ++k)
       {
         if (SampleCite[k] > 0)
         {
           SampleCite[k] /= NumOfCovers;
           double log_value = std::log(SampleCite[k]);
           if (std::isfinite(log_value))
           {
             entropy -= SampleCite[k] * log_value;
           }
         }
       }
       if (p_value) {
         chi[i] = 2 * NumOfCovers * entropy;
       } else {
         results[i] = entropy;
       }
    }
  }
};

//' Calculate the entropy of the base counts, or its chi-square tail
//'
//' Calculate the Shannon entropy of the four base fractions, in
//' nats. A site with no reads returns 1. A site whose reads are a
//' single base has entropy 0. \code{p_value = TRUE} returns the upper
//' tail of a chi-square with 4 degrees of freedom. The statistic is
//' \code{2 * depth * entropy}. The reference base is not used.
//'
//' @param df_d A data.frame with \code{reference}, \code{A}, \code{C},
//'     \code{G} and \code{T}
//' @param p_value If \code{TRUE}, return the chi-square p-value.
//'     Default value is \code{FALSE}, which returns the entropy
//' @param threads RcppParallel workers. Default value is 1
//' @return A numeric vector, one value per row
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
NumericVector snp_entropy_cpp_parallel(DataFrame& df_d, bool p_value = false,
                                        int threads = 1)
{
  int n = df_d.nrows();
  NumericVector results(n);
  std::vector<double> chi(n, NA_REAL);
  BaseCounts counts = read_base_counts(df_d);

  SNPEntropyWorker worker(counts.A, counts.C, counts.G, counts.T,
                           p_value, results, chi);
  run_parallel(0, n, worker, threads);

  if (p_value) {
    for (int i = 0; i < n; ++i) {
      if (R_IsNA(chi[i])) {
        continue;
      }
      results[i] = R::pchisq(chi[i], 4, 0, false);
    }
  }

  return results;
}
