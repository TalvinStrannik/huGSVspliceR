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
  const std::vector<std::string>& reference;
  RVector<double> results;
  std::vector<double>& chi;

  SNPEntropyWorker(const std::vector<std::string>& reference,
                   const std::vector<int>& A, const std::vector<int>& C,
                   const std::vector<int>& G, const std::vector<int>& T,
                   const bool& p_value_arg, NumericVector& results,
                   std::vector<double>& chi)
    : A(A), C(C), G(G), T(T), p_value(p_value_arg), reference(reference),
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

      // Find the index of the maximum value
      int maxIndex = 0;
      double max = SampleCite[0];
      for (int j = 1; j < 4; ++j)
      {
       if (SampleCite[j] > max)
       {
         max = SampleCite[j];
         maxIndex = j;
        }
      }

      static const char* nucleotides[] = {"A", "C", "G", "T"};
      std::string refCite = reference[i];

      // Correct SampleCite if the reference does not match the maximum
      if (refCite != nucleotides[maxIndex])
      {
         double m = SampleCite[maxIndex];
         SampleCite[maxIndex] = m / 2;
         SampleCite[refCite == "A" ? 0 :
           refCite == "C" ? 1 :
           refCite == "G" ? 2 : 3] += m / 2;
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

//' Entropy of the base counts, or its chi-square p-value
//'
//' A site with no reads returns 1. When the reference base is not the
//' most frequent base, half of that count is moved to the reference
//' before the entropy is calculated. \code{p_value = TRUE} returns the
//' upper tail of a chi-square with 3 degrees of freedom. The statistic
//' is \code{2 * depth * entropy}.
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

  SNPEntropyWorker worker(counts.reference, counts.A, counts.C,
                           counts.G, counts.T, p_value, results, chi);
  run_parallel(0, n, worker, threads);

  if (p_value) {
    for (int i = 0; i < n; ++i) {
      if (R_IsNA(chi[i])) {
        continue;
      }
      results[i] = R::pchisq(chi[i], 3, 0, false);
    }
  }

  return results;
}
