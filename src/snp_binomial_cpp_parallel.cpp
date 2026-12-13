#include "snp_binomial_cpp_parallel.h"
#include "utils.h"

struct SNPBinomialWorker : public Worker
{
  const std::vector<int>& A;
  const std::vector<int>& C;
  const std::vector<int>& G;
  const std::vector<int>& T;
  const std::vector<std::string>& reference;
  const double p;
  RVector<double> binom;

  SNPBinomialWorker(const std::vector<int>& A, const std::vector<int>& C,
                    const std::vector<int>& G, const std::vector<int>& T,
                    const std::vector<std::string>& reference,
                    const double& p, NumericVector& binom)
    : A(A), C(C), G(G), T(T), reference(reference), p(p), binom(binom) {}

  void operator()(size_t begin, size_t end)
  {
    for (size_t j = begin; j < end; ++j)
    {

      int total = A[j] + C[j] + G[j] + T[j];
      int ref_count = A[j] * (reference[j] == "A") +
        C[j] * (reference[j] == "C") +
        G[j] * (reference[j] == "G") +
        T[j] * (reference[j] == "T");

      int cm = total - ref_count;
      double log_p = std::log(p);
      double log_q = std::log(1.0 - p);
      double log_sum = R_NegInf;

      for (int k = 0; k <= total; ++k)
      {
        if (cm <= k)
        {
          double log_temp = cpp_lchoose(total, k) + k * log_p +
            (total - k) * log_q;
          log_sum = log_sum_exp(log_sum, log_temp);
        }
      }
      binom[j] = std::exp(log_sum);
    }
  }
};

//' Upper tail of a binomial count of non-reference reads
//'
//' The tail starts at the observed non-reference count. \code{p} is the
//' probability of a non-reference read.
//'
//' @param df_d A data.frame with \code{reference}, \code{A}, \code{C},
//'     \code{G} and \code{T}
//' @param p Probability of a non-reference read
//' @param threads RcppParallel workers. Default value is 1
//' @return A numeric vector, one probability per row
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
NumericVector snp_binomial_cpp_parallel(DataFrame& df_d, double p,
                                         int threads = 1)
{
  int n = df_d.nrows();

  NumericVector binom(n);

  BaseCounts counts = read_base_counts(df_d);
  SNPBinomialWorker worker(counts.A, counts.C, counts.G, counts.T,
                           counts.reference, p, binom);
  run_parallel(0, n, worker, threads);

  return binom;
}
