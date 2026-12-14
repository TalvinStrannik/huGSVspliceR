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
      if (total == 0 || cm <= 0) {
        binom[j] = 1.0;
        continue;
      }
      // P(X >= cm) for X ~ Binomial(total, p), same as binom.test greater
      binom[j] = R::pbinom(static_cast<double>(cm - 1),
                           static_cast<double>(total), p, 0, 0);
    }
  }
};

//' Calculate the exact binomial tail of the non-reference count
//'
//' Calculate the upper tail under the null \code{Binomial(depth, p)}.
//' The reported value is the same probability as \code{binom.test} with
//' \code{alternative = "greater"}. A site with no non-reference read
//' returns 1.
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
