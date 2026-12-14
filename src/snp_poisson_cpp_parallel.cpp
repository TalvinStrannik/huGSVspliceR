#include "snp_poisson_cpp_parallel.h"
#include "utils.h"

 // The Worker framework for parallel computing of the Poisson test
 struct SNPPoissonWorker : public Worker {
  const std::vector<std::string>& reference;
  const std::vector<int>& A;
  const std::vector<int>& C;
  const std::vector<int>& G;
  const std::vector<int>& T;

  const double p;
  RVector<double> results;

  SNPPoissonWorker(const std::vector<std::string>& reference,
              const std::vector<int>& A, const std::vector<int>& C,
              const std::vector<int>& G, const std::vector<int>& T,
              const double p, NumericVector& results)
    : reference(reference), A(A), C(C), G(G), T(T), p(p),
      results(results) {}

  void operator()(size_t begin, size_t end) {
    for (size_t j = begin; j < end; ++j) {
      int N = A[j] + C[j] + G[j] + T[j];
      int ref_count = A[j] * (reference[j] == "A") +
        C[j] * (reference[j] == "C") +
        G[j] * (reference[j] == "G") +
        T[j] * (reference[j] == "T");
      int K = N - ref_count;
      if (N == 0 || K <= 0) {
        results[j] = 1.0;
        continue;
      }
      // P(X >= K) for X ~ Poisson(depth * rate), same as poisson.test greater
      double lambda = static_cast<double>(N) * p;
      results[j] = R::ppois(static_cast<double>(K - 1), lambda, 0, 0);
    }
  }
};

//' Calculate the upper tail of a Poisson count of non-reference reads
//'
//' Calculate the upper tail of a Poisson count with mean
//' \code{depth * p}. The tail starts at
//' the observed non-reference count. A site with no non-reference read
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
NumericVector snp_poisson_cpp_parallel(DataFrame& df_d, double p,
                                        int threads = 1)
{
  int n = df_d.nrows();

  NumericVector results(n);

  BaseCounts counts = read_base_counts(df_d);
  SNPPoissonWorker worker(counts.reference, counts.A, counts.C,
                          counts.G, counts.T, p, results);

  run_parallel(0, n, worker, threads);

  return results;  // Returning the probability vector
}


