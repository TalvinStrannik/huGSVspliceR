#include "snp_fisher_cpp_parallel.h"
#include "utils.h"
#include <cmath>

// Control depth is the smallest multiple of round(1/rate) that covers
// the site, so the alternate fraction stays rate and does not round to 0
static void error_sample(int depth, double rate, int& null_alt, int& null_ref) {
  double base_d = std::round(1.0 / rate);
  if (base_d < 1.0) {
    base_d = 1.0;
  }
  if (base_d > 1000000000.0) {
    base_d = 1000000000.0;
  }
  int base = static_cast<int>(base_d);
  int repeats = 1;
  if (depth > base) {
    repeats = (depth + base - 1) / base;
  }
  double scale_d = static_cast<double>(repeats) * static_cast<double>(base);
  if (scale_d > 1000000000.0) {
    scale_d = 1000000000.0;
  }
  int scale = static_cast<int>(scale_d);
  int alt = static_cast<int>(std::lround(scale_d * rate));
  if (alt < 1) {
    alt = 1;
  }
  if (alt > scale) {
    alt = scale;
  }
  null_alt = alt;
  null_ref = scale - alt;
}

// Upper tail of Fisher's exact test, same as fisher.test greater
// Column 1 is the alternate count and column 2 is the reference count
static double fisher_greater(int sample_alt, int sample_ref,
                             int null_alt, int null_ref) {
  if (sample_alt <= 0) {
    return 1.0;
  }
  double white = static_cast<double>(sample_alt + null_alt);
  double black = static_cast<double>(sample_ref + null_ref);
  double drawn = static_cast<double>(sample_alt + sample_ref);
  return R::phyper(static_cast<double>(sample_alt - 1), white, black, drawn,
                   0, 0);
}

struct FisherWorker : public Worker {
  const std::vector<int>& A;
  const std::vector<int>& C;
  const std::vector<int>& G;
  const std::vector<int>& T;
  const std::vector<std::string>& reference;
  const double rate;
  RVector<double> fisher;

  FisherWorker(const std::vector<int>& A, const std::vector<int>& C,
               const std::vector<int>& G, const std::vector<int>& T,
               const std::vector<std::string>& reference,
               double rate, NumericVector& fisher)
    : A(A), C(C), G(G), T(T), reference(reference), rate(rate),
      fisher(fisher) {}

  void operator()(std::size_t begin, std::size_t end) {
    for (std::size_t j = begin; j < end; ++j) {
      int total = A[j] + C[j] + G[j] + T[j];
      int ref_count = (reference[j] == "A") * A[j] +
        (reference[j] == "C") * C[j] +
        (reference[j] == "G") * G[j] +
        (reference[j] == "T") * T[j];
      int alt_count = total - ref_count;
      if (total == 0 || alt_count <= 0) {
        fisher[j] = 1.0;
        continue;
      }
      int null_alt = 0;
      int null_ref = 0;
      error_sample(total, rate, null_alt, null_ref);
      fisher[j] = fisher_greater(alt_count, ref_count, null_alt, null_ref);
    }
  }
};

//' Calculate a one-sided Fisher test of the non-reference count
//'
//' Calculate the upper tail of a Fisher exact test. The sample row is
//' the alternate count and the reference count. The
//' control row is an integer error sample whose alternate fraction is
//' \code{rate}. Its depth is the smallest multiple of the nearest
//' integer to \code{1/rate} that is at least the site depth, and its
//' alternate count is the nearest integer to \code{control depth * rate}.
//' The reported value is the upper tail, the same probability as
//' \code{fisher.test} with \code{alternative = "greater"}. A site with
//' no non-reference read returns 1.
//'
//' @param df_d A data.frame with \code{reference}, \code{A}, \code{C},
//'     \code{G} and \code{T}
//' @param rate Probability of a non-reference read
//' @param threads RcppParallel workers. Default value is 1
//' @return A numeric vector of p-values
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
NumericVector snp_fisher_cpp_parallel(DataFrame& df_d, double rate,
                                       int threads = 1)
{
  int n = df_d.nrows();
  NumericVector fisher(n);
  BaseCounts counts = read_base_counts(df_d);
  FisherWorker worker(counts.A, counts.C, counts.G, counts.T,
                      counts.reference, rate, fisher);
  run_parallel(0, n, worker, threads);
  return fisher;
}
