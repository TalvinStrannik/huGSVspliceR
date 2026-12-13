#ifndef UTILS_H
#define UTILS_H

#include <Rcpp.h>
#include <RcppParallel.h>
#include <string>
#include <vector>

using namespace Rcpp;

double cpp_lchoose(int n, int k);
double cpp_choose(int n, int k);
double log_sum_exp(double a, double b);

// Requested worker count for parallelFor
// A count of 1 uses one grain so TinyThread does not split the range
inline void run_parallel(std::size_t begin, std::size_t end,
                         RcppParallel::Worker& worker, int threads) {
  if (end <= begin) {
    return;
  }
  if (threads < 1) {
    threads = 1;
  }
  std::size_t len = end - begin;
  std::size_t grain = len / static_cast<std::size_t>(threads);
  if (grain < 1) {
    grain = 1;
  }
  RcppParallel::parallelFor(begin, end, worker, grain, threads);
}

struct BaseCounts {
  std::vector<int> A;
  std::vector<int> C;
  std::vector<int> G;
  std::vector<int> T;
  std::vector<std::string> reference;
};

BaseCounts read_base_counts(DataFrame& df);

#endif // UTILS_H
