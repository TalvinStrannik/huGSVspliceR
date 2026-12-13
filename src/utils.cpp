#include "utils.h"
using namespace Rcpp;

static std::vector<int> column_as_int(DataFrame& df, const char* name) {
  IntegerVector col = as<IntegerVector>(df[name]);
  return as<std::vector<int>>(col);
}

BaseCounts read_base_counts(DataFrame& df) {
  BaseCounts out;
  out.A = column_as_int(df, "A");
  out.C = column_as_int(df, "C");
  out.G = column_as_int(df, "G");
  out.T = column_as_int(df, "T");
  CharacterVector reference = as<CharacterVector>(df["reference"]);
  out.reference = as<std::vector<std::string>>(reference);
  return out;
}
