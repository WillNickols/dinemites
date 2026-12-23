// Grouping, matching, and validity checks on dataset columns. Values are hashed as R stores them: strings by their
// cached CHARSXP (equal strings in the same encoding share one), integers and logicals by value, and doubles by bit
// pattern with -0 taken as 0 and every NaN other than NA as one value, so groups agree with R's unique() and match().
#include <Rcpp.h>
#include <cstdint>
#include <cstring>
#include <vector>

namespace {

uint64_t element_key(SEXP x, R_xlen_t i) {
  switch (TYPEOF(x)) {
    case STRSXP:
      return static_cast<uint64_t>(reinterpret_cast<uintptr_t>(STRING_ELT(x, i)));
    case INTSXP:
      return static_cast<uint32_t>(INTEGER(x)[i]);
    case LGLSXP:
      return static_cast<uint32_t>(LOGICAL(x)[i]);
    case REALSXP: {
      double v = REAL(x)[i];
      if (v == 0) v = 0;
      if (ISNAN(v)) v = R_IsNA(v) ? NA_REAL : R_NaN;
      uint64_t bits;
      std::memcpy(&bits, &v, sizeof bits);
      return bits;
    }
    default:
      Rcpp::stop("columns must be character, numeric, integer, logical, or factor");
  }
}

bool element_is_na(SEXP x, R_xlen_t i) {
  switch (TYPEOF(x)) {
    case STRSXP:
      return STRING_ELT(x, i) == NA_STRING;
    case INTSXP:
      return INTEGER(x)[i] == NA_INTEGER;
    case LGLSXP:
      return LOGICAL(x)[i] == NA_LOGICAL;
    case REALSXP:
      return ISNAN(REAL(x)[i]);
    default:
      Rcpp::stop("columns must be character, numeric, integer, logical, or factor");
  }
}

// Ids 0, 1, ... of 64-bit keys in order of first appearance (open addressing with linear probing)
class KeyIds {
 public:
  KeyIds() { rehash(10); }

  int id(uint64_t key) {
    size_t h = slot(key);
    while (ids_[h] != 0) {
      if (keys_[h] == key) return ids_[h] - 1;
      h = (h + 1) & mask_;
    }
    keys_[h] = key;
    ids_[h] = ++n_;
    if (2 * static_cast<size_t>(n_) > ids_.size()) rehash(bits_ + 1);
    return n_ - 1;
  }

  // -1 if absent
  int find(uint64_t key) const {
    size_t h = slot(key);
    while (ids_[h] != 0) {
      if (keys_[h] == key) return ids_[h] - 1;
      h = (h + 1) & mask_;
    }
    return -1;
  }

  int size() const { return n_; }

 private:
  std::vector<uint64_t> keys_;
  std::vector<int> ids_;
  size_t mask_ = 0;
  int bits_ = 0, n_ = 0;

  size_t slot(uint64_t key) const { return (key * 0x9E3779B97F4A7C15ULL) >> (64 - bits_); }

  void rehash(int bits) {
    std::vector<uint64_t> keys = std::move(keys_);
    std::vector<int> ids = std::move(ids_);
    bits_ = bits;
    keys_.assign(size_t(1) << bits, 0);
    ids_.assign(size_t(1) << bits, 0);
    mask_ = (size_t(1) << bits) - 1;
    for (size_t j = 0; j < ids.size(); ++j) {
      if (ids[j] == 0) continue;
      size_t h = slot(keys[j]);
      while (ids_[h] != 0) h = (h + 1) & mask_;
      keys_[h] = keys[j];
      ids_[h] = ids[j];
    }
  }
};

uint64_t pair_key(int a, int b) { return (static_cast<uint64_t>(a) << 32) | static_cast<uint32_t>(b); }

R_xlen_t common_length(const Rcpp::List& columns) {
  if (columns.size() == 0) Rcpp::stop("no columns given");
  R_xlen_t n = Rf_xlength(columns[0]);
  for (R_xlen_t c = 1; c < columns.size(); ++c) {
    if (Rf_xlength(columns[c]) != n) Rcpp::stop("columns must have the same length");
  }
  return n;
}

}  // namespace

// Id (1, 2, ... in order of first appearance) of each row's combination of values in columns
// [[Rcpp::export]]
Rcpp::IntegerVector group_ids(Rcpp::List columns) {
  R_xlen_t n = common_length(columns);
  std::vector<int> id(n);
  KeyIds first;
  SEXP x = columns[0];
  for (R_xlen_t i = 0; i < n; ++i) id[i] = first.id(element_key(x, i));
  for (R_xlen_t c = 1; c < columns.size(); ++c) {
    SEXP y = columns[c];
    KeyIds values, pairs;
    for (R_xlen_t i = 0; i < n; ++i) id[i] = pairs.id(pair_key(id[i], values.id(element_key(y, i))));
  }
  Rcpp::IntegerVector out(n);
  for (R_xlen_t i = 0; i < n; ++i) out[i] = id[i] + 1;
  return out;
}

// First row of table with the same values as each row of x (NA if none); columns are matched pairwise and must
// have the same types
// [[Rcpp::export]]
Rcpp::IntegerVector match_groups(Rcpp::List x, Rcpp::List table) {
  if (x.size() != table.size()) Rcpp::stop("x and table must have the same number of columns");
  R_xlen_t n_x = common_length(x), n_table = common_length(table);
  std::vector<int> id_x(n_x, 0), id_table(n_table, 0);
  for (R_xlen_t c = 0; c < x.size(); ++c) {
    SEXP xc = x[c], tc = table[c];
    if (TYPEOF(xc) != TYPEOF(tc)) Rcpp::stop("matched columns must have the same type");
    KeyIds values, pairs;
    for (R_xlen_t i = 0; i < n_table; ++i) {
      id_table[i] = pairs.id(pair_key(id_table[i], values.id(element_key(tc, i))));
    }
    for (R_xlen_t i = 0; i < n_x; ++i) {
      if (id_x[i] < 0) continue;
      int value = values.find(element_key(xc, i));
      id_x[i] = value < 0 ? -1 : pairs.find(pair_key(id_x[i], value));
    }
  }
  int n_ids = 0;
  for (int id : id_table) n_ids = std::max(n_ids, id + 1);
  std::vector<int> first_row(n_ids, -1);
  for (R_xlen_t i = n_table - 1; i >= 0; --i) first_row[id_table[i]] = static_cast<int>(i);
  Rcpp::IntegerVector out(n_x);
  for (R_xlen_t i = 0; i < n_x; ++i) out[i] = id_x[i] < 0 ? NA_INTEGER : first_row[id_x[i]] + 1;
  return out;
}

// Whether any allele (ignoring NA) occurs at more than one locus
// [[Rcpp::export]]
bool alleles_share_loci(SEXP allele, SEXP locus) {
  R_xlen_t n = Rf_xlength(allele);
  if (Rf_xlength(locus) != n) Rcpp::stop("allele and locus must have the same length");
  KeyIds alleles;
  std::vector<uint64_t> allele_locus;
  for (R_xlen_t i = 0; i < n; ++i) {
    if (element_is_na(allele, i)) continue;
    int a = alleles.id(element_key(allele, i));
    uint64_t l = element_key(locus, i);
    if (a == static_cast<int>(allele_locus.size())) {
      allele_locus.push_back(l);
    } else if (allele_locus[a] != l) {
      return true;
    }
  }
  return false;
}

// Whether every group has a row with every allele (ignoring NA alleles)
// [[Rcpp::export]]
bool every_group_has_all_alleles(SEXP group, SEXP allele) {
  R_xlen_t n = Rf_xlength(allele);
  if (Rf_xlength(group) != n) Rcpp::stop("group and allele must have the same length");
  KeyIds groups, alleles;
  std::vector<int> group_id(n), allele_id(n, -1);
  R_xlen_t n_observed = 0;
  for (R_xlen_t i = 0; i < n; ++i) {
    group_id[i] = groups.id(element_key(group, i));
    if (element_is_na(allele, i)) continue;
    allele_id[i] = alleles.id(element_key(allele, i));
    ++n_observed;
  }
  double n_pairs = static_cast<double>(groups.size()) * alleles.size();
  if (n_pairs > n_observed) return false;
  std::vector<char> seen(static_cast<size_t>(n_pairs), 0);
  R_xlen_t n_seen = 0;
  for (R_xlen_t i = 0; i < n; ++i) {
    if (allele_id[i] < 0) continue;
    char& s = seen[static_cast<size_t>(group_id[i]) * alleles.size() + allele_id[i]];
    n_seen += !s;
    s = 1;
  }
  return n_seen == static_cast<R_xlen_t>(n_pairs);
}

// Whether each column takes one value within each group of ids (1, 2, ...)
// [[Rcpp::export]]
bool constant_within_groups(Rcpp::IntegerVector ids, Rcpp::List columns) {
  R_xlen_t n = ids.size();
  int n_groups = 0;
  for (R_xlen_t i = 0; i < n; ++i) n_groups = std::max(n_groups, ids[i]);
  for (R_xlen_t c = 0; c < columns.size(); ++c) {
    SEXP x = columns[c];
    if (Rf_xlength(x) != n) Rcpp::stop("columns must have the same length as ids");
    std::vector<uint64_t> value(n_groups);
    std::vector<char> set(n_groups, 0);
    for (R_xlen_t i = 0; i < n; ++i) {
      int g = ids[i] - 1;
      uint64_t key = element_key(x, i);
      if (!set[g]) {
        value[g] = key;
        set[g] = 1;
      } else if (value[g] != key) {
        return false;
      }
    }
  }
  return true;
}
