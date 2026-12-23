#include <Rcpp.h>

#include <algorithm>
#include <array>
#include <map>
#include <vector>

namespace {

struct Table {
  std::vector<int> presence, outside, positive, missing;
  std::vector<double> count;
};

struct Lookup {
  std::vector<Table> tables;
  std::map<std::array<int, 6>, std::array<double, 2>> cache;
};

// Whether each time point (column of X) is sequenced with an allele present
std::vector<char> sequenced_positive(const Rcpp::IntegerMatrix& X) {
  std::vector<char> out(X.ncol(), 0);
  for (int t = 0; t < X.ncol(); ++t) {
    for (int r = 0; r < X.nrow(); ++r) {
      if (X(r, t) == 1) {
        out[t] = 1;
        break;
      }
    }
  }
  return out;
}

// Per allele (row of X): 0 if not present for the subject outside the time points lo to hi, 2 if present at the
// nearest sequenced positive time point before or after them, and 1 otherwise
std::vector<int> outside_state(const Rcpp::IntegerMatrix& X, const std::vector<char>& sequenced, int lo, int hi) {
  int before = -1, after = -1;
  for (int t = 0; t < lo; ++t) {
    if (sequenced[t]) before = t;
  }
  for (int t = X.ncol() - 1; t > hi; --t) {
    if (sequenced[t]) after = t;
  }
  std::vector<int> out(X.nrow());
  for (int r = 0; r < X.nrow(); ++r) {
    bool elsewhere = false;
    for (int t = 0; t < X.ncol() && !elsewhere; ++t) {
      if ((t < lo || t > hi) && X(r, t) == 1) elsewhere = true;
    }
    bool adjacent = (before >= 0 && X(r, before) == 1) || (after >= 0 && X(r, after) == 1);
    out[r] = elsewhere + adjacent;
  }
  return out;
}

// c(probability present at position c, number of matching complete data windows) for one allele's window. A
// complete data window matches if it agrees on presence and positivity wherever the query is observed, has position
// c sequenced and positive, and agrees on the outside state.
std::array<double, 2> query(Lookup& lookup, const std::vector<int>& pattern, const std::vector<int>& positive, int c,
                            int outside) {
  int L = pattern.size();
  int full = (1 << L) - 1;
  int missing_bits = 0, presence_bits = 0, positive_bits = 0;
  for (int j = 0; j < L; ++j) {
    if (pattern[j] == 2) missing_bits |= 1 << j;
    if (pattern[j] == 1) presence_bits |= 1 << j;
    if (positive[j] && pattern[j] != 2) positive_bits |= 1 << j;
  }
  std::array<int, 6> key{L, missing_bits, presence_bits, positive_bits, c, outside};
  auto cached = lookup.cache.find(key);
  if (cached != lookup.cache.end()) return cached->second;
  const Table& tab = lookup.tables[L - 1];
  int observed_bits = ~missing_bits & full;
  int other_missing_bits = missing_bits - (1 << c);
  double total = 0, present = 0;
  for (size_t e = 0; e < tab.count.size(); ++e) {
    if (tab.outside[e] == outside && (tab.positive[e] & (1 << c)) &&
        (tab.missing[e] & (~other_missing_bits & full)) == 0 && (tab.presence[e] & observed_bits) == presence_bits &&
        (tab.positive[e] & observed_bits) == positive_bits) {
      total += tab.count[e];
      if (tab.presence[e] & (1 << c)) present += tab.count[e];
    }
  }
  std::array<double, 2> result{total > 0 ? present / total : NA_REAL, total};
  lookup.cache[key] = result;
  return result;
}

}  // namespace

// For each window length L, counts of complete data allele windows by presence bits, outside state, sequenced
// positive bits, and missing (qPCR only) bits, where bit c corresponds to the c-th time point of the window
// [[Rcpp::export]]
Rcpp::List imputation_tables(Rcpp::List subject_mats, int k) {
  std::vector<Rcpp::IntegerMatrix> Xs;
  for (int s = 0; s < subject_mats.size(); ++s) {
    Xs.push_back(Rcpp::as<Rcpp::IntegerMatrix>(Rcpp::as<Rcpp::List>(subject_mats[s])["X"]));
  }
  Rcpp::List out(k + 1);
  for (int L = 1; L <= k + 1; ++L) {
    const long long states = 3LL << L;
    std::map<long long, double> counts;
    for (const Rcpp::IntegerMatrix& X : Xs) {
      int n_times = X.ncol();
      std::vector<char> sequenced = sequenced_positive(X);
      if (n_times < L || std::none_of(sequenced.begin(), sequenced.end(), [](char x) { return x; })) continue;
      for (int i = 0; i + L <= n_times; ++i) {
        long long positive_bits = 0, missing_bits = 0;
        for (int j = 0; j < L; ++j) {
          if (sequenced[i + j]) positive_bits |= 1LL << j;
          if (X(0, i + j) == 2) missing_bits |= 1LL << j;
        }
        if (positive_bits == 0) continue;
        std::vector<int> outside = outside_state(X, sequenced, i, i + L - 1);
        long long window_key = states * (positive_bits + (missing_bits << L));
        for (int r = 0; r < X.nrow(); ++r) {
          long long code = 0;
          for (int j = 0; j < L; ++j) {
            if (X(r, i + j) == 1) code |= 1LL << j;
          }
          counts[window_key + code + (static_cast<long long>(outside[r]) << L)] += 1;
        }
      }
    }
    Rcpp::IntegerVector presence(counts.size()), outside(counts.size()), positive(counts.size()),
        missing(counts.size());
    Rcpp::NumericVector count(counts.size());
    int e = 0;
    for (const auto& kv : counts) {
      long long rest = kv.first / states;
      presence[e] = kv.first % (1LL << L);
      outside[e] = (kv.first >> L) % 3;
      positive[e] = rest % (1LL << L);
      missing[e] = rest >> L;
      count[e] = kv.second;
      ++e;
    }
    out[L - 1] = Rcpp::List::create(Rcpp::Named("presence") = presence, Rcpp::Named("outside") = outside,
                                    Rcpp::Named("positive") = positive, Rcpp::Named("missing") = missing,
                                    Rcpp::Named("count") = count);
  }
  return out;
}

// A lookup of the match tables that caches its queries
// [[Rcpp::export]]
SEXP imputation_lookup(Rcpp::List tables) {
  Lookup* lookup = new Lookup;
  for (int L = 0; L < tables.size(); ++L) {
    Rcpp::List t = tables[L];
    Table tab;
    tab.presence = Rcpp::as<std::vector<int>>(t["presence"]);
    tab.outside = Rcpp::as<std::vector<int>>(t["outside"]);
    tab.positive = Rcpp::as<std::vector<int>>(t["positive"]);
    tab.missing = Rcpp::as<std::vector<int>>(t["missing"]);
    tab.count = Rcpp::as<std::vector<double>>(t["count"]);
    lookup->tables.push_back(std::move(tab));
  }
  return Rcpp::XPtr<Lookup>(lookup, true);
}

// Probability each allele present at some time point of X is present at qPCR-only time point t (1-based), from the
// longest window of at most k time points around t with at least n_min matching complete data windows, or else the
// window with the most matches (the single time point window only if no longer one has any)
// [[Rcpp::export]]
Rcpp::NumericVector imputation_seen_probabilities(SEXP lookup, Rcpp::IntegerMatrix X, Rcpp::LogicalVector positive,
                                                  int t, int k, int n_min) {
  Rcpp::XPtr<Lookup> lk(lookup);
  int t0 = t - 1, n_times = X.ncol();
  std::vector<char> sequenced = sequenced_positive(X);
  std::vector<std::array<int, 2>> windows;
  std::vector<std::vector<int>> outsides;
  for (int current_k = k; current_k >= 1; --current_k) {
    int lo = std::max(0, t0 - current_k / 2), hi = std::min(n_times - 1, t0 + current_k / 2);
    windows.push_back({lo, hi});
    outsides.push_back(outside_state(X, sequenced, lo, hi));
  }
  std::vector<double> out;
  for (int r = 0; r < X.nrow(); ++r) {
    bool candidate = false;
    for (int s = 0; s < n_times && !candidate; ++s) candidate = X(r, s) == 1;
    if (!candidate) continue;
    std::array<double, 2> best{NA_REAL, 0};
    bool found = false;
    for (size_t i = 0; i < windows.size() && !found; ++i) {
      int lo = windows[i][0], hi = windows[i][1];
      std::vector<int> pattern, pos;
      for (int s = lo; s <= hi; ++s) {
        pattern.push_back(X(r, s));
        pos.push_back(positive[s]);
      }
      std::array<double, 2> result = query(*lk, pattern, pos, t0 - lo, outsides[i][r]);
      if (hi > lo) {
        if (result[1] >= n_min) {
          best = result;
          found = true;
        } else if (result[1] > best[1]) {
          best = result;
        }
      } else if (best[1] == 0) {
        best = result;
      }
    }
    if (best[1] == 0) Rcpp::stop("No complete data time points match a qPCR-only time point");
    out.push_back(best[0]);
  }
  return Rcpp::wrap(out);
}
