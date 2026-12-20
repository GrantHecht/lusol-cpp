// SPDX-License-Identifier: MIT OR BSD-3-Clause
// Copyright (c) 2026 Grant Hecht (C++ port)
//
// Tests of the C++ interface, lusol::Factorization: input forms and their
// checks, options and their validation, statuses, the storage schedule
// (results depend on the input and the options only), and agreement with the
// routines of lusol::raw called on the same storage length.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <thread>
#include <type_traits>
#include <utility>
#include <vector>

#include "lusol/lusol.hpp"
// Read access to the object's state (logical content of the factors).
#include "../src/factorization_impl.hpp"

using lusol::Index;

namespace {

int g_failures = 0;
int g_checks = 0;

void check(bool ok, const std::string& what) {
  ++g_checks;
  if (!ok) {
    ++g_failures;
    if (g_failures <= 60) std::printf("FAIL: %s\n", what.c_str());
  }
}

template <class E, class F>
void check_throws(F&& f, const std::string& what) {
  bool thrown = false;
  try {
    f();
  } catch (const E&) {
    thrown = true;
  } catch (...) {
  }
  check(thrown, what);
}

std::mt19937_64 rng(2026);
double urand() { return std::uniform_real_distribution<double>(0, 1)(rng); }
Index irand(Index lo, Index hi) { return std::uniform_int_distribution<Index>(lo, hi)(rng); }

bool same_bits(double x, double y) { return std::memcmp(&x, &y, sizeof x) == 0; }

// A sparse matrix in triplets and CSC (int64 and int32 copies).
struct Matrix {
  Index m = 0, n = 0;
  std::vector<Index> ti, tj;
  std::vector<double> tv;
  std::vector<Index> start, row;
  std::vector<double> val;
  std::vector<std::int32_t> start32, row32, ti32, tj32;

  void finish() {  // builds the CSC and the int32 copies from the triplets
    std::vector<Index> order(ti.size());
    for (std::size_t t = 0; t < order.size(); ++t) order[t] = static_cast<Index>(t);
    std::stable_sort(order.begin(), order.end(), [&](Index x, Index y) { return tj[x] < tj[y]; });
    start.assign(static_cast<std::size_t>(n + 1), 0);
    row.clear();
    val.clear();
    for (Index t : order) {
      row.push_back(ti[t]);
      val.push_back(tv[t]);
      ++start[static_cast<std::size_t>(tj[t] + 1)];
    }
    for (Index j = 0; j < n; ++j) start[j + 1] += start[j];
    start32.assign(start.begin(), start.end());
    row32.assign(row.begin(), row.end());
    ti32.assign(ti.begin(), ti.end());
    tj32.assign(tj.begin(), tj.end());
  }
  void add(Index i, Index j, double v) {
    ti.push_back(i);
    tj.push_back(j);
    tv.push_back(v);
  }
  lusol::CscView<Index> csc() const { return {m, n, start, row, val}; }
  lusol::CscView<std::int32_t> csc32() const { return {m, n, start32, row32, val}; }
  lusol::TripletView<Index> triplets() const { return {m, n, ti, tj, tv}; }
  lusol::TripletView<std::int32_t> triplets32() const { return {m, n, ti32, tj32, tv}; }
};

// Random sparse m x n matrix: a random diagonal-ish part plus `per_col` entries per column.
Matrix random_matrix(Index m, Index n, Index per_col, double diag = 1.0) {
  Matrix A;
  A.m = m;
  A.n = n;
  for (Index j = 0; j < n; ++j) {
    std::vector<Index> rows;
    if (diag != 0.0 && j < m) rows.push_back(j);
    while (static_cast<Index>(rows.size()) < std::min(per_col, m)) {
      const Index i = irand(0, m - 1);
      if (std::find(rows.begin(), rows.end(), i) == rows.end()) rows.push_back(i);
    }
    for (Index i : rows) A.add(i, j, (i == j ? diag * 4.0 : 0.0) + 2.0 * urand() - 1.0);
  }
  A.finish();
  return A;
}

// The logical content of an object's factors and pivot sequence: everything a
// later call can observe, independent of where in the storage it lies.
struct Logical {
  Index m = 0, n = 0, rank = 0;
  std::vector<Index> p, q, ints;
  std::vector<double> reals;
  bool operator==(const Logical& o) const {
    if (m != o.m || n != o.n || rank != o.rank || p != o.p || q != o.q || ints != o.ints)
      return false;
    if (reals.size() != o.reals.size()) return false;
    for (std::size_t t = 0; t < reals.size(); ++t)
      if (!same_bits(reals[t], o.reals[t])) return false;
    return true;
  }
  // Where two contents first differ (for failure messages).
  std::string difference(const Logical& o) const {
    char buf[200];
    if (m != o.m || n != o.n || rank != o.rank) {
      std::snprintf(buf, sizeof buf, "m n rank %ld %ld %ld / %ld %ld %ld", long(m), long(n),
                    long(rank), long(o.m), long(o.n), long(o.rank));
      return buf;
    }
    if (p != o.p) return "row order";
    if (q != o.q) return "column order";
    for (std::size_t t = 0; t < std::min(ints.size(), o.ints.size()); ++t)
      if (ints[t] != o.ints[t]) {
        std::snprintf(buf, sizeof buf, "integer %zu of %zu/%zu: %ld / %ld", t, ints.size(),
                      o.ints.size(), long(ints[t]), long(o.ints[t]));
        return buf;
      }
    if (ints.size() != o.ints.size()) return "number of integers";
    for (std::size_t t = 0; t < std::min(reals.size(), o.reals.size()); ++t)
      if (!same_bits(reals[t], o.reals[t])) {
        std::snprintf(buf, sizeof buf, "real %zu of %zu: %.17g / %.17g", t, reals.size(),
                      reals[t], o.reals[t]);
        return buf;
      }
    return reals.size() != o.reals.size() ? "number of reals" : "none";
  }
};

// Logical content from raw LUSOL arrays.
Logical logical(Index m, Index n, Index lena, const Index* luparm, const double* parmlu,
                const double* a, const Index* indc, const Index* indr, const Index* p,
                const Index* q, const Index* lenr, const Index* locr, bool factors) {
  Logical r;
  r.m = m;
  r.n = n;
  r.rank = luparm[15];
  r.p.assign(p, p + m);
  r.q.assign(q, q + n);
  // Counts and statistics that do not describe the storage layout.
  for (int k : {10, 11, 15, 16, 17, 18, 19, 20, 21, 22, 26, 27, 28, 29})
    r.ints.push_back(luparm[k]);
  for (int k = 9; k <= 15; ++k) r.reals.push_back(parmlu[k]);
  if (!factors) return r;
  for (Index k = 0; k < r.rank; ++k) {  // rows of U in pivot order, entries in stored order
    const Index i = p[k];
    r.ints.push_back(lenr[i]);
    for (Index l = locr[i]; l < locr[i] + lenr[i]; ++l) {
      r.ints.push_back(indr[l]);
      r.reals.push_back(a[l]);
    }
  }
  const Index lenL = luparm[22];
  for (Index l = lena - 1; l >= lena - lenL; --l) {  // L in the order L^{-1} applies it
    r.ints.push_back(indc[l]);
    r.ints.push_back(indr[l]);
    r.reals.push_back(a[l]);
  }
  return r;
}

Logical logical(const lusol::Factorization& f) {
  const auto& s = lusol::detail::FactorizationAccess::impl(f);
  return logical(s.m, s.n, s.lena, s.luparm.data(), s.parmlu.data(), s.a.data(), s.indc.data(),
                 s.indr.data(), s.p.data(), s.q.data(), s.lenr.data(), s.locr.data(),
                 f.has_factors());
}

// lu1fac called directly on the triplets with the object's options and a given lena.
struct RawRun {
  Index inform = -1;
  Logical result;
};
RawRun raw_factor(const Matrix& A, const lusol::Options& o, Index lena) {
  const Index m = A.m, n = A.n, nelem = static_cast<Index>(A.tv.size());
  std::vector<double> a(static_cast<std::size_t>(lena)), w(static_cast<std::size_t>(n));
  std::vector<Index> indc(a.size()), indr(a.size()), luparm(30, 0), p(m), q(n), lenc(n),
      lenr(m), locc(n), locr(m), iploc(n), iqloc(m), ipinv(m), iqinv(n);
  std::vector<double> parmlu(30, 0.0);
  // The object stores the entries column by column (CSC order).
  for (Index l = 0; l < nelem; ++l) {
    a[l] = A.val[l];
    indc[l] = A.row[l];
  }
  for (Index j = 0; j < n; ++j)
    for (Index l = A.start[j]; l < A.start[j + 1]; ++l) indr[l] = j;
  luparm[2] = o.max_search_columns;
  luparm[5] = static_cast<Index>(o.pivoting);
  luparm[7] = o.keep_factors ? 1 : 0;
  const double pl[8] = {o.factor_tolerance, o.update_tolerance, o.drop_tolerance,
                        o.singularity_tolerance, o.relative_singularity_tolerance,
                        o.compression_factor, o.density_rows_off, o.density_dense};
  std::copy(pl, pl + 8, parmlu.begin());
  RawRun r;
  lusol::raw::lu1fac(m, n, nelem, lena, luparm.data(), parmlu.data(), a.data(), indc.data(),
                     indr.data(), p.data(), q.data(), lenc.data(), lenr.data(), locc.data(),
                     locr.data(), iploc.data(), iqloc.data(), ipinv.data(), iqinv.data(),
                     w.data(), r.inform);
  r.result = logical(m, n, lena, luparm.data(), parmlu.data(), a.data(), indc.data(),
                     indr.data(), p.data(), q.data(), lenr.data(), locr.data(),
                     o.keep_factors && (r.inform == 0 || r.inform == 1));
  return r;
}

// The documented first length of the schedule.
std::int64_t schedule_first(Index m, Index n, std::int64_t nnz, const lusol::StorageOptions& s) {
  if (s.initial_length > 0) return std::max(s.initial_length, nnz);
  const auto f = static_cast<std::int64_t>(std::ceil(static_cast<double>(nnz) * s.initial_factor));
  return std::max<std::int64_t>({f + 2 * (m + n), 10 * m, 10 * n, 10000});
}

// ---------------------------------------------------------------------------

void test_options_validation() {
  check(lusol::Options{}.solve_zero_tolerance == 0.0, "solve_zero_tolerance default 0");
  check(lusol::Options{}.drop_tolerance == 3.0e-13, "drop_tolerance default literal");
  lusol::Factorization ok;  // defaults are valid
  check(!ok.has_factors() && !ok.has_pivot_order() && ok.rank() == 0, "fresh object is empty");

  using Mut = void (*)(lusol::Options&);
  const std::vector<std::pair<const char*, Mut>> bad = {
      {"pivoting", [](lusol::Options& o) { o.pivoting = static_cast<lusol::Pivoting>(7); }},
      {"max_search_columns", [](lusol::Options& o) { o.max_search_columns = 0; }},
      {"factor_tolerance", [](lusol::Options& o) { o.factor_tolerance = 0.5; }},
      {"factor_tolerance NaN",
       [](lusol::Options& o) { o.factor_tolerance = std::numeric_limits<double>::quiet_NaN(); }},
      {"update_tolerance", [](lusol::Options& o) { o.update_tolerance = 0.9; }},
      {"drop_tolerance", [](lusol::Options& o) { o.drop_tolerance = -1e-20; }},
      {"singularity_tolerance", [](lusol::Options& o) { o.singularity_tolerance = -1; }},
      {"relative_singularity_tolerance",
       [](lusol::Options& o) {
         o.relative_singularity_tolerance = std::numeric_limits<double>::infinity();
       }},
      {"compression_factor", [](lusol::Options& o) { o.compression_factor = -3; }},
      {"density_rows_off", [](lusol::Options& o) { o.density_rows_off = -0.1; }},
      {"density_dense", [](lusol::Options& o) {
         o.density_dense = std::numeric_limits<double>::quiet_NaN(); }},
      {"solve_zero_tolerance", [](lusol::Options& o) { o.solve_zero_tolerance = -1e-300; }},
      {"initial_length", [](lusol::Options& o) { o.storage.initial_length = -1; }},
      {"initial_factor", [](lusol::Options& o) { o.storage.initial_factor = 0.5; }},
      {"growth_factor", [](lusol::Options& o) { o.storage.growth_factor = 0.99; }},
      {"max_length", [](lusol::Options& o) { o.storage.max_length = -5; }},
      {"max_updates", [](lusol::Options& o) { o.refactorization.max_updates = 0; }},
      {"max_fill_ratio", [](lusol::Options& o) { o.refactorization.max_fill_ratio = 0.5; }},
  };
  for (const auto& [name, mut] : bad) {
    lusol::Options o;
    mut(o);
    check_throws<std::invalid_argument>([&] { lusol::Factorization f(o); },
                                        std::string("constructor rejects ") + name);
    lusol::Factorization f;
    check_throws<std::invalid_argument>([&] { f.set_options(o); },
                                        std::string("set_options rejects ") + name);
    check(f.options().max_search_columns == 5 && f.options().factor_tolerance == 10.0 &&
              f.options().storage.max_length == 0,
          std::string("rejected set_options leaves the options: ") + name);
  }
  lusol::Options inf;
  inf.refactorization.max_fill_ratio = std::numeric_limits<double>::infinity();
  lusol::Factorization f(inf);  // an infinite fill ratio disables that advice
  check(f.options().refactorization.max_fill_ratio > 1e300, "infinite max_fill_ratio accepted");
}

// The three input forms and both index types give the same factors, equal to
// lu1fac called directly with the schedule's length.
void test_input_forms_and_raw_agreement() {
  for (int piv = 0; piv < 4; ++piv) {
    for (int t = 0; t < 6; ++t) {
      const Index m = irand(1, 40), n = piv == 3 ? m : irand(1, 40);
      Matrix A = random_matrix(m, n, irand(1, 5), piv == 3 ? 1.0 : (t % 2 ? 1.0 : 0.0));
      if (piv == 3) {  // TSP: make it symmetric
        Matrix S;
        S.m = S.n = m;
        std::vector<double> d(static_cast<std::size_t>(m * m), 0.0);
        for (std::size_t l = 0; l < A.tv.size(); ++l) {
          d[A.ti[l] + m * A.tj[l]] += A.tv[l];
          if (A.ti[l] != A.tj[l]) d[A.tj[l] + m * A.ti[l]] += A.tv[l];
        }
        for (Index j = 0; j < m; ++j)
          for (Index i = 0; i < m; ++i)
            if (d[i + m * j] != 0.0) S.add(i, j, i == j ? d[i + m * j] + 10.0 : d[i + m * j]);
        S.finish();
        A = S;
      }
      lusol::Options o;
      o.pivoting = static_cast<lusol::Pivoting>(piv);
      lusol::Factorization f1(o), f2(o), f3(o), f4(o);
      const auto s1 = f1.factorize(A.csc());
      const auto s2 = f2.factorize(A.csc32());
      // Triplets in CSC order give the same entry order as the CSC forms.
      Matrix B = A;
      B.ti = A.row;
      B.tv = A.val;
      B.tj.clear();
      for (Index j = 0; j < n; ++j)
        for (Index l = A.start[j]; l < A.start[j + 1]; ++l) B.tj.push_back(j);
      B.ti32.assign(B.ti.begin(), B.ti.end());
      B.tj32.assign(B.tj.begin(), B.tj.end());
      const auto s3 = f3.factorize(B.triplets());
      std::vector<Index> all(static_cast<std::size_t>(n));
      for (Index j = 0; j < n; ++j) all[j] = j;
      const auto s4 = f4.factorize(A.csc(), lusol::ColumnSelection<Index>{all});
      const std::string tag = " piv=" + std::to_string(piv) + " " + std::to_string(m) + "x" +
                              std::to_string(n);
      check(s1 == s2 && s1 == s3 && s1 == s4, "same status for every input form" + tag);
      const Logical L1 = logical(f1);
      check(L1 == logical(f2) && L1 == logical(f3) && L1 == logical(f4),
            "same factors for every input form" + tag);
      const auto st = f1.statistics();
      check(st.storage_length == schedule_first(m, n, static_cast<Index>(A.tv.size()), o.storage),
            "first attempt has the schedule's length" + tag);
      check(st.factor_attempts == 1, "the schedule's first length fits" + tag);
      const RawRun r = raw_factor(A, o, st.storage_length);
      check(r.result == L1, "factors bitwise equal to lu1fac at the same length" + tag);
      // kOk: full rank, nothing flagged within the rank (inform 0, or inform 1 on a
      // wide matrix whose only flagged columns lie beyond the rank m).
      const Index nsing = r.result.ints[0], nrank = r.result.rank;
      const bool full = nrank == std::min(m, n) && nsing == n - nrank;
      check(r.inform <= 1 && (full == (s1 == lusol::FactorStatus::kOk)) &&
                (r.inform == 0 || n > m || s1 == lusol::FactorStatus::kSingular),
            "status matches lu1fac's inform and rank" + tag);
      check(f1.rank() == r.result.rank && f1.has_factors() && f1.has_pivot_order(),
            "rank and state" + tag);
      check(static_cast<Index>(f1.row_order().size()) == m &&
                static_cast<Index>(f1.column_order().size()) == n &&
                std::equal(f1.row_order().begin(), f1.row_order().end(), r.result.p.begin()) &&
                std::equal(f1.column_order().begin(), f1.column_order().end(),
                           r.result.q.begin()),
            "row_order/column_order are p and q" + tag);
    }
  }
}

// The storage LUSOL runs with, and hence the result, depends on the input and
// the options only: not on capacity (reserve), earlier factorizations or copies.
void test_result_independent_of_history() {
  for (int piv = 0; piv < 3; ++piv) {
    for (int t = 0; t < 8; ++t) {
      const Index m = irand(20, 120), n = irand(20, 120);
      const Matrix A = random_matrix(m, n, irand(3, 12), t % 3 ? 1.0 : 0.0);
      const Matrix big = random_matrix(150, 150, 30, 1.0);
      lusol::Options o;
      o.pivoting = static_cast<lusol::Pivoting>(piv);
      const std::string tag = " piv=" + std::to_string(piv) + " t=" + std::to_string(t);
      lusol::Factorization fresh(o);
      const auto s0 = fresh.factorize(A.csc());
      const Logical L0 = logical(fresh);

      lusol::Factorization reserved(o);
      reserved.reserve(400, 400, 4000000);
      check(reserved.factorize(A.csc()) == s0 && logical(reserved) == L0,
            "same factors after reserve()" + tag);
      check(reserved.statistics().storage_length == fresh.statistics().storage_length &&
                reserved.statistics().storage_capacity >= 4000000,
            "reserve changes capacity, not the length used" + tag);

      lusol::Factorization reused(o);
      (void)reused.factorize(big.csc());
      (void)reused.factorize(A.csc());  // the arrays hold the old factors' entries
      check(logical(reused) == L0, "same factors after another factorization" + tag);

      lusol::Factorization copy = reused;
      (void)copy.factorize(big.csc());
      (void)copy.factorize(A.csc());
      check(logical(copy) == L0 && logical(reused) == L0, "copies are independent" + tag);

      // A first attempt that runs out of storage: retried with the schedule.
      lusol::Options tight = o;
      tight.storage.initial_length = static_cast<std::int64_t>(A.tv.size()) + 1;
      tight.storage.growth_factor = 1.25;
      lusol::Factorization f1(tight), f2(tight);
      reused.reserve(500, 500, 0);
      const auto st1 = f1.factorize(A.csc());
      (void)f2.factorize(big.csc());
      const auto st2 = f2.factorize(A.csc());
      const auto len = f1.statistics().storage_length;
      check(st1 == st2 && logical(f1) == logical(f2) &&
                f2.statistics().storage_length == len,
            "retries follow the same lengths whatever the history" + tag);
      check(f1.statistics().factor_attempts > 1, "a tight first length is retried" + tag);
      const RawRun r = raw_factor(A, tight, len);
      check(r.result == logical(f1), "retried factors equal lu1fac at the final length" + tag);
    }
  }
}

void test_statuses_and_rank() {
  {  // kOk and kSingular, rank of known-rank matrices
    for (Index r : {0, 1, 3, 7}) {
      // A = X Y', X 9 x r, Y 8 x r.
      Matrix A;
      A.m = 9;
      A.n = 8;
      std::vector<double> X(9 * 8), Y(8 * 8);
      for (auto& x : X) x = 2.0 * urand() - 1.0;
      for (auto& y : Y) y = 2.0 * urand() - 1.0;
      for (Index j = 0; j < 8; ++j)
        for (Index i = 0; i < 9; ++i) {
          double s = 0;
          for (Index k = 0; k < r; ++k) s += X[i + 9 * k] * Y[j + 8 * k];
          if (s != 0.0) A.add(i, j, s);
        }
      if (A.tv.empty()) A.add(0, 0, 0.0);  // an explicit zero (dropped)
      A.finish();
      for (int piv = 1; piv <= 2; ++piv) {  // TRP and TCP reveal the rank
        lusol::Options o;
        o.pivoting = static_cast<lusol::Pivoting>(piv);
        lusol::Factorization f(o);
        const auto st = f.factorize(A.triplets());
        check(st == (r == 8 ? lusol::FactorStatus::kOk : lusol::FactorStatus::kSingular),
              "status of a rank " + std::to_string(r) + " matrix");
        // rank() is LUSOL's nrank: pivots taken, including diagonals flagged as
        // small; cols - flagged_columns is the rank LUSOL reveals.
        const auto stt = f.statistics();
        check(f.rank() == stt.rank && f.rank() >= r && 8 - stt.flagged_columns == r,
              "rank " + std::to_string(r) + " revealed (piv " + std::to_string(piv) +
                  "): nrank " + std::to_string(f.rank()) + " flagged " +
                  std::to_string(stt.flagged_columns));
      }
    }
  }
  {  // A wide matrix of full row rank is kOk (LUSOL's inform 1 there).
    const Matrix A = random_matrix(5, 9, 3, 1.0);
    lusol::Factorization f;
    check(f.factorize(A.csc()) == lusol::FactorStatus::kOk && f.rank() == 5 &&
              f.statistics().flagged_columns == 4,
          "wide full row rank -> kOk");
  }
  {  // kNonFiniteInput: no factors
    Matrix A;
    A.m = A.n = 2;
    A.add(0, 0, 1.0);
    A.add(1, 1, std::numeric_limits<double>::quiet_NaN());
    A.finish();
    lusol::Factorization f;
    check(f.factorize(A.csc()) == lusol::FactorStatus::kNonFiniteInput && !f.has_factors() &&
              !f.has_pivot_order() && f.rank() == 0,
          "NaN input -> kNonFiniteInput, no factors");
    std::vector<std::int32_t> sel{0, 2};
    lusol::ColumnSelection<std::int32_t> s{sel, std::numeric_limits<double>::infinity()};
    check(f.factorize(A.csc32(), s) == lusol::FactorStatus::kNonFiniteInput,
          "Inf slack value -> kNonFiniteInput");
  }
  {  // kNoDiagonalPivot (TSP)
    Matrix A;
    A.m = A.n = 3;
    A.add(1, 0, 1.0);
    A.add(0, 1, 1.0);
    A.add(2, 1, 1.0);
    A.add(1, 2, 1.0);
    A.finish();
    lusol::Options o;
    o.pivoting = lusol::Pivoting::kSymmetric;
    lusol::Factorization f(o);
    check(f.factorize(A.csc()) == lusol::FactorStatus::kNoDiagonalPivot && !f.has_factors(),
          "TSP without a diagonal pivot -> kNoDiagonalPivot");
    Matrix R = random_matrix(3, 4, 2);
    check_throws<std::invalid_argument>([&] { (void)f.factorize(R.csc()); },
                                        "TSP on a rectangular matrix throws");
  }
  {  // kOutOfStorage: max_length reached, no factors
    const Matrix A = random_matrix(60, 60, 20, 1.0);
    lusol::Options o;
    o.storage.max_length = static_cast<std::int64_t>(A.tv.size()) + 10;
    lusol::Factorization f(o);
    check(f.factorize(A.csc()) == lusol::FactorStatus::kOutOfStorage && !f.has_factors() &&
              f.statistics().storage_length <= o.storage.max_length,
          "max_length reached -> kOutOfStorage within the limit");
    o.storage.max_length = static_cast<std::int64_t>(A.tv.size()) - 1;
    f.set_options(o);
    check(f.factorize(A.csc()) == lusol::FactorStatus::kOutOfStorage &&
              f.statistics().factor_attempts == 0,
          "max_length below the input size -> kOutOfStorage without an attempt");
    o.storage.max_length = 0;
    f.set_options(o);
    check(f.factorize(A.csc()) == lusol::FactorStatus::kOk, "no limit -> kOk");
  }
  {  // keep_factors = false: rank and orders, no factors
    const Matrix A = random_matrix(30, 30, 4, 1.0);
    lusol::Options o;
    o.keep_factors = false;
    lusol::Factorization f(o);
    check(f.factorize(A.csc()) == lusol::FactorStatus::kOk && !f.has_factors() &&
              f.has_pivot_order() && f.rank() == 30 && f.row_order().size() == 30,
          "keep_factors = false: rank and orders only");
    lusol::Factorization g;
    check(g.factorize(A.csc()) == lusol::FactorStatus::kOk && g.rank() == f.rank(),
          "same rank with keep_factors");
    // Switching keep_factors on afterwards does not create factors (R7).
    o.keep_factors = true;
    f.set_options(o);
    check(!f.has_factors(), "set_options does not change what the factorization kept");
  }
}

// Input checks (std::invalid_argument); with a column selection only the
// selected columns are read.
void test_input_checks() {
  lusol::Factorization f;
  const std::vector<Index> ri{0, 1, 2};
  const std::vector<double> vv{1, 1, 1};
  {
    const std::vector<Index> cs{0, 2, 1, 3};  // decreasing
    check_throws<std::invalid_argument>(
        [&] { (void)f.factorize(lusol::CscView<Index>{3, 3, cs, ri, vv}); },
        "decreasing col_start throws");
    check(!f.has_factors(), "no factors after a rejected input");
  }
  {
    const std::vector<Index> cs{1, 1, 2, 3};  // first entry not 0
    check_throws<std::invalid_argument>(
        [&] { (void)f.factorize(lusol::CscView<Index>{3, 3, cs, ri, vv}); },
        "col_start[0] != 0 throws");
  }
  {
    const std::vector<Index> cs{0, 1, 2};  // wrong size
    check_throws<std::invalid_argument>(
        [&] { (void)f.factorize(lusol::CscView<Index>{3, 3, cs, ri, vv}); },
        "col_start size throws");
  }
  {
    const std::vector<Index> cs{0, 1, 2, 4};  // past the end of row_index
    check_throws<std::invalid_argument>(
        [&] { (void)f.factorize(lusol::CscView<Index>{3, 3, cs, ri, vv}); },
        "col_start beyond row_index throws");
  }
  // A negative col_start entry of a selected column (only selected columns are
  // read): the check comes before any indexing (ASan: no read before row_index).
  const auto negative_start = [&](auto tag) {
    using I = decltype(tag);
    const std::vector<I> cs{0, -3, 2}, r{0, 1, 2};
    const std::vector<I> sel{1};
    const lusol::CscView<I> A{3, 2, cs, r, vv};
    check_throws<std::invalid_argument>(
        [&] { (void)f.factorize(A, lusol::ColumnSelection<I>{sel, 1.0}); },
        "negative col_start of a selected column throws");
    check_throws<std::invalid_argument>([&] { (void)f.factorize(A); },
                                        "negative col_start throws (no selection)");
    check(!f.has_factors(), "no factors after a negative col_start");
  };
  negative_start(std::int32_t{});
  negative_start(std::int64_t{});
  {
    // Sizes at the limit of the index type: no overflow of cols + 1 or cols + rows.
    const std::vector<Index> cs{0, 1, 2, 3};
    check_throws<std::invalid_argument>(
        [&] {
          (void)f.factorize(lusol::CscView<Index>{3, std::numeric_limits<Index>::max(), cs, ri, vv});
        },
        "cols = max throws");
    const lusol::CscView<Index> A{3, 3, cs, ri, vv};
    const std::vector<Index> sel{std::numeric_limits<Index>::max()};
    check_throws<std::invalid_argument>(
        [&] { (void)f.factorize(A, lusol::ColumnSelection<Index>{sel, 1.0}); },
        "selected column = max throws");
  }
  {
    const std::vector<Index> cs{0, 1, 2, 3}, rbad{0, 3, 2};
    check_throws<std::invalid_argument>(
        [&] { (void)f.factorize(lusol::CscView<Index>{3, 3, cs, rbad, vv}); },
        "row index out of range throws");
    const std::vector<Index> rdup{0, 0, 2}, cs2{0, 2, 2, 3};
    check_throws<std::invalid_argument>(
        [&] { (void)f.factorize(lusol::CscView<Index>{3, 3, cs2, rdup, vv}); },
        "duplicate entry throws");
    check(!f.has_factors(), "no factors after a duplicate entry");
  }
  {
    const std::vector<Index> ti{0, 1}, tj{0, 2};
    const std::vector<double> tv{1, 1};
    check_throws<std::invalid_argument>(
        [&] { (void)f.factorize(lusol::TripletView<Index>{2, 2, ti, tj, tv}); },
        "triplet column out of range throws");
    const std::vector<double> tv3{1, 1, 1};
    check_throws<std::invalid_argument>(
        [&] { (void)f.factorize(lusol::TripletView<Index>{2, 2, ti, tj, tv3}); },
        "triplet sizes differ throws");
  }
  {  // Selection: columns 1 and 2 are broken (past the end, decreasing), not selected.
    const std::vector<Index> cs{0, 1, 9, 1, 2}, r2{0, 2};
    const std::vector<double> v2{1, 1};
    const std::vector<Index> sel{0, 3, 5};  // columns 0, 3 of A and the slack of row 1
    const lusol::CscView<Index> A{3, 4, cs, r2, v2};
    check(f.factorize(A, lusol::ColumnSelection<Index>{sel, 2.0}) == lusol::FactorStatus::kOk &&
              f.rank() == 3,
          "unselected columns are not read");
    const std::vector<Index> sel_bad{0, 2};
    check_throws<std::invalid_argument>(
        [&] { (void)f.factorize(A, lusol::ColumnSelection<Index>{sel_bad}); },
        "a selected decreasing column throws");
    const std::vector<Index> sel_bad2{1};
    check_throws<std::invalid_argument>(
        [&] { (void)f.factorize(A, lusol::ColumnSelection<Index>{sel_bad2}); },
        "a selected column past the end throws");
    const std::vector<Index> sel_range{0, 7};
    check_throws<std::invalid_argument>(
        [&] { (void)f.factorize(A, lusol::ColumnSelection<Index>{sel_range}); },
        "a selection beyond [A, I] throws");
    const std::vector<Index> sel_twice{0, 0, 5};
    check(f.factorize(A, lusol::ColumnSelection<Index>{sel_twice}) ==
              lusol::FactorStatus::kSingular && f.rank() == 2,
          "a column selected twice -> kSingular");
  }
}

// ---------------------------------------------------------------------------
// Solves and products
// ---------------------------------------------------------------------------

// lu6sol / lu6mul called directly on an object's arrays (small = parmlu[2]).
struct RawOps {
  const lusol::Factorization& f;
  double raw_sol(Index mode, std::vector<double>& v, std::vector<double>& w, double small) const {
    const auto& s = lusol::detail::FactorizationAccess::impl(f);
    std::vector<Index> lp(s.luparm.begin(), s.luparm.end());
    std::vector<double> pl(s.parmlu.begin(), s.parmlu.end());
    pl[2] = small;
    Index inform = 0;
    lusol::raw::lu6sol(mode, s.m, s.n, v.data(), w.empty() ? nullptr : w.data(), s.lena,
                       lp.data(), pl.data(), s.a.data(), s.indc.data(), s.indr.data(),
                       s.p.data(), s.q.data(), s.lenc.data(), s.lenr.data(), s.locc.data(),
                       s.locr.data(), inform);
    return pl[19];
  }
  void raw_mul(Index mode, std::vector<double>& v, std::vector<double>& w) const {
    const auto& s = lusol::detail::FactorizationAccess::impl(f);
    std::vector<Index> lp(s.luparm.begin(), s.luparm.end());
    std::vector<double> pl(s.parmlu.begin(), s.parmlu.end());
    lusol::raw::lu6mul(mode, s.m, s.n, v.data(), w.empty() ? nullptr : w.data(), s.lena,
                       lp.data(), pl.data(), s.a.data(), s.indc.data(), s.indr.data(),
                       s.p.data(), s.q.data(), s.lenc.data(), s.lenr.data(), s.locc.data(),
                       s.locr.data());
  }
};

bool same(const std::vector<double>& x, const std::vector<double>& y) {
  if (x.size() != y.size()) return false;
  for (std::size_t t = 0; t < x.size(); ++t)
    if (!same_bits(x[t], y[t])) return false;
  return true;
}
bool same(std::span<const double> x, const std::vector<double>& y) {
  return same(std::vector<double>(x.begin(), x.end()), y);
}

std::vector<double> random_vector(Index k, double scale = 1.0) {
  std::vector<double> v(static_cast<std::size_t>(k));
  for (auto& x : v) x = scale * (2.0 * urand() - 1.0);
  return v;
}

// Every solve and product of the class equals the routine called with the same
// zero tolerance, bitwise; the convenience, const and partial forms agree.
void test_solves_match_routines() {
  for (int piv = 0; piv < 4; ++piv) {
    for (int t = 0; t < 10; ++t) {
      Index m = irand(1, 30), n = irand(1, 30);
      if (piv == 3) n = m;
      Matrix A = random_matrix(m, n, irand(1, 4), piv == 3 || t % 3 ? 1.0 : 0.0);
      if (piv == 3) {  // symmetric, diagonally dominant
        Matrix S;
        S.m = S.n = m;
        for (Index i = 0; i < m; ++i) S.add(i, i, 10.0 + urand());
        for (Index i = 1; i < m; ++i) {
          const double x = urand();
          S.add(i, i - 1, x);
          S.add(i - 1, i, x);
        }
        S.finish();
        A = S;
      }
      for (double tol : {0.0, 3.0e-13}) {
        lusol::Options o;
        o.pivoting = static_cast<lusol::Pivoting>(piv);
        o.solve_zero_tolerance = tol;
        lusol::Factorization f(o);
        (void)f.factorize(A.csc());
        const RawOps r{f};
        const std::string tag = " piv=" + std::to_string(piv) + " " + std::to_string(m) + "x" +
                                std::to_string(n) + " tol=" + std::to_string(tol);
        lusol::SolveWorkspace ws;
        const auto b = random_vector(m), c = random_vector(n);
        // A x = b.
        std::vector<double> x1(n), x2(n), v = b, w(n);
        const double r1 = f.solve(b, x1).residual;
        const double r2 = std::as_const(f).solve(b, x2, ws).residual;
        const double r3 = r.raw_sol(5, v, w, tol);
        check(same(x1, w) && same(x2, w) && same_bits(r1, r3) && same_bits(r2, r3),
              "solve == lu6sol mode 5" + tag);
        std::vector<double> lb = b, x3(n);
        f.solve_l(lb);
        const double r4 = f.solve_u(lb, x3).residual;
        check(same(x3, w) && same_bits(r4, r3), "solve_l + solve_u == solve" + tag);
        // A' y = c.
        std::vector<double> y1(m), y2(m), vy(m), wc = c;
        const double s1 = f.solve_transpose(c, y1).residual;
        const double s2 = std::as_const(f).solve_transpose(c, y2, ws).residual;
        const double s3 = r.raw_sol(6, vy, wc, tol);
        check(same(y1, vy) && same(y2, vy) && same_bits(s1, s3) && same_bits(s2, s3),
              "solve_transpose == lu6sol mode 6" + tag);
        std::vector<double> cu = c, y3(m);
        const double s4 = f.solve_u_transpose(cu, y3).residual;
        f.solve_l_transpose(y3);
        check(same(y3, vy) && same_bits(s4, s3),
              "solve_u_transpose + solve_l_transpose == solve_transpose" + tag);
        // Partial solves against modes 1-4.
        std::vector<double> e = b, none;
        (void)r.raw_sol(1, e, none, tol);
        std::vector<double> g = b;
        f.solve_l(g);
        check(same(g, e), "solve_l == mode 1" + tag);
        e = b;
        (void)r.raw_sol(2, e, none, tol);
        g = b;
        f.solve_l_transpose(g);
        check(same(g, e), "solve_l_transpose == mode 2" + tag);
        // LSolvedColumn uses drop_tolerance, as the updates do.
        lusol::LSolvedColumn spike;
        f.solve_l(b, spike);
        e = b;
        (void)r.raw_sol(1, e, none, o.drop_tolerance);
        check(same(spike.values(), e), "solve_l into LSolvedColumn == mode 1 with small" + tag);
        // Products against lu6mul.
        std::vector<double> px = random_vector(n), py(m), ry(m), rx = px;
        f.multiply(px, py);
        r.raw_mul(5, ry, rx);
        check(same(py, ry) && same(rx, px), "multiply == lu6mul mode 5" + tag);
        std::vector<double> qy = random_vector(m), qx(n), sy = qy, sx(n);
        f.multiply_transpose(qy, qx, ws);
        r.raw_mul(6, sy, sx);
        check(same(qx, sx), "multiply_transpose == lu6mul mode 6" + tag);
        for (Index mode = 1; mode <= 4; ++mode) {
          std::vector<double> vm = random_vector(m), wn = random_vector(n);
          std::vector<double> rv = vm, rw = wn;
          r.raw_mul(mode, rv, rw);
          if (mode == 1) f.multiply_l(vm);
          if (mode == 2) f.multiply_l_transpose(vm);
          if (mode == 3) f.multiply_u(wn, vm);
          if (mode == 4) f.multiply_u_transpose(vm, wn);
          check(same(vm, rv) && same(wn, rw),
                "multiply_* == lu6mul mode " + std::to_string(mode) + tag);
        }
      }
    }
  }
}

double max_abs(const std::vector<double>& v) {
  double r = 0;
  for (double x : v) r = std::max(r, std::abs(x));
  return r;
}

// Dense y = A x for a Matrix.
std::vector<double> times(const Matrix& A, const std::vector<double>& x) {
  std::vector<double> y(static_cast<std::size_t>(A.m), 0.0);
  for (std::size_t l = 0; l < A.tv.size(); ++l) y[A.ti[l]] += A.tv[l] * x[A.tj[l]];
  return y;
}
std::vector<double> times_t(const Matrix& A, const std::vector<double>& y) {
  std::vector<double> x(static_cast<std::size_t>(A.n), 0.0);
  for (std::size_t l = 0; l < A.tv.size(); ++l) x[A.tj[l]] += A.tv[l] * y[A.ti[l]];
  return x;
}

void test_solve_accuracy_and_tolerance() {
  // Nonsingular square systems: small residuals for A x = b and A' y = c.
  for (int t = 0; t < 20; ++t) {
    const Index m = irand(5, 80);
    const Matrix A = random_matrix(m, m, 4, 1.0);
    lusol::Factorization f;
    if (f.factorize(A.csc()) != lusol::FactorStatus::kOk) continue;
    const auto x0 = random_vector(m);
    const auto b = times(A, x0);
    std::vector<double> x(m), y(m);
    (void)f.solve(b, x);
    std::vector<double> d(m);
    for (Index i = 0; i < m; ++i) d[i] = x[i] - x0[i];
    check(max_abs(d) < 1e-10, "A x = b solved accurately");
    const auto c = times_t(A, x0);
    (void)f.solve_transpose(c, y);
    for (Index i = 0; i < m; ++i) d[i] = y[i] - x0[i];
    check(max_abs(d) < 1e-10, "A' y = c solved accurately");
    std::vector<double> p(m);
    f.multiply(x0, p);
    for (Index i = 0; i < m; ++i) d[i] = p[i] - b[i];
    check(max_abs(d) < 1e-12 * (1 + max_abs(b)), "multiply reproduces A x");
  }
  // solve_zero_tolerance (R4): with the default 0 a tiny right-hand side is
  // solved like any other; with LUSOL's absolute tolerance it becomes x = 0.
  {
    Matrix A;
    A.m = A.n = 2;
    A.add(0, 0, 2.0);
    A.add(0, 1, 1.0);
    A.add(1, 1, 4.0);
    A.finish();
    for (double scale : {1.0, 1e-10, 1e-13, 1e-14, 1e-200}) {
      lusol::Factorization f;
      (void)f.factorize(A.csc());
      const std::vector<double> b{3 * scale, 4 * scale};
      std::vector<double> x(2);
      (void)f.solve(b, x);
      check(std::abs(x[0] / scale - 1) < 1e-15 && std::abs(x[1] / scale - 1) < 1e-15,
            "default solve_zero_tolerance: scale " + std::to_string(scale) + " solved");
    }
    lusol::Options o;
    o.solve_zero_tolerance = o.drop_tolerance;  // LUSOL's solves
    lusol::Factorization f(o);
    (void)f.factorize(A.csc());
    const std::vector<double> b{3e-14, 4e-14};
    std::vector<double> x(2);
    (void)f.solve(b, x);
    check(x[0] == 0 && x[1] == 0, "solve_zero_tolerance = drop_tolerance: LUSOL gives x = 0");
  }
  // Residual (R3): consistent singular systems give a rounding-level residual,
  // inconsistent ones a residual of the size of the inconsistency.
  int consistent_small = 0, consistent_total = 0;
  for (int t = 0; t < 200; ++t) {
    const Index m = 6;
    Matrix A;
    A.m = A.n = m;
    std::vector<double> D(static_cast<std::size_t>(m * m));
    for (Index i = 0; i < m; ++i) {
      for (Index j = 0; j < m - 1; ++j) D[i + m * j] = urand() + 0.1;
      D[i + m * (m - 1)] = D[i] + D[i + m];  // last column = first + second
    }
    for (Index j = 0; j < m; ++j)
      for (Index i = 0; i < m; ++i) A.add(i, j, D[i + m * j]);
    A.finish();
    lusol::Factorization f;
    if (f.factorize(A.csc()) != lusol::FactorStatus::kSingular) continue;
    std::vector<double> b(m, 0.0), x(m);
    for (Index i = 0; i < m; ++i)
      for (Index j = 0; j < m; ++j) b[i] += D[i + m * j];
    ++consistent_total;
    if (f.solve(b, x).residual <= 1e-13 * max_abs(b)) ++consistent_small;
  }
  // Inconsistent: a zero row, b with a 1 there. (A dense block that is
  // numerically singular can keep its small pivot within the rank, as LUSOL's
  // dense phase stores every pivot; then nothing lies beyond the rank.)
  for (int t = 0; t < 20; ++t) {
    const Index m = irand(3, 30);
    Matrix A = random_matrix(m, m, 3, 1.0);
    Matrix Z;
    Z.m = Z.n = m;
    for (std::size_t l = 0; l < A.tv.size(); ++l)
      if (A.ti[l] != m - 1) Z.add(A.ti[l], A.tj[l], A.tv[l]);
    Z.finish();
    lusol::Factorization f;
    check(f.factorize(Z.csc()) == lusol::FactorStatus::kSingular && f.rank() < m,
          "a zero row: singular");
    std::vector<double> b = random_vector(m), x(m);
    b[m - 1] = 0.5;
    const double res = f.solve(b, x).residual;
    check(res >= 0.5 && res < 0.5 + 1e-12 * (1 + max_abs(b)) * m,
          "inconsistent system: residual of the inconsistency's size");
  }
  check(consistent_total > 150 && consistent_small == consistent_total,
        "consistent singular systems: rounding-level residual (" +
            std::to_string(consistent_small) + " of " + std::to_string(consistent_total) + ")");
}

void test_solve_misuse_and_state() {
  const Matrix A = random_matrix(4, 4, 2, 1.0);
  std::vector<double> b(4, 1.0), x(4), small(3);
  lusol::Factorization f;
  check_throws<std::logic_error>([&] { (void)f.solve(b, x); }, "solve before factorize throws");
  (void)f.factorize(A.csc());
  check_throws<std::invalid_argument>([&] { (void)f.solve(small, x); }, "solve: wrong b size");
  check_throws<std::invalid_argument>([&] { (void)f.solve(b, small); }, "solve: wrong x size");
  check_throws<std::invalid_argument>([&] { f.solve_l(small); }, "solve_l: wrong size");
  check_throws<std::invalid_argument>([&] { f.multiply(small, x); }, "multiply: wrong size");
  // keep_factors = false, then switched on (R7): no factors, solves throw.
  lusol::Options o;
  o.keep_factors = false;
  lusol::Factorization g(o);
  (void)g.factorize(A.csc());
  o.keep_factors = true;
  g.set_options(o);
  check_throws<std::logic_error>([&] { (void)g.solve(b, x); },
                                 "solve after keep_factors = false throws (also when switched on)");
  // A failed factorization leaves no factors.
  Matrix N = A;
  N.val[0] = std::numeric_limits<double>::quiet_NaN();
  (void)f.factorize(N.csc());
  check_throws<std::logic_error>([&] { (void)f.solve(b, x); }, "solve after a failure throws");
  // Moved-from objects (R10): copying one does not crash; the copy is moved-from too.
  lusol::Factorization h;
  (void)h.factorize(A.csc());
  lusol::Factorization moved = std::move(h);
  lusol::Factorization copy = h;  // NOLINT: copy of a moved-from object
  check(!copy.has_factors() && !h.has_factors() && moved.has_factors(),
        "moved-from object: copy works, no factors");
  copy = moved;
  check(copy.has_factors(), "assigning to a moved-from object");
  // SolveWorkspace grows on first use.
  lusol::SolveWorkspace ws;
  (void)std::as_const(moved).solve(b, x, ws);
  check(ws.size() >= 4, "SolveWorkspace grows to max(rows, cols)");
}

// Const solves from several threads on one object, each with its own
// workspace, give bitwise the serial results.
void test_concurrent_solves() {
  const Index m = 200;
  const Matrix A = random_matrix(m, m, 5, 1.0);
  lusol::Factorization f;
  (void)f.factorize(A.csc());
  const int nthreads = 4, per = 50;
  std::vector<std::vector<double>> rhs, expect_x, expect_y;
  for (int t = 0; t < nthreads * per; ++t) {
    rhs.push_back(random_vector(m));
    std::vector<double> x(m), y(m);
    (void)f.solve(rhs.back(), x);
    (void)f.solve_transpose(rhs.back(), y);
    expect_x.push_back(x);
    expect_y.push_back(y);
  }
  std::vector<int> ok(nthreads, 0);
  std::vector<std::thread> pool;
  for (int th = 0; th < nthreads; ++th) {
    pool.emplace_back([&, th] {
      lusol::SolveWorkspace ws;
      const lusol::Factorization& cf = f;
      std::vector<double> x(m), y(m), v(m), u(m);
      for (int t = th * per; t < (th + 1) * per; ++t) {
        (void)cf.solve(rhs[t], x, ws);
        (void)cf.solve_transpose(rhs[t], y, ws);
        v = rhs[t];
        cf.solve_l(v);
        (void)cf.solve_u(v, u);
        cf.multiply(x, v);
        if (same(x, expect_x[t]) && same(y, expect_y[t]) && same(u, expect_x[t])) ++ok[th];
      }
    });
  }
  for (auto& t : pool) t.join();
  int total = 0;
  for (int k : ok) total += k;
  check(total == nthreads * per, "concurrent const solves equal the serial results");
}

// ---------------------------------------------------------------------------
// Views of L and U, pivots, singularities, slack repair
// ---------------------------------------------------------------------------

void test_views() {
  for (int piv = 0; piv < 3; ++piv) {
    for (int t = 0; t < 12; ++t) {
      const Index m = irand(1, 40), n = irand(1, 40);
      const Matrix A = random_matrix(m, n, irand(1, 5), t % 2 ? 1.0 : 0.0);
      lusol::Options o;
      o.pivoting = static_cast<lusol::Pivoting>(piv);
      lusol::Factorization f(o);
      (void)f.factorize(A.csc());
      const std::string tag = " piv=" + std::to_string(piv) + " " + std::to_string(m) + "x" +
                              std::to_string(n);
      const Index r = f.rank();
      check(f.l_initial_size() == f.l_size() && f.l_size() == f.statistics().l_nonzeros,
            "l sizes after a factorization" + tag);
      // Applying the L entries in order is solve_l.
      auto v = random_vector(m), e = v;
      for (Index t2 = 0; t2 < f.l_size(); ++t2) {
        const lusol::LEntry le = f.l_entry(t2);
        v[le.row] += le.value * v[le.pivot_row];
      }
      f.solve_l(e);
      bool eq = true;
      for (Index i = 0; i < m; ++i) eq = eq && v[i] == e[i];
      check(eq, "applying l_entry in order equals solve_l" + tag);
      // u_row: U w from the rows equals multiply_u; diagonal first, at q[k].
      const auto w = random_vector(n);
      std::vector<double> uw(m, 0.0), um(m);
      bool rows_ok = true;
      Index stored = 0;
      std::vector<double> colmax(n, 0.0);
      for (Index k = 0; k < r; ++k) {
        const lusol::URow u = f.u_row(k);
        rows_ok = rows_ok && u.row == f.row_order()[k] && u.column == f.column_order()[k] &&
                  same_bits(u.diagonal, f.pivot(k)) && u.columns.size() == u.values.size();
        double sum = u.diagonal * w[u.column];
        colmax[u.column] = std::max(colmax[u.column], std::abs(u.diagonal));
        for (std::size_t t2 = 0; t2 < u.columns.size(); ++t2) {
          sum += u.values[t2] * w[u.columns[t2]];
          colmax[u.columns[t2]] = std::max(colmax[u.columns[t2]], std::abs(u.values[t2]));
        }
        uw[u.row] = sum;
        stored += 1 + static_cast<Index>(u.columns.size());
      }
      f.multiply_u(w, um);
      for (Index i = 0; i < m; ++i)
        rows_ok = rows_ok && std::abs(uw[i] - um[i]) <= 1e-13 * (1 + std::abs(um[i]));
      check(rows_ok, "u_row: rows, diagonal first at q[k], U w" + tag);
      check(stored == f.statistics().u_nonzeros, "u_nonzeros counts the stored entries" + tag);
      // singularities: positions beyond the rank and flagged diagonals.
      const auto sing = f.singularities();
      const auto st = f.statistics();
      Index beyond = 0, inside = 0;
      bool sing_ok = true;
      for (const auto& x : sing) {
        sing_ok = sing_ok && x.column == (x.position < n ? f.column_order()[x.position] : -1) &&
                  x.row == (x.position < m ? f.row_order()[x.position] : -1);
        if (x.position >= r) {
          ++beyond;
          sing_ok = sing_ok && x.diagonal == 0.0;
        } else {
          ++inside;
          sing_ok = sing_ok && same_bits(x.diagonal, std::abs(f.pivot(x.position)));
        }
      }
      check(sing_ok && beyond == std::max(m, n) - r, "singularities: positions" + tag);
      check(st.flagged_columns == inside + (n - r), "singularities match nsing" + tag);
      check(f.factorize(A.csc()) == (beyond + inside == std::max(m, n) - std::min(m, n)
                                         ? lusol::FactorStatus::kOk
                                         : lusol::FactorStatus::kSingular),
            "status agrees with singularities" + tag);
      // column_u_max is max |U(:, j)| (slack columns: 1 by lu1slk).
      bool cm = true;
      for (Index k = st.slacks; k < r; ++k) {
        const Index j = f.column_order()[k];
        cm = cm && same_bits(f.column_u_max(j), colmax[j]);
      }
      check(cm, "column_u_max = max |U(:, j)|" + tag);
    }
  }
  lusol::Factorization f;
  check_throws<std::logic_error>([&] { (void)f.u_row(0); }, "u_row without factors throws");
  check_throws<std::logic_error>([&] { (void)f.singularities(); },
                                 "singularities without a factorization throws");
  const Matrix A = random_matrix(5, 5, 2, 1.0);
  (void)f.factorize(A.csc());
  check_throws<std::invalid_argument>([&] { (void)f.u_row(5); }, "u_row out of range");
  check_throws<std::invalid_argument>([&] { (void)f.l_entry(-1); }, "l_entry out of range");
  check_throws<std::invalid_argument>([&] { (void)f.column_u_max(5); },
                                      "column_u_max out of range");
}

// LUSOL's slack repair (R13). B = [A, I](:, basis) square; repeat: factorize,
// replace column `column` by the slack of `row` for every singularity.
struct RepairStats {
  int cases = 0, beyond_only = 0, beyond_only_one_round = 0, inside = 0, inside_more_rounds = 0;
  int max_rounds = 0, failures = 0;
};

void repair_case(const Matrix& A, std::vector<Index> basis, lusol::Pivoting piv, RepairStats& rs) {
  lusol::Options o;
  o.pivoting = piv;
  lusol::Factorization f(o);
  const Index m = A.m;
  auto st = f.factorize(A.csc(), lusol::ColumnSelection<Index>{basis});
  if (st == lusol::FactorStatus::kOk) return;
  ++rs.cases;
  // Columns that are not distinct slacks: structural ones and repeated slacks.
  Index structural = 0;
  {
    std::vector<char> seen(static_cast<std::size_t>(m), 0);
    for (Index c : basis) {
      if (c < A.n || seen[c - A.n]) ++structural;
      if (c >= A.n) seen[c - A.n] = 1;
    }
  }
  bool inside = false;
  for (const auto& s : f.singularities()) inside = inside || s.position < f.rank();
  int rounds = 0;
  while (st == lusol::FactorStatus::kSingular && rounds <= structural) {
    // Slacks are pivoted first and never flagged.
    for (const auto& s : f.singularities()) {
      check(basis[s.column] < A.n || s.position >= f.statistics().slacks,
            "repair: a slack is never flagged");
      basis[s.column] = A.n + s.row;
    }
    ++rounds;
    st = f.factorize(A.csc(), lusol::ColumnSelection<Index>{basis});
  }
  rs.max_rounds = std::max(rs.max_rounds, rounds);
  if (st != lusol::FactorStatus::kOk || rounds > structural) {
    ++rs.failures;
    if (rs.failures <= 3) {
      std::printf(
          "repair failure: m %ld n %ld piv %d rounds %d structural %ld status %d rank %ld\n",
          (long)A.m, (long)A.n, (int)piv, rounds, (long)structural, (int)st, (long)f.rank());
      for (const auto& s : f.singularities())
        std::printf("  k %ld col %ld row %ld diag %g basis %ld\n", (long)s.position, (long)s.column,
                    (long)s.row, s.diagonal, (long)basis[s.column]);
    }
  }
  if (inside) {
    ++rs.inside;
    if (rounds > 1) ++rs.inside_more_rounds;
  } else {
    ++rs.beyond_only;
    if (rounds == 1) ++rs.beyond_only_one_round;
  }
  (void)m;
}

void test_slack_repair() {
  RepairStats rs;
  // (1) Random sparse bases with duplicated and dependent columns.
  for (int piv = 0; piv < 3; ++piv) {
    for (int t = 0; t < 150; ++t) {
      const Index m = irand(4, 40), n = irand(m, 3 * m);
      Matrix A = random_matrix(m, n, irand(1, 4), 0.0);
      // A few columns that are combinations of earlier ones.
      for (int d = 0; d < 3; ++d) {
        const Index j = irand(2, n - 1), j1 = irand(0, j - 1), j2 = irand(0, j - 1);
        std::vector<double> col(m, 0.0);
        for (std::size_t l = 0; l < A.tv.size(); ++l)
          if (A.tj[l] == j1 || A.tj[l] == j2) col[A.ti[l]] += A.tv[l];
        Matrix B;
        B.m = m;
        B.n = n;
        for (std::size_t l = 0; l < A.tv.size(); ++l)
          if (A.tj[l] != j) B.add(A.ti[l], A.tj[l], A.tv[l]);
        for (Index i = 0; i < m; ++i)
          if (col[i] != 0.0) B.add(i, j, col[i]);
        B.finish();
        A = B;
      }
      std::vector<Index> basis(m);
      for (Index k = 0; k < m; ++k) basis[k] = irand(0, n + m - 1);
      repair_case(A, basis, static_cast<lusol::Pivoting>(piv), rs);
    }
  }
  // (2) Dense 3 x 3 integer matrices with entries in {-1, 0, 1, 2}, exactly
  // singular: the dense phase keeps a zero or tiny pivot within the rank.
  const double vals[4] = {-1, 0, 1, 2};
  for (int code = 0; code < 4 * 4 * 4 * 4 * 4 * 4 * 4 * 4 * 4; code += 7) {
    Matrix A;
    A.m = A.n = 3;
    double D[9];
    int c = code;
    for (double& x : D) {
      x = vals[c % 4];
      c /= 4;
    }
    const double det = D[0] * (D[4] * D[8] - D[7] * D[5]) - D[3] * (D[1] * D[8] - D[7] * D[2]) +
                       D[6] * (D[1] * D[5] - D[4] * D[2]);
    if (det != 0.0) continue;
    for (Index j = 0; j < 3; ++j)
      for (Index i = 0; i < 3; ++i)
        if (D[i + 3 * j] != 0.0) A.add(i, j, D[i + 3 * j]);
    if (A.tv.empty()) continue;
    A.finish();
    for (int piv = 0; piv < 3; ++piv)
      repair_case(A, {0, 1, 2}, static_cast<lusol::Pivoting>(piv), rs);
  }
  std::printf(
      "slack repair: %d singular bases; %d with entries beyond the rank only (%d repaired in one "
      "round); %d with a flagged diagonal within the rank (%d needed more than one round); "
      "at most %d rounds\n",
      rs.cases, rs.beyond_only, rs.beyond_only_one_round, rs.inside, rs.inside_more_rounds,
      rs.max_rounds);
  check(rs.failures == 0, "slack repair ends with kOk within the structural column count");
  check(rs.beyond_only > 50 && rs.beyond_only_one_round == rs.beyond_only,
        "entries beyond the rank only: one round repairs");
  check(rs.inside > 10, "cases with a flagged diagonal within the rank exist");
  // (3) A flagged diagonal within the rank that one round does not repair:
  // column 0 is tiny (pivoted first by TPP, diagonal flagged at position 0),
  // and rows 1..3 of columns 1..3 are dependent (row 3 = row 1 + row 2), so
  // replacing column 0 by the slack of its pivot row 0 gives a singular B.
  {
    const double D[4][4] = {
        {1.7192274887654136e-12, 1.1848781644470021, -1.3492146808067595, 0.72907542699189432},
        {1.1733205910343081e-12, -0.66556355836384296, 0.96161656219150915, 1.721528015315954},
        {1.0434957592031759e-12, -1.4003775278565207, 1.9011327969913026, 1.7990386594880892},
        {0, -2.0659410862203638, 2.8627493591828115, 3.5205666748040434}};
    Matrix A;
    A.m = A.n = 4;
    for (Index j = 0; j < 4; ++j)
      for (Index i = 0; i < 4; ++i)
        if (D[i][j] != 0.0) A.add(i, j, D[i][j]);
    A.finish();
    std::vector<Index> basis{0, 1, 2, 3};
    lusol::Factorization f;
    auto st = f.factorize(A.csc(), lusol::ColumnSelection<Index>{basis});
    auto sing = f.singularities();
    check(st == lusol::FactorStatus::kSingular && sing.size() == 1 && sing[0].position == 0 &&
              f.rank() == 4,
          "repair example: flagged diagonal at position 0 within the rank");
    for (const auto& x : sing) basis[x.column] = A.n + x.row;
    st = f.factorize(A.csc(), lusol::ColumnSelection<Index>{basis});
    check(st == lusol::FactorStatus::kSingular && f.rank() == 3,
          "repair example: one round leaves B singular");
    for (const auto& x : f.singularities()) basis[x.column] = A.n + x.row;
    check(f.factorize(A.csc(), lusol::ColumnSelection<Index>{basis}) == lusol::FactorStatus::kOk,
          "repair example: the second round repairs");
  }
}

// ---------------------------------------------------------------------------
// Updates
// ---------------------------------------------------------------------------

// A copy of an object's LUSOL arrays, updated with the routines of lusol::raw.
struct RawState {
  Index m = 0, n = 0, lena = 0;
  std::vector<Index> luparm;
  std::vector<double> parmlu, a;
  std::vector<Index> indc, indr, p, q, lenc, lenr, locc, locr;
  explicit RawState(const lusol::Factorization& f, Index room) {
    const auto& s = lusol::detail::FactorizationAccess::impl(f);
    m = s.m;
    n = s.n;
    lena = s.lena;
    luparm.assign(s.luparm.begin(), s.luparm.end());
    parmlu.assign(s.parmlu.begin(), s.parmlu.end());
    a.assign(s.a.begin(), s.a.begin() + lena);
    indc.assign(s.indc.begin(), s.indc.begin() + lena);
    indr.assign(s.indr.begin(), s.indr.begin() + lena);
    const auto cp = [&](std::vector<Index>& d, const std::vector<Index>& src, Index k) {
      d.assign(static_cast<std::size_t>(k + room), -1);
      std::copy(src.begin(), src.begin() + k, d.begin());
    };
    cp(p, s.p, m);
    cp(lenr, s.lenr, m);
    cp(locr, s.locr, m);
    cp(q, s.q, n);
    cp(lenc, s.lenc, std::max(n, luparm[19]));  // lenc[k], k < numL0: the columns of L0
    cp(locc, s.locc, n);
  }
  Logical logical() const {
    return ::logical(m, n, lena, luparm.data(), parmlu.data(), a.data(), indc.data(), indr.data(),
                     p.data(), q.data(), lenr.data(), locr.data(), true);
  }
};

struct Step {
  int kind;
  Index index;
  double beta;
  std::vector<double> x, y;  // the column/row/v and w
};
const char* kKind[] = {"replace_column",        "replace_column(spike)", "add_column",
                       "add_column(spike)",     "delete_column",         "add_row",
                       "replace_row",           "zero_row_to_end",       "rank_one_update",
                       "rank_one_update(spike)"};

Step random_step(Index m, Index n, Index cap) {
  Step st{};
  for (;;) {
    st.kind = static_cast<int>(irand(0, 9));
    if ((st.kind == 2 || st.kind == 3) && n >= cap) continue;
    if (st.kind == 5 && m >= cap) continue;
    if (st.kind == 4 && n < 2) continue;
    break;
  }
  const auto sparse = [&](Index k, Index nz) {
    std::vector<double> v(static_cast<std::size_t>(k), 0.0);
    for (Index t = 0; t < nz; ++t) v[irand(0, k - 1)] = 2.0 * urand() - 1.0;
    return v;
  };
  const bool dense = irand(0, 3) == 0;  // dense vectors fill the storage fast
  switch (st.kind) {
    case 0: case 1: case 2: case 3:
      st.index = irand(0, n - 1);
      st.x = sparse(m, dense ? m : irand(1, 4));
      break;
    case 4: st.index = irand(0, n - 1); break;
    case 5: st.x = sparse(n, dense ? n : irand(1, 4)); break;
    case 6: st.index = irand(0, m - 1); st.x = sparse(n, dense ? n : irand(1, 4)); break;
    case 7: st.index = irand(0, m - 1); break;
    default:
      st.beta = 2.0 * urand() - 1.0;
      st.x = sparse(m, dense ? m : irand(1, 3));
      st.y = sparse(n, dense ? n : irand(1, 3));
  }
  return st;
}

lusol::UpdateResult apply(lusol::Factorization& f, const Step& st) {
  lusol::LSolvedColumn spike;
  switch (st.kind) {
    case 0: return f.replace_column(st.index, st.x);
    case 1: f.solve_l(st.x, spike); return f.replace_column(st.index, spike);
    case 2: return f.add_column(st.x);
    case 3: f.solve_l(st.x, spike); return f.add_column(spike);
    case 4: return f.delete_column(st.index);
    case 5: return f.add_row(st.x);
    case 6: return f.replace_row(st.index, st.x);
    case 7: return f.zero_row_to_end(st.index);
    case 8: return f.rank_one_update(st.beta, st.x, st.y);
    default: f.solve_l(st.x, spike); return f.rank_one_update(st.beta, spike, st.y);
  }
}

// The same step with the routines of lusol::raw; returns inform.
Index apply_raw(RawState& r, const Step& st, const lusol::Options& o) {
  r.parmlu[1] = o.update_tolerance;
  r.parmlu[2] = o.drop_tolerance;
  r.parmlu[3] = o.singularity_tolerance;
  r.parmlu[4] = o.relative_singularity_tolerance;
  r.parmlu[5] = o.compression_factor;
  Index inform = 0;
  double diag = 0, vnorm = 0;
  std::vector<double> v(static_cast<std::size_t>(std::max(r.m, r.n) + 2)),
      w(static_cast<std::size_t>(std::max(r.m, r.n) + 2)), wnew = w;
#define RAW_STATE                                                                         \
  r.lena, r.luparm.data(), r.parmlu.data(), r.a.data(), r.indc.data(), r.indr.data(),    \
      r.p.data(), r.q.data(), r.lenc.data(), r.lenr.data(), r.locc.data(), r.locr.data()
  if (st.kind == 1 || st.kind == 3 || st.kind == 9) {  // the spike L^{-1} x
    std::copy(st.x.begin(), st.x.end(), v.begin());
    lusol::raw::lu6sol(1, r.m, r.n, v.data(), w.data(), r.lena, r.luparm.data(),
                       r.parmlu.data(), r.a.data(), r.indc.data(), r.indr.data(), r.p.data(),
                       r.q.data(), r.lenc.data(), r.lenr.data(), r.locc.data(), r.locr.data(),
                       inform);
  }
  const bool spike = st.kind == 1 || st.kind == 3 || st.kind == 9;
  if (!spike && !st.x.empty() && (st.kind <= 3 || st.kind >= 8))
    std::copy(st.x.begin(), st.x.end(), v.begin());
  switch (st.kind) {
    case 0: case 1:
      lusol::raw::lu8rpc(1, st.kind == 0 ? 1 : 2, r.m, r.n, st.index, v.data(), w.data(),
                         RAW_STATE, inform, diag, vnorm);
      break;
    case 2: case 3:
      ++r.n;
      lusol::raw::lu8adc(st.kind == 2 ? 1 : 2, r.m, r.n, v.data(), w.data(), RAW_STATE, inform,
                         diag, vnorm);
      break;
    case 4:
      lusol::raw::lu8dlc(r.m, r.n, st.index, RAW_STATE, inform);
      --r.n;
      break;
    case 5:
      std::copy(st.x.begin(), st.x.end(), w.begin());
      r.lenr[static_cast<std::size_t>(r.m)] = 0;  // as the class: the new row is empty
      r.locr[static_cast<std::size_t>(r.m)] = 0;
      ++r.m;
      lusol::raw::lu8adr(r.m, r.n, w.data(), RAW_STATE, inform, diag);
      break;
    case 6:
      std::copy(st.x.begin(), st.x.end(), wnew.begin());
      lusol::raw::lu8rpr(1, 1, r.m, r.n, st.index, v.data(), w.data(), wnew.data(), RAW_STATE,
                         inform);
      break;
    case 7:
      lusol::raw::lu8dlr(1, r.m, r.n, st.index, v.data(), w.data(), RAW_STATE, inform);
      break;
    default:
      std::fill(w.begin(), w.end(), 0.0);
      std::copy(st.y.begin(), st.y.end(), w.begin());
      lusol::raw::lu8mod(st.kind == 8 ? 1 : 2, r.m, r.n, st.beta, v.data(), w.data(), RAW_STATE,
                         inform);
  }
#undef RAW_STATE
  return inform;
}

bool same_result(const lusol::UpdateResult& x, const lusol::UpdateResult& y) {
  return x.status == y.status && x.rank_change == y.rank_change &&
         same_bits(x.diagonal, y.diagonal) && same_bits(x.norm, y.norm);
}

// R1: storage growth inside the updates gives bitwise the factors of a run with
// ample storage, at every place where an update can run out of storage; the
// class with ample storage equals the raw routines; the raw routines still
// return inform 7 where the class grows.
void test_update_growth_bitwise() {
  std::array<Index, lusol::detail::kGrowthSites + 1> sites{};
  Index steps = 0, grown_steps = 0, raw7 = 0, raw7_checked = 0;
  for (int run = 0; run < 120; ++run) {
    const int piv = run % 3;
    const Index m = irand(4, 50), n = irand(4, 50);
    const Matrix A = random_matrix(m, n, irand(2, 6), run % 4 ? 1.0 : 0.0);
    lusol::Options o;
    o.pivoting = static_cast<lusol::Pivoting>(piv);
    o.storage.initial_length = 1;  // as tight as lu1fac allows
    o.storage.growth_factor = 1.0;  // each growth adds only what is needed
    lusol::Factorization tight(o), ample(o);
    const auto s1 = tight.factorize(A.csc());
    const auto s2 = ample.factorize(A.csc());
    const std::string tag = " run " + std::to_string(run);
    if (s1 != s2 || !tight.has_factors()) {
      check(s1 == s2, "same factorization" + tag);
      continue;
    }
    lusol::detail::FactorizationAccess::relocate(ample, 200000);
    check(logical(ample) == logical(tight), "relocation keeps the factors" + tag);
    RawState raw(ample, 400);
    for (int t = 0; t < 120; ++t) {
      const Step st = random_step(tight.rows(), tight.cols(), 70);
      const std::string stag = tag + " step " + std::to_string(t) + " " + kKind[st.kind];
      // The raw routine at the tight object's storage, on a copy: inform 7 where it grows.
      RawState before(tight, 400);
      const Index g0 = tight.statistics().storage_growths;
      const lusol::UpdateResult rt = apply(tight, st);
      const lusol::UpdateResult ra = apply(ample, st);
      const Index inform = apply_raw(raw, st, o);
      ++steps;
      const Index grown = tight.statistics().storage_growths - g0;
      if (grown > 0) {
        ++grown_steps;
        RawState r7 = before;
        ++raw7_checked;
        if (apply_raw(r7, st, o) == 7) ++raw7;
      }
      check(same_result(rt, ra), "same UpdateResult with growth and with ample storage" + stag);
      check(rt.status != lusol::UpdateStatus::kOutOfStorage, "no storage failure" + stag);
      check(inform != 7, "the ample storage is ample" + stag);
      if (!tight.has_factors() || !ample.has_factors()) break;
      const Logical lt = logical(tight), la = logical(ample);
      if (!(lt == la) && g_failures < 3) {
        const auto& ts = lusol::detail::FactorizationAccess::impl(tight).site_growths;
        std::printf("first difference%s (%ld growths in the step; totals by place:", stag.c_str(),
                    static_cast<long>(grown));
        for (int k = 1; k <= lusol::detail::kGrowthSites; ++k)
          std::printf(" %ld", static_cast<long>(ts[k]));
        std::printf("): %s\n", lt.difference(la).c_str());
      }
      check(lt == la, "bitwise the same factors with growth and with ample storage" + stag);
      check(logical(ample) == raw.logical(), "class equals the raw routines" + stag);
    }
    const auto& ts = lusol::detail::FactorizationAccess::impl(tight).site_growths;
    for (int k = 1; k <= lusol::detail::kGrowthSites; ++k) sites[k] += ts[k];
  }
  std::printf("update growth: %ld steps, %ld grew; growths by place:", static_cast<long>(steps),
              static_cast<long>(grown_steps));
  const char* names[] = {"", "lu7add", "lu7elm", "lu7for", "lu7bak", "lu8adr", "lu8mod(w)",
                         "lu8mod(row)", "lu8mod(iw)"};
  for (int k = 1; k <= lusol::detail::kGrowthSites; ++k)
    std::printf(" %s %ld", names[k], static_cast<long>(sites[k]));
  std::printf("; raw routine inform 7 at the tight storage: %ld of %ld\n", static_cast<long>(raw7),
              static_cast<long>(raw7_checked));
  for (int k = 1; k <= lusol::detail::kGrowthSites; ++k)
    check(sites[k] > 0, std::string("growth exercised at ") + names[k]);
  check(raw7 == raw7_checked && raw7_checked > 0,
        "where the class grows, the raw routine returns inform 7");
}

// Dense column-major copy of a matrix, for following updates explicitly.
struct Dense {
  Index m = 0, n = 0;
  std::vector<double> v;  // v[i + j*m]
  double& at(Index i, Index j) { return v[static_cast<std::size_t>(i + j * m)]; }
  Matrix matrix() const {
    Matrix A;
    A.m = m;
    A.n = n;
    for (Index j = 0; j < n; ++j)
      for (Index i = 0; i < m; ++i)
        if (v[static_cast<std::size_t>(i + j * m)] != 0.0)
          A.add(i, j, v[static_cast<std::size_t>(i + j * m)]);
    A.finish();
    return A;
  }
};

Dense dense(const Matrix& A) {
  Dense d{A.m, A.n, std::vector<double>(static_cast<std::size_t>(A.m * A.n), 0.0)};
  for (std::size_t t = 0; t < A.ti.size(); ++t) d.at(A.ti[t], A.tj[t]) += A.tv[t];
  return d;
}

// The updates do to A what their documentation says: after each, the factors
// multiply out to the explicitly updated matrix; rank() and the statuses agree
// with a fresh factorization's revealed rank where it is clear-cut.
void test_update_semantics() {
  Index steps = 0, refactorized = 0;
  double worst = 0;
  for (int run = 0; run < 60; ++run) {
    const Index m = irand(3, 25), n = irand(3, 25);
    Matrix A = random_matrix(m, n, irand(2, 5), 0.0);
    Dense D = dense(A);
    lusol::Factorization f;
    if (f.factorize(A.csc()) == lusol::FactorStatus::kOutOfStorage) continue;
    for (int t = 0; t < 60; ++t) {
      const Step st = random_step(f.rows(), f.cols(), 40);
      const Index fm = f.rows(), fn = f.cols();
      const bool deficient = f.rank() < std::min(fm, fn);
      const lusol::UpdateResult r = apply(f, st);
      ++steps;
      check(r.status != lusol::UpdateStatus::kOutOfStorage, "update has storage");
      // The same change to D.
      switch (st.kind) {
        case 0: case 1:
          for (Index i = 0; i < fm; ++i) D.at(i, st.index) = st.x[i];
          break;
        case 2: case 3:
          D.v.insert(D.v.end(), st.x.begin(), st.x.end());
          ++D.n;
          break;
        case 4:
          D.v.erase(D.v.begin() + st.index * fm, D.v.begin() + (st.index + 1) * fm);
          --D.n;
          break;
        default: {
          Dense E{fm + (st.kind == 5 ? 1 : 0), fn,
                  std::vector<double>(static_cast<std::size_t>((fm + (st.kind == 5)) * fn), 0.0)};
          for (Index j = 0; j < fn; ++j)
            for (Index i = 0; i < fm; ++i) {
              double x = D.at(i, j);
              if (st.kind == 6 && i == st.index) x = st.x[j];
              if (st.kind >= 8) x += st.beta * st.x[i] * st.y[j];
              Index ii = i;
              if (st.kind == 7) {
                if (i == st.index) continue;
                if (i > st.index) ii = i - 1;
              }
              E.at(ii, j) = x;
            }
          if (st.kind == 5)
            for (Index j = 0; j < fn; ++j) E.at(fm, j) = st.x[j];
          D = E;
        }
      }
      if (r.status == lusol::UpdateStatus::kRefactorize) {
        // Only replace_column on rank-deficient factors; the caller factorizes D.
        check(st.kind <= 1 && deficient && !f.has_factors(),
              "kRefactorize: replace_column on rank-deficient factors, no factors left");
        ++refactorized;
        if (f.factorize(D.matrix().csc()) == lusol::FactorStatus::kOutOfStorage) break;
      }
      check(f.rows() == D.m && f.cols() == D.n, "dimensions follow the update");
      // Factors times a random x equal D x.
      std::vector<double> x(static_cast<std::size_t>(D.n)), y(static_cast<std::size_t>(D.m)),
          z(static_cast<std::size_t>(D.m), 0.0);
      for (auto& e : x) e = 2.0 * urand() - 1.0;
      f.multiply(x, y);
      double scale = 1.0, err = 0.0;
      for (Index j = 0; j < D.n; ++j)
        for (Index i = 0; i < D.m; ++i) {
          z[i] += D.at(i, j) * x[j];
          scale = std::max(scale, std::abs(D.at(i, j)));
        }
      for (Index i = 0; i < D.m; ++i) err = std::max(err, std::abs(y[i] - z[i]));
      worst = std::max(worst, err / scale);
      check(err <= 1e-8 * scale * static_cast<double>(D.n),
            "factors multiply out to the updated matrix (run " + std::to_string(run) + " step " +
                std::to_string(t) + " " + kKind[st.kind] + ")");
      // Status and rank.
      const Index full = std::min(f.rows(), f.cols());
      check(f.rank() <= full, "rank() <= min(rows, cols)");
      if (r.status == lusol::UpdateStatus::kRefactorize) continue;  // factorized afresh
      check((r.status == lusol::UpdateStatus::kSingular) == (f.rank() < full) ||
                r.status == lusol::UpdateStatus::kUnstable,
            "kSingular exactly when rank() < min(rows, cols)");
      // R6: rank and orders stay current; singularities() and column_u_max() throw.
      check_throws<std::logic_error>([&] { (void)f.singularities(); },
                                     "singularities() throws after an update");
      check_throws<std::logic_error>([&] { (void)f.column_u_max(0); },
                                     "column_u_max() throws after an update");
      check(f.row_order().size() == static_cast<std::size_t>(f.rows()) &&
                f.column_order().size() == static_cast<std::size_t>(f.cols()),
            "orders follow the dimensions");
    }
  }
  std::printf("update semantics: %ld steps (%ld kRefactorize, factorized afresh), worst relative "
              "product error %.3g\n",
              static_cast<long>(steps), static_cast<long>(refactorized), worst);
}

// The review's counterexamples for updates.
void test_update_counterexamples() {
  // R1: an update that needs more storage than the factorization left grows it.
  for (Index n : {50, 100, 200, 300, 400}) {
    Matrix A;
    A.m = A.n = n;
    for (Index j = 0; j < n; ++j) A.add(0, j, 1.0);
    for (Index k = 1; k < n; ++k) {
      A.add(k, k, 1.0);
      if (k + 1 < n) A.add(k, k + 1, 100.0);
    }
    A.finish();
    lusol::Factorization f;
    check(f.factorize(A.csc()) == lusol::FactorStatus::kOk, "R1 upper triangular factorizes");
    const Index len0 = f.statistics().storage_length;
    std::vector<double> col(static_cast<std::size_t>(n), 0.0);
    col[0] = 1;
    col[static_cast<std::size_t>(n - 1)] = 1;
    const lusol::UpdateResult r = f.replace_column(0, col);
    check(f.has_factors() && r.status != lusol::UpdateStatus::kOutOfStorage,
          "R1 replace_column keeps the factors (n = " + std::to_string(n) + ")");
    if (n == 400)
      check(f.statistics().storage_length > len0, "R1 the storage grew inside the update");
    // max_length too small: kOutOfStorage, no factors, object usable again.
    lusol::Options o;
    o.storage.max_length = len0;
    lusol::Factorization g(o);
    if (g.factorize(A.csc()) == lusol::FactorStatus::kOk &&
        g.statistics().storage_length == len0) {
      const lusol::UpdateResult r2 = g.replace_column(0, col);
      if (n == 400) {
        check(r2.status == lusol::UpdateStatus::kOutOfStorage && !g.has_factors(),
              "R1 kOutOfStorage at max_length, and no factors");
        check(g.rank() == 0, "rank() is 0 without factors");
        check(g.factorize(A.csc()) == lusol::FactorStatus::kOk, "usable after kOutOfStorage");
      }
    }
  }
  // R2: an update that makes the matrix singular reports kSingular.
  {
    Matrix I;
    I.m = I.n = 2;
    I.add(0, 0, 1.0);
    I.add(1, 1, 1.0);
    I.finish();
    lusol::Factorization f;
    (void)f.factorize(I.csc());
    const std::vector<double> col{1.0, 0.0};
    const lusol::UpdateResult r = f.replace_column(1, col);
    check(r.status == lusol::UpdateStatus::kSingular && r.rank_change == -1 && f.rank() == 1 &&
              f.has_factors(),
          "R2 a singular update reports kSingular, factors kept");
    const std::vector<double> col2{0.0, 1.0};
    const lusol::UpdateResult r2 = f.replace_column(1, col2);
    // LUSOL's stability test fires here: the new column has no part in the
    // old row of U (norm 0); the factors are fine.
    check(r2.status == lusol::UpdateStatus::kUnstable && r2.norm == 0.0 && r2.rank_change == 1 &&
              f.rank() == 2,
          "R2 rank restored; reported as LUSOL reports it (kUnstable, norm 0)");
    std::vector<double> x(2);
    const std::vector<double> b{3.0, 5.0};
    (void)f.solve(b, x);
    check(x[0] == 3.0 && x[1] == 5.0, "R2 the restored factors solve exactly");
  }
  // R5: an L-solved column belongs to the factors it was computed with.
  {
    Matrix A;
    A.m = A.n = 2;
    A.add(0, 0, 2.0);
    A.add(1, 1, 4.0);
    A.add(0, 1, 1.0);
    A.finish();
    Matrix B = A;
    B.tv = {5.0, 7.0, 3.0};
    B.finish();
    lusol::Factorization fa, fb;
    (void)fa.factorize(A.csc());
    (void)fb.factorize(B.csc());
    lusol::LSolvedColumn sp;
    const std::vector<double> col{1.0, 2.0};
    fa.solve_l(col, sp);
    check_throws<std::logic_error>([&] { (void)fb.replace_column(0, sp); },
                                   "R5 another object's L-solved column is rejected");
    lusol::Factorization copy = fa;
    lusol::Factorization copy2 = fa;
    check(copy.replace_column(0, sp).status == lusol::UpdateStatus::kOk,
          "R5 a copy accepts the column while its factors are the same");
    check_throws<std::logic_error>([&] { (void)copy.replace_column(1, sp); },
                                   "R5 rejected after the factors changed");
    check_throws<std::logic_error>([&] { (void)fa.add_column(lusol::LSolvedColumn{}); },
                                   "R5 an empty LSolvedColumn is rejected");
    // The spike form is the same update as the plain form, bitwise.
    check(same_result(fa.replace_column(0, sp), copy2.replace_column(0, col)) &&
              logical(fa) == logical(copy2),
          "replace_column(j, spike) equals replace_column(j, a)");
    check_throws<std::logic_error>([&] { (void)fa.rank_one_update(1.0, sp, col); },
                                   "R5 an L-solved column from before an update is rejected");
    check(fa.has_factors(), "a rejected column leaves the factors");
  }
  // R6: after a repair by update, singularities() throws instead of listing stale entries.
  {
    Matrix A;
    A.m = A.n = 3;
    A.add(0, 0, 1.0);
    A.add(1, 1, 1.0);
    A.add(0, 1, 1.0);
    A.finish();
    lusol::Factorization f;
    check(f.factorize(A.csc()) == lusol::FactorStatus::kSingular && f.singularities().size() == 1,
          "R6 3x3 singular");
    const std::vector<double> col{0.0, 0.0, 1.0};
    const lusol::UpdateResult r = f.replace_column(2, col);
    check(r.status != lusol::UpdateStatus::kSingular && r.rank_change == 1 && f.rank() == 3,
          "R6 repaired by update; rank() is current");
    check_throws<std::logic_error>([&] { (void)f.singularities(); },
                                   "R6 singularities() throws after an update");
  }
  // Argument checks.
  {
    lusol::Factorization f;
    check_throws<std::logic_error>([&] { (void)f.delete_column(0); }, "update without factors");
    Matrix A = random_matrix(4, 4, 2, 0.0);
    (void)f.factorize(A.csc());
    const std::vector<double> four(4, 1.0), three(3, 1.0);
    check_throws<std::invalid_argument>([&] { (void)f.replace_column(4, four); },
                                        "column out of range");
    check_throws<std::invalid_argument>([&] { (void)f.replace_column(0, three); },
                                        "column of the wrong length");
    check_throws<std::invalid_argument>([&] { (void)f.add_row(three); }, "row of the wrong length");
    check_throws<std::invalid_argument>([&] { (void)f.zero_row_to_end(-1); },
                                        "row out of range");
    check(f.has_factors(), "a rejected argument leaves the factors");
  }
}

// Refactorization advice: reports, never acts.
void test_refactorization_advice() {
  using R = lusol::RefactorizationReason;
  Matrix A = random_matrix(30, 30, 3);  // diagonally dominant: nonsingular
  lusol::Options o;
  o.refactorization.max_updates = 5;
  o.refactorization.max_fill_ratio = 1e9;
  lusol::Factorization f(o);
  check(!f.refactorization_advice().due(), "no advice without factors");
  check(f.factorize(A.csc()) == lusol::FactorStatus::kOk, "advice matrix factorizes");
  check(!f.refactorization_advice().due(), "no advice after factorize");
  Index done = 0;
  for (int attempt = 0; done < 5 && attempt < 1000; ++attempt) {
    std::vector<double> col(30, 0.0);
    col[static_cast<std::size_t>(irand(0, 29))] = 1.0;
    col[static_cast<std::size_t>(irand(0, 29))] = 0.5;
    lusol::Factorization keep = f;
    const lusol::UpdateResult r = f.replace_column(irand(0, 29), col);
    if (r.status != lusol::UpdateStatus::kOk || r.rank_change != 0) {
      f = keep;  // only clean updates here
      continue;
    }
    ++done;
    check(f.refactorization_advice().has(R::kUpdateCount) == (done >= 5),
          "kUpdateCount from max_updates on");
  }
  check(f.statistics().updates == 5, "updates counted");
  check(!f.refactorization_advice().has(R::kFill), "no kFill below the ratio");
  lusol::Options o2 = o;
  o2.refactorization.max_fill_ratio = 1.0;
  f.set_options(o2);  // the policy is read when asked
  const lusol::Statistics st = f.statistics();
  const bool grew = st.l_nonzeros + st.u_nonzeros >
                    lusol::detail::FactorizationAccess::impl(f).fill0;
  check(f.refactorization_advice().has(R::kFill) == grew, "kFill when nnz(L)+nnz(U) grew");
  (void)f.factorize(A.csc());
  check(!f.refactorization_advice().due(), "factorize clears the advice");
  // kRankChangedByUpdate and kUnstableUpdate stay set until the next factorize.
  Matrix I;
  I.m = I.n = 2;
  I.add(0, 0, 1.0);
  I.add(1, 1, 1.0);
  I.finish();
  lusol::Factorization g;
  (void)g.factorize(I.csc());
  const std::vector<double> e0{1.0, 0.0}, e1{0.0, 1.0};
  (void)g.replace_column(1, e0);
  check(g.refactorization_advice().has(R::kRankChangedByUpdate) &&
            !g.refactorization_advice().has(R::kUnstableUpdate),
        "kRankChangedByUpdate after a rank change");
  (void)g.replace_column(1, e1);
  check(g.refactorization_advice().has(R::kUnstableUpdate), "kUnstableUpdate after kUnstable");
  (void)g.factorize(I.csc());
  check(!g.refactorization_advice().due(), "and cleared by factorize");
  check(lusol::kVersionMajor == 0 && lusol::kVersionMinor == 2 && lusol::kVersionPatch == 0,
        "version 0.2.0");
}

// ---------------------------------------------------------------------------
// Repairs after the interface review: overlapping vectors, input in the
// object's own storage, non-finite data in updates, the fill advice, the state
// after a throwing factorize, option timing, negative workspace sizes.
// ---------------------------------------------------------------------------

Matrix diag_matrix(const std::vector<double>& d) {
  Matrix A;
  A.m = A.n = static_cast<Index>(d.size());
  for (Index i = 0; i < A.m; ++i) A.add(i, i, d[static_cast<std::size_t>(i)]);
  A.finish();
  return A;
}

bool vectors_equal_bits(const std::vector<double>& x, const std::vector<double>& y) {
  if (x.size() != y.size()) return false;
  for (std::size_t t = 0; t < x.size(); ++t)
    if (!same_bits(x[t], y[t])) return false;
  return true;
}

void test_overlap_and_own_storage() {
  // Overlapping vectors in partial solves and products.
  const Matrix A = random_matrix(5, 5, 3, 1.0);
  lusol::Factorization f;
  check(f.factorize(A.csc()) != lusol::FactorStatus::kNoDiagonalPivot && f.has_factors(),
        "overlap matrix factorizes");
  std::vector<double> z(5), buf(10);
  for (double& x : z) x = urand();
  for (double& x : buf) x = urand();
  const std::vector<double> z0 = z, buf0 = buf;
  const auto no_change = [&](const char* what) {
    check(vectors_equal_bits(z, z0) && vectors_equal_bits(buf, buf0),
          std::string(what) + ": nothing written");
  };
  check_throws<std::invalid_argument>([&] { (void)f.solve_u(z, z); }, "solve_u(z, z)");
  check_throws<std::invalid_argument>([&] { (void)f.solve_u_transpose(z, z); },
                                      "solve_u_transpose(z, z)");
  check_throws<std::invalid_argument>([&] { f.multiply(z, z); }, "multiply(z, z)");
  check_throws<std::invalid_argument>([&] { f.multiply_u(z, z); }, "multiply_u(z, z)");
  check_throws<std::invalid_argument>([&] { f.multiply_u_transpose(z, z); },
                                      "multiply_u_transpose(z, z)");
  no_change("identical spans");
  // Partial overlap, both directions.
  const std::span<double> lo(buf.data(), 5), hi(buf.data() + 3, 5), far(buf.data() + 5, 5);
  check_throws<std::invalid_argument>([&] { (void)f.solve_u(lo, hi); }, "solve_u partial a");
  check_throws<std::invalid_argument>([&] { (void)f.solve_u(hi, lo); }, "solve_u partial b");
  check_throws<std::invalid_argument>([&] { (void)f.solve_u_transpose(lo, hi); },
                                      "solve_u_transpose partial a");
  check_throws<std::invalid_argument>([&] { (void)f.solve_u_transpose(hi, lo); },
                                      "solve_u_transpose partial b");
  check_throws<std::invalid_argument>([&] { f.multiply(lo, hi); }, "multiply partial a");
  check_throws<std::invalid_argument>([&] { f.multiply(hi, lo); }, "multiply partial b");
  check_throws<std::invalid_argument>([&] { f.multiply_u(lo, hi); }, "multiply_u partial a");
  check_throws<std::invalid_argument>([&] { f.multiply_u(hi, lo); }, "multiply_u partial b");
  check_throws<std::invalid_argument>([&] { f.multiply_u_transpose(lo, hi); },
                                      "multiply_u_transpose partial a");
  check_throws<std::invalid_argument>([&] { f.multiply_u_transpose(hi, lo); },
                                      "multiply_u_transpose partial b");
  no_change("partial overlap");
  // Adjacent, not overlapping, spans work.
  check(f.solve_u(lo, far).residual >= 0.0, "adjacent spans are fine");
  // In place where documented: same result as separate vectors, bitwise.
  {
    lusol::SolveWorkspace ws;
    std::vector<double> b = z0, x(5), ref(5);
    (void)std::as_const(f).solve(b, ref, ws);
    std::vector<double> bb = z0;
    (void)std::as_const(f).solve(bb, bb, ws);
    check(vectors_equal_bits(bb, ref), "solve(b, b) in place");
    std::vector<double> c = z0, yref(5);
    (void)std::as_const(f).solve_transpose(c, yref, ws);
    std::vector<double> cc = z0;
    (void)std::as_const(f).solve_transpose(cc, cc, ws);
    check(vectors_equal_bits(cc, yref), "solve_transpose(c, c) in place");
    std::vector<double> mref(5), mm = z0;
    f.multiply_transpose(z0, mref, ws);
    f.multiply_transpose(mm, mm, ws);
    check(vectors_equal_bits(mm, mref), "multiply_transpose(y, y) in place");
    std::vector<double> l1 = z0, l2 = z0;
    f.solve_l(l1);
    f.solve_l(l2);
    check(vectors_equal_bits(l1, l2), "solve_l in place");
    lusol::LSolvedColumn out;
    f.solve_l(z0, out);
    check_throws<std::invalid_argument>([&] { f.solve_l(out.values(), out); },
                                        "solve_l(a, out) with a = out.values()");
  }

  // Input in the object's own storage: factorize.
  {
    lusol::Factorization g;
    Matrix I = diag_matrix({1.0, 2.0});
    check(g.factorize(I.csc()) == lusol::FactorStatus::kOk, "2x2 factorizes");
    const Logical before = logical(g);
    const std::vector<Index> col{0, 1};
    const std::vector<double> val{1.0, 1.0};
    lusol::TripletView<Index> t{2000, 2, g.row_order(), col, val};
    check_throws<std::invalid_argument>([&] { (void)g.factorize(t); },
                                        "factorize from row_order()");
    lusol::TripletView<Index> t2{2, 2, col, g.column_order(), val};
    check_throws<std::invalid_argument>([&] { (void)g.factorize(t2); },
                                        "factorize from column_order()");
    const auto& s = lusol::detail::FactorizationAccess::impl(g);
    const std::span<const double> own_vals(s.a.data(), 2);
    lusol::TripletView<Index> t3{2, 2, col, col, own_vals};
    check_throws<std::invalid_argument>([&] { (void)g.factorize(t3); },
                                        "factorize from the value array");
    lusol::CscView<Index> c1{2, 2, std::span<const Index>(s.p.data(), 3), I.row, I.val};
    check_throws<std::invalid_argument>([&] { (void)g.factorize(c1); },
                                        "factorize with col_start in own storage");
    const std::vector<Index> start{0, 1, 2};
    lusol::CscView<Index> c2{2, 2, start, g.column_order(), val};
    check_throws<std::invalid_argument>([&] { (void)g.factorize(c2); },
                                        "factorize CSC with row_index in own storage");
    lusol::ColumnSelection<Index> sel{g.column_order(), 1.0};
    check_throws<std::invalid_argument>([&] { (void)g.factorize(I.csc(), sel); },
                                        "factorize with the selection in own storage");
    check(g.has_factors() && logical(g) == before, "own-storage input leaves the factors alone");
    // u_row views.
    lusol::Factorization h;
    Matrix D;
    D.m = D.n = 3;
    for (Index i = 0; i < 3; ++i)
      for (Index j = 0; j < 3; ++j) D.add(i, j, (i == j ? 5.0 : 1.0) + 0.1 * double(i + j));
    D.finish();
    check(h.factorize(D.csc()) == lusol::FactorStatus::kOk, "dense 3x3");
    const lusol::URow ur = h.u_row(0);
    const Logical hb = logical(h);
    check_throws<std::invalid_argument>(
        [&] {
          lusol::TripletView<Index> tv{4, 4, ur.columns, ur.columns, ur.values};
          (void)h.factorize(tv);
        },
        "factorize from u_row() views");
    check(logical(h) == hb, "u_row input leaves the factors alone");
    // Updates and written outputs.
    const auto& hs = lusol::detail::FactorizationAccess::impl(h);
    const std::span<double> own(const_cast<double*>(hs.a.data()), 3);
    const std::span<const double> own_c(hs.a.data(), 3);
    check_throws<std::invalid_argument>([&] { (void)h.replace_column(0, own_c); },
                                        "replace_column from own storage");
    check_throws<std::invalid_argument>([&] { (void)h.add_column(own_c); },
                                        "add_column from own storage");
    check_throws<std::invalid_argument>([&] { (void)h.add_row(own_c); },
                                        "add_row from own storage");
    check_throws<std::invalid_argument>([&] { (void)h.replace_row(0, own_c); },
                                        "replace_row from own storage");
    check_throws<std::invalid_argument>(
        [&] { (void)h.rank_one_update(1.0, own_c, std::span<const double>(D.val.data(), 3)); },
        "rank_one_update v from own storage");
    check_throws<std::invalid_argument>(
        [&] { (void)h.rank_one_update(1.0, std::span<const double>(D.val.data(), 3), own_c); },
        "rank_one_update w from own storage");
    check_throws<std::invalid_argument>([&] { h.solve_l(own); }, "solve_l into own storage");
    check_throws<std::invalid_argument>([&] { h.multiply_l(own); }, "multiply_l into own storage");
    std::vector<double> in3(3, 1.0);
    check_throws<std::invalid_argument>([&] { (void)h.solve(in3, own); },
                                        "solve into own storage");
    check_throws<std::invalid_argument>([&] { (void)h.solve_u(in3, own); },
                                        "solve_u into own storage");
    check_throws<std::invalid_argument>([&] { h.multiply_u(in3, own); },
                                        "multiply_u into own storage");
    check(h.has_factors() && logical(h) == hb && h.statistics().updates == 0,
          "own-storage arguments leave the factors alone");
  }
}

void test_update_non_finite() {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  Matrix A = random_matrix(5, 5, 3, 1.0);
  lusol::Factorization f;
  (void)f.factorize(A.csc());
  // One clean update first, so that "unchanged" includes a nonzero update count.
  const std::vector<double> good{0.5, 1.0, 0.0, 2.0, 0.25};
  check(f.replace_column(1, good).status != lusol::UpdateStatus::kOutOfStorage,
        "clean update before");
  lusol::LSolvedColumn spike;
  f.solve_l(good, spike);
  lusol::LSolvedColumn bad_spike;
  std::vector<double> badcol = good;
  badcol[2] = nan;
  f.solve_l(badcol, bad_spike);
  const Logical before = logical(f);
  const auto adv = f.refactorization_advice().reasons;
  const Index upd = f.statistics().updates;
  std::vector<double> badrow = good;
  badrow[3] = inf;
  std::vector<double> badvec = good;
  badvec[0] = -inf;
  const auto expect = [&](const lusol::UpdateResult& r, const char* what) {
    check(r.status == lusol::UpdateStatus::kNonFiniteInput && r.rank_change == 0,
          std::string(what) + ": kNonFiniteInput");
    check(f.has_factors() && logical(f) == before && f.statistics().updates == upd &&
              f.refactorization_advice().reasons == adv && f.rows() == 5 && f.cols() == 5,
          std::string(what) + ": factors untouched");
  };
  expect(f.replace_column(0, badcol), "replace_column NaN");
  expect(f.replace_column(0, bad_spike), "replace_column spike NaN");
  expect(f.add_column(badcol), "add_column NaN");
  expect(f.add_column(bad_spike), "add_column spike NaN");
  expect(f.add_row(badrow), "add_row Inf");
  expect(f.replace_row(2, badrow), "replace_row Inf");
  expect(f.rank_one_update(nan, good, good), "rank_one_update beta NaN");
  expect(f.rank_one_update(inf, good, good), "rank_one_update beta Inf");
  expect(f.rank_one_update(1.0, badvec, good), "rank_one_update v -Inf");
  expect(f.rank_one_update(1.0, good, badvec), "rank_one_update w -Inf");
  expect(f.rank_one_update(1.0, bad_spike, good), "rank_one_update spike NaN");
  expect(f.rank_one_update(1.0, spike, badvec), "rank_one_update spike, w -Inf");
  // The factors still work, and an L-solved column made before stays valid.
  lusol::Factorization g = f;
  check(f.replace_column(0, spike).status != lusol::UpdateStatus::kNonFiniteInput &&
            g.replace_column(0, good).status != lusol::UpdateStatus::kNonFiniteInput &&
            logical(f) == logical(g),
        "after the refusals the update works and the spike is still valid");
  // The reviewer's example: identity, column 0 replaced by {NaN, 0}.
  lusol::Factorization I;
  (void)I.factorize(diag_matrix({1.0, 1.0}).csc());
  const std::vector<double> c{nan, 0.0};
  check(I.replace_column(0, c).status == lusol::UpdateStatus::kNonFiniteInput,
        "identity, column {NaN, 0}");
  std::vector<double> b{3.0, 4.0}, x(2);
  (void)I.solve(b, x);
  check(x[0] == 3.0 && x[1] == 4.0, "identity still solves");
}

// Non-finite update data is copied into a workspace before the check completes. An object
// that was given such data (the only non-finite entry first, in the middle, or last) must
// return kNonFiniteInput with its factors untouched, and then give bitwise the results of an
// object that never saw it: a valid update, a solve, a transposed solve and a factorization.
void test_update_non_finite_leaves_no_trace() {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  const Index m = 7;
  Matrix A = random_matrix(m, m, 3, 1.0);
  Matrix B = random_matrix(m + 2, m + 2, 3, 1.0);
  std::vector<double> good(static_cast<std::size_t>(m));
  for (Index i = 0; i < m; ++i) good[static_cast<std::size_t>(i)] = 0.5 + urand() + (i == 2 ? 2.0 : 0.0);
  std::vector<double> rhs(static_cast<std::size_t>(m)), rhs_b(static_cast<std::size_t>(m + 2));
  for (double& v : rhs) v = urand() - 0.5;
  for (double& v : rhs_b) v = urand() - 0.5;

  const auto bits_equal = [](const std::vector<double>& a, const std::vector<double>& b) {
    if (a.size() != b.size()) return false;
    for (std::size_t t = 0; t < a.size(); ++t)
      if (!same_bits(a[t], b[t])) return false;
    return true;
  };
  // After the refusal: f (saw the bad data) and g (never did) must agree bit for bit.
  const auto same_results = [&](lusol::Factorization& f, lusol::Factorization& g,
                                const std::string& what) {
    check(logical(f) == logical(g), what + ": factors untouched");
    // A valid update, by column, by a column solved with L, and by row.
    check(f.replace_column(1, good).status == g.replace_column(1, good).status &&
              logical(f) == logical(g),
          what + ": valid replace_column");
    lusol::LSolvedColumn sf, sg;
    f.solve_l(good, sf);
    g.solve_l(good, sg);
    check(f.replace_column(3, sf).status == g.replace_column(3, sg).status &&
              logical(f) == logical(g),
          what + ": valid replace_column with a spike");
    check(f.replace_row(4, good).status == g.replace_row(4, good).status &&
              logical(f) == logical(g),
          what + ": valid replace_row");
    std::vector<double> xf(static_cast<std::size_t>(m)), xg(static_cast<std::size_t>(m));
    (void)f.solve(rhs, xf);
    (void)g.solve(rhs, xg);
    check(bits_equal(xf, xg), what + ": solve");
    (void)f.solve_transpose(rhs, xf);
    (void)g.solve_transpose(rhs, xg);
    check(bits_equal(xf, xg), what + ": solve_transpose");
    // A factorization of another size on the same objects.
    check(f.factorize(B.csc()) == g.factorize(B.csc()) && logical(f) == logical(g),
          what + ": factorize");
    std::vector<double> yf(static_cast<std::size_t>(m + 2)), yg(static_cast<std::size_t>(m + 2));
    (void)f.solve(rhs_b, yf);
    (void)g.solve(rhs_b, yg);
    check(bits_equal(yf, yg), what + ": solve after factorize");
  };

  const Index positions[3] = {0, m / 2, m - 1};
  const char* pos_name[3] = {"first", "middle", "last"};
  const double bad_values[2] = {nan, inf};
  for (int pi = 0; pi < 3; ++pi) {
    for (int bv = 0; bv < 2; ++bv) {
      for (int op = 0; op < 3; ++op) {
        const char* op_name[3] = {"replace_column", "replace_column spike", "replace_row"};
        const std::string what = std::string(op_name[op]) + ", " + pos_name[pi] +
                                 (bv == 0 ? " entry NaN" : " entry Inf");
        lusol::Factorization f, g;
        (void)f.factorize(A.csc());
        (void)g.factorize(A.csc());
        // One clean update on both, so that the factors have a history.
        check(f.replace_column(0, good).status == g.replace_column(0, good).status,
              what + ": clean update before");
        std::vector<double> bad = good;
        bad[static_cast<std::size_t>(positions[pi])] = bad_values[bv];
        const Index upd = f.statistics().updates;
        lusol::UpdateResult r;
        if (op == 0) {
          r = f.replace_column(2, bad);
        } else if (op == 1) {
          lusol::LSolvedColumn spike;
          f.solve_l(bad, spike);
          bool nonfinite = false;
          for (double v : spike.values()) nonfinite = nonfinite || !std::isfinite(v);
          check(nonfinite, what + ": the spike holds the non-finite value");
          r = f.replace_column(2, spike);
        } else {
          r = f.replace_row(2, bad);
        }
        check(r.status == lusol::UpdateStatus::kNonFiniteInput && r.rank_change == 0 &&
                  f.statistics().updates == upd,
              what + ": kNonFiniteInput");
        same_results(f, g, what);
      }
    }
  }
}

void test_fill_advice_counts_u() {
  using R = lusol::RefactorizationReason;
  lusol::Options o;
  o.refactorization.max_fill_ratio = 2.0;
  lusol::Factorization f(o);
  Matrix A;
  A.m = A.n = 2;
  A.add(0, 0, 1.0);  // diag(1, 0)
  A.finish();
  (void)f.factorize(A.csc());
  check(f.statistics().u_nonzeros == 1, "diag(1,0): one U entry");
  const std::vector<double> col{1.0, 1.0};
  (void)f.replace_column(1, col);
  const lusol::Statistics st = f.statistics();
  check(st.u_nonzeros == 3, "U grew to 3 entries");
  check(f.refactorization_advice().has(R::kFill),
        "kFill from the real count of U entries (LUSOL's counter says " +
            std::to_string(lusol::detail::FactorizationAccess::impl(f).luparm[23]) + ")");
  // Without growth the bit stays off, and it matches statistics() in a random run.
  Matrix B = random_matrix(20, 20, 3, 1.0);
  lusol::Options o2;
  o2.refactorization.max_fill_ratio = 1.0;
  lusol::Factorization g(o2);
  (void)g.factorize(B.csc());
  const Index fill0 = lusol::detail::FactorizationAccess::impl(g).fill0;
  check(fill0 == g.statistics().l_nonzeros + g.statistics().u_nonzeros, "fill0 is the counted fill");
  for (int t = 0; t < 30; ++t) {
    std::vector<double> c(20, 0.0);
    c[static_cast<std::size_t>(irand(0, 19))] = 1.0;
    c[static_cast<std::size_t>(irand(0, 19))] = 0.5;
    const lusol::UpdateStatus us = g.replace_column(irand(0, 19), c).status;
    if (us == lusol::UpdateStatus::kOutOfStorage || us == lusol::UpdateStatus::kRefactorize) break;
    const lusol::Statistics s = g.statistics();
    check(g.refactorization_advice().has(R::kFill) == (s.l_nonzeros + s.u_nonzeros > fill0),
          "kFill iff the counted fill exceeds the ratio");
  }
}

void test_factorize_failure_states() {
  // Invalid arguments leave the old factors untouched.
  Matrix A = random_matrix(4, 4, 2, 1.0);
  lusol::Factorization f;
  (void)f.factorize(A.csc());
  const Logical before = logical(f);
  std::vector<double> b(4, 1.0), x0(4), x1(4);
  (void)f.solve(b, x0);
  const auto untouched = [&](const char* what) {
    (void)f.solve(b, x1);
    check(f.has_factors() && logical(f) == before && vectors_equal_bits(x0, x1) &&
              f.rows() == 4 && f.cols() == 4,
          std::string(what) + ": old factors untouched");
  };
  {
    std::vector<Index> start = A.start;
    std::swap(start[1], start[2]);  // decreasing
    lusol::CscView<Index> v{4, 4, start, A.row, A.val};
    check_throws<std::invalid_argument>([&] { (void)f.factorize(v); }, "decreasing col_start");
    untouched("decreasing col_start");
    std::vector<Index> wrong(A.start.begin(), A.start.end() - 1);
    lusol::CscView<Index> v2{4, 4, wrong, A.row, A.val};
    check_throws<std::invalid_argument>([&] { (void)f.factorize(v2); }, "short col_start");
    untouched("short col_start");
    std::vector<Index> row = A.row;
    row[0] = 9;
    lusol::CscView<Index> v3{4, 4, A.start, row, A.val};
    check_throws<std::invalid_argument>([&] { (void)f.factorize(v3); }, "row index out of range");
    untouched("row index out of range");
    lusol::TripletView<Index> t{0, 4, A.ti, A.tj, A.tv};
    check_throws<std::invalid_argument>([&] { (void)f.factorize(t); }, "zero rows");
    untouched("zero rows");
    const std::vector<Index> sel{0, 77};
    check_throws<std::invalid_argument>(
        [&] { (void)f.factorize(A.csc(), lusol::ColumnSelection<Index>{sel, 1.0}); },
        "selection out of range");
    untouched("selection out of range");
  }
  // A failure after the validation leaves no factors: a duplicate entry is found
  // by lu1fac and reported as std::invalid_argument.
  {
    Matrix D = A;
    D.add(D.ti[0], D.tj[0], 2.0);
    D.finish();
    check_throws<std::invalid_argument>([&] { (void)f.factorize(D.triplets()); },
                                        "duplicate entry");
    check(!f.has_factors() && !f.has_pivot_order(), "duplicate entry: no factors");
  }
}

void test_option_timing() {
  // A matrix and a column whose new diagonal is small but not tiny.
  Matrix A;
  A.m = A.n = 3;
  A.add(0, 0, 1.0);
  A.add(1, 1, 1.0);
  A.add(2, 2, 1.0);
  A.finish();
  const std::vector<double> col{0.0, 1.0e-8, 0.0};
  lusol::Factorization f;
  (void)f.factorize(A.csc());
  {  // singularity_tolerance: at the next update
    lusol::Factorization g = f;
    lusol::Options o = g.options();
    o.singularity_tolerance = 1.0e-6;
    o.relative_singularity_tolerance = 1.0e-6;
    g.set_options(o);
    const lusol::UpdateResult rg = g.replace_column(1, col);
    lusol::Factorization h = f;
    const lusol::UpdateResult rh = h.replace_column(1, col);
    check(rh.rank_change == 0 && rg.rank_change == -1 && g.rank() == 2 && h.rank() == 3,
          "singularity tolerances apply at the next update");
  }
  {  // singularity_tolerance: also at the next factorize
    Matrix D;
    D.m = D.n = 2;
    D.add(0, 0, 1.0);
    D.add(1, 1, 1.0e-3);
    D.finish();
    lusol::Factorization g;
    const lusol::FactorStatus s0 = g.factorize(D.csc());
    const auto flagged0 = g.statistics().flagged_columns;
    lusol::Options o = g.options();
    o.singularity_tolerance = 1.0e-2;
    g.set_options(o);
    const lusol::FactorStatus s1 = g.factorize(D.csc());
    check(s0 == lusol::FactorStatus::kOk && flagged0 == 0 &&
              s1 == lusol::FactorStatus::kSingular && g.statistics().flagged_columns == 1,
          "singularity_tolerance applies at the next factorize");
  }
  {  // pivoting, keep_factors, factor_tolerance: only at the next factorize
    lusol::Options o = f.options();
    o.pivoting = lusol::Pivoting::kComplete;
    o.keep_factors = false;
    o.factor_tolerance = 4.0;
    o.max_search_columns = 2;
    lusol::Factorization g = f;
    g.set_options(o);
    check(g.has_factors() && logical(g) == logical(f), "factorize options do not touch the factors");
    check(g.replace_column(0, std::vector<double>{2.0, 0.0, 0.0}).status ==
              lusol::UpdateStatus::kOk && g.has_factors(),
          "keep_factors = false does not take away existing factors");
    (void)g.factorize(A.csc());
    check(!g.has_factors() && g.has_pivot_order(), "applied at the next factorize");
  }
  {  // solve_zero_tolerance: at the next solve
    lusol::Factorization g = f;
    std::vector<double> b{1.0e-14, 0.0, 0.0}, x(3), y(3);
    (void)g.solve(b, x);
    lusol::Options o = g.options();
    o.solve_zero_tolerance = 1.0e-12;
    g.set_options(o);
    (void)g.solve(b, y);
    check(x[0] == 1.0e-14 && y[0] == 0.0, "solve_zero_tolerance applies at the next solve");
  }
  {  // refactorization policy: immediately
    lusol::Factorization g = f;
    (void)g.replace_column(0, std::vector<double>{2.0, 0.0, 0.0});
    check(!g.refactorization_advice().due(), "no advice yet");
    lusol::Options o = g.options();
    o.refactorization.max_updates = 1;
    g.set_options(o);
    check(g.refactorization_advice().has(lusol::RefactorizationReason::kUpdateCount),
          "policy applies immediately");
  }
}

void test_negative_workspace() {
  check_throws<std::invalid_argument>([] { lusol::SolveWorkspace ws(-1); },
                                      "SolveWorkspace(-1)");
  lusol::SolveWorkspace ws(3);
  check_throws<std::invalid_argument>([&] { ws.resize(-5); }, "resize(-5)");
  check(ws.size() == 3, "a rejected resize changes nothing");
  check_throws<std::invalid_argument>(
      [] { lusol::SolveWorkspace w(std::numeric_limits<Index>::min()); }, "SolveWorkspace(min)");
  lusol::SolveWorkspace zero(0);
  check(zero.size() == 0, "SolveWorkspace(0)");
}

// replace_column on rank-deficient factors where LUSOL's lu8rpc loses the pivot
// structure of U (README, Differences from LUSOL): kRefactorize, no factors.
void test_replace_column_refactorize() {
  Matrix A;  // [1 0; 0 0]: rank 1
  A.m = A.n = 2;
  A.add(0, 0, 1.0);
  A.finish();
  for (int form = 0; form < 3; ++form) {
    // 0: column 0 := (1, 1) (LUSOL: rank 2 for [1 0; 1 0]); 1: the same as an
    // L-solved column; 2: column 0 := (0, 1) (LUSOL: rank 1, row paired with
    // the wrong column).
    const std::vector<double> col = form == 2 ? std::vector<double>{0.0, 1.0}
                                              : std::vector<double>{1.0, 1.0};
    const std::string what = "replace_column refactorize form " + std::to_string(form);
    lusol::Factorization f;
    check(f.factorize(A.csc()) == lusol::FactorStatus::kSingular && f.rank() == 1,
          what + ": [1 0; 0 0] is singular, rank 1");
    lusol::UpdateResult r;
    if (form == 1) {
      lusol::LSolvedColumn spike;
      f.solve_l(col, spike);
      r = f.replace_column(0, spike);
    } else {
      r = f.replace_column(0, col);
    }
    check(r.status == lusol::UpdateStatus::kRefactorize && r.rank_change == 0 && r.diagonal == 0 &&
              r.norm == 0,
          what + ": kRefactorize");
    check(!f.has_factors() && !f.has_pivot_order() && f.rank() == 0 && f.row_order().empty(),
          what + ": no factors after kRefactorize");
    check_throws<std::logic_error>([&] { (void)f.delete_column(0); }, what + ": updates throw");
    std::vector<double> b{1.0, 2.0}, x(2);
    check_throws<std::logic_error>([&] { (void)f.solve(b, x); }, what + ": solves throw");
    Matrix B;  // the new matrix, factorized again
    B.m = B.n = 2;
    for (Index i = 0; i < 2; ++i)
      if (col[static_cast<std::size_t>(i)] != 0.0) B.add(i, 0, col[static_cast<std::size_t>(i)]);
    B.finish();
    check(f.factorize(B.csc()) == lusol::FactorStatus::kSingular && f.rank() == 1,
          what + ": the new matrix factorizes, rank 1");
  }
  {  // full rank: the check is skipped, and the update is LUSOL's
    Matrix I;
    I.m = I.n = 2;
    I.add(0, 0, 1.0);
    I.add(1, 1, 1.0);
    I.finish();
    lusol::Factorization f;
    (void)f.factorize(I.csc());
    const lusol::UpdateResult r = f.replace_column(0, std::vector<double>{1.0, 1.0});
    check(r.status == lusol::UpdateStatus::kOk && f.rank() == 2 && f.has_factors(),
          "replace_column at full rank: kOk");
  }
  {  // defensive views: a row of U within the rank without entries (made by hand)
    Matrix I;
    I.m = I.n = 2;
    I.add(0, 0, 2.0);
    I.add(1, 1, 3.0);
    I.finish();
    lusol::Factorization f;
    (void)f.factorize(I.csc());
    using Impl = std::remove_cvref_t<decltype(lusol::detail::FactorizationAccess::impl(f))>;
    auto& s = const_cast<Impl&>(lusol::detail::FactorizationAccess::impl(f));
    s.lenr[static_cast<std::size_t>(s.p[0])] = 0;
    const lusol::URow u = f.u_row(0);
    check(u.row == f.row_order()[0] && u.column == f.column_order()[0] && u.diagonal == 0.0 &&
              u.columns.empty() && u.values.empty() && f.pivot(0) == 0.0,
          "u_row of a row without entries: zero diagonal in column_order()[0], empty spans");
    for (const lusol::Singularity& x : f.singularities())
      check(x.diagonal == 0.0 || x.position != 0, "singularities() of a row without entries");
  }
}

}  // namespace

int main(int argc, char** argv) {
  // lusol_factorization_tests growth <seed>...: only the update-growth test,
  // once per seed (for longer runs than the default one).
  if (argc > 2 && std::string(argv[1]) == "growth") {
    for (int k = 2; k < argc; ++k) {
      rng.seed(std::stoull(argv[k]));
      std::printf("seed %s: ", argv[k]);
      test_update_growth_bitwise();
    }
    std::printf("%d checks, %d failures\n", g_checks, g_failures);
    return g_failures == 0 ? 0 : 1;
  }
  test_options_validation();
  test_input_forms_and_raw_agreement();
  test_result_independent_of_history();
  test_statuses_and_rank();
  test_input_checks();
  test_solves_match_routines();
  test_solve_accuracy_and_tolerance();
  test_solve_misuse_and_state();
  test_concurrent_solves();
  test_views();
  test_slack_repair();
  test_update_growth_bitwise();
  test_update_semantics();
  test_update_counterexamples();
  test_refactorization_advice();
  test_overlap_and_own_storage();
  test_update_non_finite();
  test_update_non_finite_leaves_no_trace();
  test_fill_advice_counts_u();
  test_factorize_failure_states();
  test_option_timing();
  test_negative_workspace();
  test_replace_column_refactorize();
  std::printf("%d checks, %d failures\n", g_checks, g_failures);
  return g_failures == 0 ? 0 : 1;
}
