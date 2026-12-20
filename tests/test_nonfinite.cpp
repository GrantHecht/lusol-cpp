// SPDX-License-Identifier: MIT OR BSD-3-Clause
// Copyright (c) 2026 Grant Hecht (C++ port)
//
// NaN and Inf that arise inside a factorization or an update from finite data
// (overflow during the elimination): FactorStatus::kNonFiniteFactors and
// UpdateStatus::kNonFiniteFactors, the state they leave, and the absence of
// out-of-range access on these paths. The randomized test also runs on
// ordinary data (no overflow) with rank-deficient matrices, and checks every
// state through the public views, solves and products (no state may hold a
// row of U that lost its diagonal: replace_column returns kRefactorize).
// Built and run under AddressSanitizer and UndefinedBehaviorSanitizer in CI.
//
//   lusol_nonfinite_tests                 all tests
//   lusol_nonfinite_tests random <seed>.. only the randomized test, per seed
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#include "lusol/lusol.hpp"
// Read access to the stored factors (row lengths, entries).
#include "../src/factorization_impl.hpp"

using lusol::FactorStatus;
using lusol::Index;
using lusol::Pivoting;
using lusol::UpdateStatus;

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
bool throws(F&& f) {
  try {
    f();
  } catch (const E&) {
    return true;
  } catch (...) {
  }
  return false;
}

const char* name(Pivoting p) {
  switch (p) {
    case Pivoting::kPartial: return "partial";
    case Pivoting::kRook: return "rook";
    case Pivoting::kComplete: return "complete";
    case Pivoting::kSymmetric: return "symmetric";
  }
  return "?";
}
constexpr Pivoting kAllPivotings[] = {Pivoting::kPartial, Pivoting::kRook, Pivoting::kComplete,
                                      Pivoting::kSymmetric};

// A dense matrix (by rows) in CSC form.
struct Csc {
  Index m = 0, n = 0;
  std::vector<Index> start, row;
  std::vector<double> val;
  lusol::CscView<Index> view() const { return {m, n, start, row, val}; }
};
Csc csc(Index m, Index n, const double* by_rows) {
  Csc c;
  c.m = m;
  c.n = n;
  c.start.push_back(0);
  for (Index j = 0; j < n; ++j) {
    for (Index i = 0; i < m; ++i) {
      const double v = by_rows[i * n + j];
      if (v != 0.0) c.row.push_back(i), c.val.push_back(v);
    }
    c.start.push_back(static_cast<Index>(c.row.size()));
  }
  return c;
}

// The documented state after kNonFiniteFactors (as after kOutOfStorage): no
// factors and no pivot order; everything that needs them throws
// std::logic_error; a new factorization works.
void check_no_factors(lusol::Factorization& f, const std::string& what) {
  check(!f.has_factors() && !f.has_pivot_order(), what + ": no factors, no pivot order");
  check(f.rank() == 0 && f.row_order().empty() && f.column_order().empty(),
        what + ": rank 0, empty orders");
  check(f.l_size() == 0, what + ": l_size 0");
  std::vector<double> b(static_cast<std::size_t>(std::max<Index>(f.rows(), 1)), 1.0);
  std::vector<double> x(static_cast<std::size_t>(std::max<Index>(f.cols(), 1)), 0.0);
  check(throws<std::logic_error>([&] { (void)f.solve(b, x); }), what + ": solve throws");
  check(throws<std::logic_error>([&] { (void)f.u_row(0); }), what + ": u_row throws");
  check(throws<std::logic_error>([&] { (void)f.replace_column(0, b); }),
        what + ": an update throws");
  check(throws<std::logic_error>([&] { (void)f.singularities(); }),
        what + ": singularities throws");
  const double I2[] = {2, 1, 1, 3};
  Csc c = csc(2, 2, I2);
  check(f.factorize(c.view()) == FactorStatus::kOk && f.has_pivot_order() && f.rank() == 2,
        what + ": a finite matrix factorizes afterwards");
}

// States the checks below must never meet: a row of U within the rank with no
// entries, or one whose first entry is not in its pivot column (LUSOL's lu8rpc
// on rank-deficient factors leaves them; replace_column returns kRefactorize
// instead). Counted, and each is a failure. g_refactorize counts kRefactorize.
long g_empty_rows = 0, g_offset_rows = 0, g_refactorize = 0;

// The invariant of every state with factors, checked through the public views
// (u_row, pivot, l_entry, statistics, refactorization_advice) and exercised
// through the solves and products (their results are not checked here: the
// sanitizers check that they stay in bounds): row lengths in range, every entry
// of U (rows within the rank) and of L finite, indices in range.
bool factors_finite(const lusol::Factorization& f, std::string& why) {
  if (!f.has_factors()) return true;
  const auto& s = lusol::detail::FactorizationAccess::impl(f);
  const Index m = f.rows(), n = f.cols(), r = f.rank();
  if (r < 0 || r > std::min(m, n)) return why = "rank out of range", false;
  for (Index i = 0; i < m; ++i)
    if (s.lenr[i] < 0 || s.lenr[i] > n) return why = "row length out of range", false;
  bool empty = false, offset = false;
  for (Index k = 0; k < r; ++k) {
    const lusol::URow u = f.u_row(k);
    const Index len = s.lenr[u.row];
    if (u.row != f.row_order()[k]) return why = "u_row row is not row_order()[k]", false;
    if (u.columns.size() != u.values.size() ||
        u.columns.size() != static_cast<std::size_t>(len > 0 ? len - 1 : 0))
      return why = "u_row span length", false;
    if (u.column < 0 || u.column >= n) return why = "u_row column out of range", false;
    if (!std::isfinite(u.diagonal)) return why = "U entry not finite", false;
    const double piv = f.pivot(k);
    if (std::memcmp(&piv, &u.diagonal, sizeof piv) != 0)
      return why = "pivot(k) is not u_row(k).diagonal", false;
    for (std::size_t t = 0; t < u.values.size(); ++t) {
      if (!std::isfinite(u.values[t])) return why = "U entry not finite", false;
      if (u.columns[t] < 0 || u.columns[t] >= n) return why = "U column out of range", false;
    }
    if (len == 0) {
      empty = true;
      if (u.column != f.column_order()[k] || u.diagonal != 0.0)
        return why = "empty row: not a zero diagonal in column_order()[k]", false;
    } else if (u.column != f.column_order()[k]) {
      offset = true;
    }
  }
  g_empty_rows += empty;
  g_offset_rows += offset;
  if (empty) return why = "a row of U within the rank holds no entries", false;
  if (offset) return why = "a row of U is not led by its pivot column", false;
  for (Index t = 0; t < f.l_size(); ++t) {
    const lusol::LEntry e = f.l_entry(t);
    if (!std::isfinite(e.value)) return why = "L entry not finite", false;
    if (e.row < 0 || e.row >= m || e.pivot_row < 0 || e.pivot_row >= m)
      return why = "L index out of range", false;
  }
  (void)f.statistics();
  (void)f.refactorization_advice();
  // Solves and products on this state (in bounds; values not checked).
  lusol::SolveWorkspace ws(std::max(m, n));
  std::vector<double> vm(static_cast<std::size_t>(m), 1.0), vn(static_cast<std::size_t>(n), 1.0);
  std::vector<double> xm(static_cast<std::size_t>(m)), xn(static_cast<std::size_t>(n));
  (void)f.solve(vm, xn, ws);
  (void)f.solve_transpose(vn, xm, ws);
  std::fill(vm.begin(), vm.end(), 1.0);
  f.solve_l(vm);
  f.solve_l_transpose(vm);
  std::fill(vm.begin(), vm.end(), 1.0);
  (void)f.solve_u(vm, xn);
  std::fill(vn.begin(), vn.end(), 1.0);
  (void)f.solve_u_transpose(vn, xm);
  std::fill(vn.begin(), vn.end(), 1.0);
  f.multiply(vn, xm);
  f.multiply_transpose(vm, xn, ws);
  f.multiply_u(vn, xm);
  f.multiply_u_transpose(vm, xn);
  return true;
}

// After kNoDiagonalPivot: does the object's storage hold a NaN or Inf among
// the entries not yet eliminated? lu1fac leaves them where symmetric pivoting
// stopped: the active columns j (lenc[j] > 0) at a[locc[j] .. + lenc[j]). Every
// other value the elimination computed went into a row of U or a column of L,
// which are checked as they are stored (an overflow there ends the
// factorization with kNonFiniteFactors first), so this is the place where an
// overflow can be when the search for a diagonal pivot fails. The status is
// then kNonFiniteFactors, never kNoDiagonalPivot. (forget() leaves the storage
// as it is; it only drops the state.)
long g_no_diagonal_pivot = 0;
bool active_entries_finite(const lusol::Factorization& f, Index n) {
  const auto& s = lusol::detail::FactorizationAccess::impl(f);
  for (Index j = 0; j < n; ++j)
    for (Index l = s.locc[j]; l < s.locc[j] + s.lenc[j]; ++l)
      if (!std::isfinite(s.a[l])) return false;
  return true;
}

bool factor_status_allowed(FactorStatus st, const lusol::Factorization& f, Index n) {
  if (st == FactorStatus::kNoDiagonalPivot) {
    ++g_no_diagonal_pivot;
    return f.options().pivoting == Pivoting::kSymmetric && active_entries_finite(f, n);
  }
  return st == FactorStatus::kOk || st == FactorStatus::kSingular ||
         st == FactorStatus::kNonFiniteFactors;
}

// Factorize, then check the status set, the state after kNonFiniteFactors and
// the invariant after kOk/kSingular. Returns the status.
FactorStatus factorize_checked(lusol::Factorization& f, const Csc& c, const std::string& what) {
  const FactorStatus st = f.factorize(c.view());
  check(factor_status_allowed(st, f, c.n),
        what + ": status in the allowed set (kNoDiagonalPivot: symmetric pivoting, and no "
               "NaN or Inf among the entries not yet eliminated)");
  if (st == FactorStatus::kNonFiniteFactors) {
    check(!f.has_factors() && !f.has_pivot_order() && f.rank() == 0,
          what + ": no factors after kNonFiniteFactors");
  } else if (st == FactorStatus::kOk || st == FactorStatus::kSingular) {
    std::string why;
    check(factors_finite(f, why), what + ": factors finite (" + why + ")");
    const std::vector<lusol::Singularity> sing = f.singularities();
    for (const lusol::Singularity& x : sing)
      check(std::isfinite(x.diagonal) && x.position >= 0 && x.position < std::max(f.rows(), f.cols()),
            what + ": singularities() in range and finite");
    for (Index j = 0; j < f.cols(); ++j) (void)f.column_u_max(j);
  }
  return st;
}

// ---- (a) overflow reported as a singularity --------------------------------

void test_overflow_not_singular() {
  const double M = 1e308;
  const double A[] = {M, M, M, -M};  // U22 = -M - M = -Inf
  Csc c = csc(2, 2, A);
  for (Pivoting piv : kAllPivotings) {
    for (double dd : {0.5, 2.0}) {  // dense LU, or the sparse elimination throughout
      lusol::Options o;
      o.pivoting = piv;
      o.density_dense = dd;
      for (bool keep : {true, false}) {
        o.keep_factors = keep;
        lusol::Factorization f(o);
        const std::string what = std::string("[[M,M],[M,-M]] ") + name(piv) +
                                 " density_dense " + std::to_string(dd) +
                                 (keep ? "" : " keep_factors false");
        check(f.factorize(c.view()) == FactorStatus::kNonFiniteFactors, what + ": kNonFiniteFactors");
        check_no_factors(f, what);
      }
    }
  }
  // An update whose new U overflows: B = [[1, M], [0, M]], column 0 := (M, -M).
  const double M2 = 1.7e308;
  const double B[] = {1, M2, 0, M2};
  Csc cb = csc(2, 2, B);
  for (Pivoting piv : {Pivoting::kPartial, Pivoting::kRook, Pivoting::kComplete}) {
    lusol::Options o;
    o.pivoting = piv;
    lusol::Factorization f(o);
    check(f.factorize(cb.view()) == FactorStatus::kOk, std::string("B ") + name(piv) + ": kOk");
    const std::vector<double> a{M2, -M2};
    const lusol::UpdateResult r = f.replace_column(0, a);
    const std::string what = std::string("B, column 0 := (M, -M), ") + name(piv);
    check(r.status == UpdateStatus::kNonFiniteFactors, what + ": kNonFiniteFactors");
    check_no_factors(f, what);
  }
}

// ---- (b) an update that returned success with a NaN in U -----------------

void test_update_nan_not_success() {
  const double M = 1.5e308;
  const double A[] = {1, -0.25, 1, M,  //
                      0, 1, 4, M,      //
                      0, 0, 1, M,      //
                      0, 0, 0, M};
  Csc c = csc(4, 4, A);
  lusol::Factorization f;
  check(f.factorize(c.view()) == FactorStatus::kOk, "4x4 upper triangular: kOk");
  std::string why;
  check(factors_finite(f, why), "4x4: factors finite");
  const std::vector<double> a{3, 0, 1, 0};
  const lusol::UpdateResult r = f.replace_column(0, a);
  check(r.status == UpdateStatus::kNonFiniteFactors, "4x4, column 0 := (3,0,1,0): kNonFiniteFactors");
  check_no_factors(f, "4x4 after kNonFiniteFactors");
}

// ---- (c) out-of-range access when Inf reaches the dense LU ----------------

#include "test_nonfinite_cases.inc"

struct Case {
  const char* name;
  Index n;
  const double* a;
};
const Case kCases[] = {{"3x3", 3, nullptr},
                       {"4x4", 4, k_4x4},
                       {"7x7", 7, k_7x7},
                       {"6x6", 6, k_6x6},
                       {"23x23", 23, k_23x23}};

void test_dense_phase_non_finite() {
  const double M = 1e308;
  const double A3[] = {1, M, 1, -1, M, -1, 0, 1, 1};  // Inf reaches the dense LU
  // A larger finite matrix, factorized first so that the storage holds stale
  // values (the object is reused).
  const Index nw = 40;
  std::vector<double> W(static_cast<std::size_t>(nw * nw));
  std::mt19937 g(3);
  for (Index i = 0; i < nw; ++i)
    for (Index j = 0; j < nw; ++j)
      W[i * nw + j] = static_cast<double>(g() % 2001) / 100.0 - 10.0 + (i == j ? 30 : 0);
  Csc cw = csc(nw, nw, W.data());

  for (const Case& cs : kCases) {
    Csc c = csc(cs.n, cs.n, cs.a ? cs.a : A3);
    for (Pivoting piv : kAllPivotings) {
      for (double dd : {0.5, 0.3, 0.1, 0.01, 2.0}) {
        for (bool reuse : {false, true}) {
          lusol::Options o;
          o.pivoting = piv;
          o.density_dense = dd;
          lusol::Factorization f(o);
          if (reuse) check(f.factorize(cw.view()) == FactorStatus::kOk, "40x40 finite: kOk");
          const std::string what = std::string(cs.name) + " " + name(piv) + " density_dense " +
                                   std::to_string(dd) + (reuse ? " reused" : "");
          const FactorStatus st = factorize_checked(f, c, what);
          // The defaults (partial pivoting, density_dense 0.5) of the
          // reproductions: each of these overflows.
          if (piv == Pivoting::kPartial && dd == 0.5)
            check(st == FactorStatus::kNonFiniteFactors, what + ": kNonFiniteFactors");
        }
      }
    }
  }
  // The 3x3 matrix with any density: Inf in the dense LU or in the sparse U.
  {
    Csc c = csc(3, 3, A3);
    for (double dd : {0.5, 0.3, 0.1, 0.01, 2.0}) {
      lusol::Options o;
      o.density_dense = dd;
      lusol::Factorization f(o);
      check(f.factorize(c.view()) == FactorStatus::kNonFiniteFactors,
            "3x3 density_dense " + std::to_string(dd) + ": kNonFiniteFactors");
    }
  }
}

// Matrices on which one particular check is the one that finds the overflow
// (each test fails when that check is removed).
void test_single_checks() {
  // Symmetric pivoting: the fill at (2,1) is -5 * 1e308 = -Inf. lu1mxc moves
  // it to the top of its column, so the threshold test rejects every remaining
  // diagonal and the search finds no diagonal pivot: kNonFiniteFactors, not
  // kNoDiagonalPivot. With 1e3 in place of 1e308, kNoDiagonalPivot is right.
  for (double big : {1e308, 1e3}) {
    const double A[] = {1, big, 0, 0,   //
                        0, 1,   0, 1e10, //
                        5, 0,   1, 0,    //
                        0, 0,   1e10, 1};
    Csc c = csc(4, 4, A);
    for (double dd : {0.5, 1.0}) {
      lusol::Options o;
      o.pivoting = Pivoting::kSymmetric;
      o.density_dense = dd;
      lusol::Factorization f(o);
      const bool overflows = big > 1e300;
      const FactorStatus want =
          overflows ? FactorStatus::kNonFiniteFactors : FactorStatus::kNoDiagonalPivot;
      const std::string what = std::string("symmetric 4x4, a(0,1) = ") +
                               (overflows ? "1e308" : "1e3") + ", density_dense " +
                               std::to_string(dd);
      check(f.factorize(c.view()) == want,
            what + (overflows ? ": kNonFiniteFactors" : ": kNoDiagonalPivot"));
      check(!f.has_factors() && !f.has_pivot_order() && f.rank() == 0, what + ": no factors");
    }
  }
  // Rook pivoting: an entry of a column of L overflows.
  {
    lusol::Options o;
    o.pivoting = Pivoting::kRook;
    lusol::Factorization f(o);
    Csc c = csc(7, 2, k_7x2);
    check(f.factorize(c.view()) == FactorStatus::kNonFiniteFactors, "7x2 rook: kNonFiniteFactors");
    check_no_factors(f, "7x2 rook");
  }
  // Partial pivoting, wide: an Inf in the U part of the last dense rows.
  {
    lusol::Factorization f;
    Csc c = csc(6, 7, k_6x7);
    check(f.factorize(c.view()) == FactorStatus::kNonFiniteFactors,
          "6x7 partial: kNonFiniteFactors");
    check_no_factors(f, "6x7 partial");
  }
}

// The reused-object sequence that read before the start of an array (the
// factorization after 173 others on one object, density_dense 0.5).
void test_reused_object_sequence() {
  std::mt19937 rng(7);
  const double M = 1e308;
  lusol::Options o;
  o.density_dense = 0.5;
  lusol::Factorization f(o);
  int nonfinite = 0;
  for (int t = 0; t <= 173; ++t) {
    const int n = 3 + static_cast<int>(rng() % 6);
    std::vector<double> A(static_cast<std::size_t>(n * n), 0.0);
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < n; ++j) {
        const int r = static_cast<int>(rng() % 10);
        if (r < 5) {
          A[i * n + j] = 0;
        } else if (r < 8) {
          A[i * n + j] = static_cast<int>(rng() % 7) - 3;
        } else {
          const double s = (rng() & 1) ? M : -M;  // (two draws, in this order)
          A[i * n + j] = s * (0.5 + static_cast<double>(rng() % 100) / 100.0);
        }
      }
    Csc c = csc(n, n, A.data());
    const FactorStatus st = factorize_checked(f, c, "reused object, factorization " + std::to_string(t));
    if (st == FactorStatus::kNonFiniteFactors) ++nonfinite;
  }
  check(nonfinite > 0, "reused object: some factorizations overflow");
}

// ---- Randomized: factorizations and updates of matrices with huge entries --

// The numbers are made from the raw output of std::mt19937_64, which the
// standard specifies exactly (the std::*_distribution classes are not), with
// one draw per statement (the order in which the arguments of a call are
// evaluated is unspecified): every standard library and compiler sees the
// same sequence.
std::mt19937_64 g_rng(2026);
double urand() { return static_cast<double>(g_rng() >> 11) * 0x1p-53; }  // [0, 1)
Index irand(Index lo, Index hi) {  // [lo, hi]
  return lo + static_cast<Index>(g_rng() % static_cast<std::uint64_t>(hi - lo + 1));
}
double huge() {
  static const double scales[] = {1e308, 1.5e308, 1e307, 5e307, 1e300};
  const double sign = urand() < 0.5 ? -1 : 1;
  const double scale = scales[irand(0, 4)];
  const double v = sign * scale * (0.5 + urand());
  return std::isfinite(v) ? v : 1.7e308;
}
double entry(double phuge) {
  const double r = urand();
  if (r < phuge) return huge();
  if (r < phuge + 0.3) return static_cast<double>(irand(-3, 3));
  return 2 * urand() - 1;
}
// x with probability p, else 0 (one draw for the choice, then x's own).
double sometimes(double p, double phuge) {
  const bool take = urand() < p;
  return take ? entry(phuge) : 0.0;
}

// ordinary: no huge entries (no overflow), and some zero or repeated columns
// and zero rows, so that rank-deficient factors and their updates are common.
void test_random(int trials, Index maxn, bool ordinary = false) {
  lusol::Factorization reused;
  long counts[4] = {0, 0, 0, 0};  // factorize kNonFiniteFactors, other; update kNonFiniteFactors, other
  for (int trial = 0; trial < trials; ++trial) {
    const auto piv = static_cast<Pivoting>(irand(0, 3));
    const Index m = irand(1, maxn);
    const Index n = piv == Pivoting::kSymmetric ? m : irand(1, maxn);
    const double dens = 0.1 + 0.8 * urand();
    const double phuge = ordinary ? 0.0 : 0.05 + 0.5 * urand();
    std::vector<double> A(static_cast<std::size_t>(m * n), 0.0);
    for (Index i = 0; i < m; ++i)
      for (Index j = 0; j < n; ++j) {
        bool take = urand() < dens;
        if (!take && i == j) take = urand() < 0.5;
        if (take) A[i * n + j] = entry(phuge);
      }
    if (ordinary) {
      for (Index j = 0; j < n; ++j) {
        const double r = urand();
        if (r < 0.3 && j > 0) {
          const Index j2 = r < 0.15 ? -1 : irand(0, j - 1);  // zero, or a copy of column j2
          for (Index i = 0; i < m; ++i) A[i * n + j] = j2 < 0 ? 0.0 : A[i * n + j2];
        }
      }
      for (Index i = 0; i < m; ++i)
        if (urand() < 0.15)
          for (Index j = 0; j < n; ++j) A[i * n + j] = 0.0;
    }
    if (piv == Pivoting::kSymmetric)
      for (Index i = 0; i < m; ++i)
        for (Index j = 0; j < i; ++j) A[i * n + j] = A[j * n + i];
    Csc c = csc(m, n, A.data());
    lusol::Options o;
    o.pivoting = piv;
    o.keep_factors = urand() < 0.85;
    o.factor_tolerance = piv == Pivoting::kPartial ? 10.0 : 4.0 + 6 * urand();
    static const double dd[] = {0.5, 0.1, 0.01, 0.3, 2.0};
    o.density_dense = dd[irand(0, 4)];
    o.density_rows_off = urand() < 0.5 ? 0.3 : 0.05;
    o.max_search_columns = irand(1, 6);
    if (urand() < 0.2) o.storage.initial_length = irand(1, 3 * (m * n + m + n));
    const bool reuse = urand() < 0.5;
    lusol::Factorization fresh(o);
    if (reuse) reused.set_options(o);
    lusol::Factorization& f = reuse ? reused : fresh;
    const std::string what = "random trial " + std::to_string(trial);
    const FactorStatus st = factorize_checked(f, c, what);
    ++counts[st == FactorStatus::kNonFiniteFactors ? 0 : 1];
    for (int step = 0; step < 12 && f.has_factors(); ++step) {
      const Index mm = f.rows(), nn = f.cols();
      const double ph = ordinary ? 0.0 : 0.05 + 0.4 * urand();
      std::vector<double> col(static_cast<std::size_t>(mm)), rw(static_cast<std::size_t>(nn));
      for (auto& x : col) x = sometimes(0.5, ph);
      for (auto& x : rw) x = sometimes(0.5, ph);
      lusol::UpdateResult r;
      lusol::LSolvedColumn s;
      const int kind = static_cast<int>(irand(0, 8));
      switch (kind) {
        case 0: r = f.replace_column(irand(0, nn - 1), col); break;
        case 1: f.solve_l(col, s); r = f.replace_column(irand(0, nn - 1), s); break;
        case 2: r = f.add_column(col); break;
        case 3:
          if (nn < 2) continue;
          r = f.delete_column(irand(0, nn - 1));
          break;
        case 4: r = f.add_row(rw); break;
        case 5: r = f.replace_row(irand(0, mm - 1), rw); break;
        case 6: r = f.zero_row_to_end(irand(0, mm - 1)); break;
        case 7: {
          const bool big = urand() < 0.3 && !ordinary;
          const double beta = big ? huge() : 2 * urand() - 1;
          r = f.rank_one_update(beta, col, rw);
          break;
        }
        default: f.solve_l(col, s); r = f.rank_one_update(1.0, s, rw); break;
      }
      const std::string uw = what + " update " + std::to_string(step) + " kind " + std::to_string(kind);
      const bool ok = r.status == UpdateStatus::kOk || r.status == UpdateStatus::kSingular ||
                      r.status == UpdateStatus::kUnstable;
      check(ok || r.status == UpdateStatus::kNonFiniteInput ||
                r.status == UpdateStatus::kNonFiniteFactors ||
                (r.status == UpdateStatus::kRefactorize && kind <= 1),
            uw + ": status in the allowed set");
      if (r.status == UpdateStatus::kRefactorize) {
        ++g_refactorize;
        check(!f.has_factors() && !f.has_pivot_order() && f.rank() == 0,
              uw + ": no factors after kRefactorize");
      }
      ++counts[r.status == UpdateStatus::kNonFiniteFactors ? 2 : 3];
      if (r.status == UpdateStatus::kNonFiniteFactors) {
        check(!f.has_factors() && !f.has_pivot_order(), uw + ": no factors after kNonFiniteFactors");
        check(!ordinary, uw + ": no overflow from ordinary data");
      } else if (ok) {
        std::string why;
        check(factors_finite(f, why), uw + ": factors finite (" + why + ")");
        check(throws<std::logic_error>([&] { (void)f.singularities(); }),
              uw + ": singularities() throws after an update");
      }
    }
  }
  if (ordinary)
    check(counts[0] == 0 && counts[2] == 0, "random (ordinary): no kNonFiniteFactors");
  else
    check(counts[0] > 0 && counts[2] > 0, "random: both new statuses occur");
  std::printf("random%s: factorize %ld kNonFiniteFactors / %ld other; updates %ld / %ld\n",
              ordinary ? " (ordinary)" : "", counts[0], counts[1], counts[2], counts[3]);
}

}  // namespace

int main(int argc, char** argv) {
  if (argc > 2 && std::string(argv[1]) == "random") {
    for (int k = 2; k < argc; ++k) {
      g_rng.seed(std::stoull(argv[k]));
      test_random(2000, 12);
      test_random(2000, 12, true);
    }
    std::printf("kRefactorize %ld; kNoDiagonalPivot %ld; states with a row of U without "
                "entries %ld, with a row not led by its pivot column %ld\n",
                g_refactorize, g_no_diagonal_pivot, g_empty_rows, g_offset_rows);
    std::printf("%d checks, %d failures\n", g_checks, g_failures);
    return g_failures == 0 ? 0 : 1;
  }
  test_overflow_not_singular();
  test_update_nan_not_success();
  test_dense_phase_non_finite();
  test_single_checks();
  test_reused_object_sequence();
  test_random(600, 10);
  const long refactorize0 = g_refactorize;
  test_random(300, 10, true);
  // The ordinary (rank-deficient) run meets lu8rpc's defect: replace_column
  // reports kRefactorize, and no state with a broken row of U is ever reached.
  check(g_refactorize > refactorize0, "random (ordinary): kRefactorize occurs");
  check(g_empty_rows == 0 && g_offset_rows == 0, "random: no broken row of U reached");
  std::printf("kRefactorize %ld (ordinary run %ld); kNoDiagonalPivot %ld; states with a row "
              "of U without entries %ld, with a row not led by its pivot column %ld\n",
              g_refactorize, g_refactorize - refactorize0, g_no_diagonal_pivot, g_empty_rows,
              g_offset_rows);
  std::printf("%d checks, %d failures\n", g_checks, g_failures);
  return g_failures == 0 ? 0 : 1;
}
