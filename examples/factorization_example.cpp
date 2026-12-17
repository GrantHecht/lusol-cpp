// SPDX-License-Identifier: MIT OR BSD-3-Clause
// Usage example of lusol::Factorization: factorize a basis of [A, I], repair it when it is
// singular, solve, then do 100 column replacements, refactorizing when the object advises
// it. Returns 1 if any check fails.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <random>
#include <utility>
#include <vector>

#include "lusol/lusol.hpp"

namespace {

using I = std::int32_t;

// A random m x n sparse matrix in CSC, about `per_col` entries per column.
struct Csc {
  lusol::Index rows, cols;
  std::vector<I> start, row;
  std::vector<double> val;
  lusol::CscView<I> view() const { return {rows, cols, start, row, val}; }
};

Csc random_matrix(int m, int n, int per_col, std::mt19937& gen) {
  Csc A{m, n, {0}, {}, {}};
  std::uniform_int_distribution<int> pick(0, m - 1);
  std::uniform_real_distribution<double> value(-1.0, 1.0);
  for (int j = 0; j < n; ++j) {
    std::vector<int> rows;
    while (static_cast<int>(rows.size()) < per_col) {
      const int i = pick(gen);
      if (std::find(rows.begin(), rows.end(), i) == rows.end()) rows.push_back(i);
    }
    for (int i : rows) {
      A.row.push_back(i);
      A.val.push_back(value(gen));
    }
    A.start.push_back(static_cast<I>(A.row.size()));
  }
  return A;
}

// Column c of [A, I] (dense, length m).
std::vector<double> column_of(const Csc& A, I c) {
  std::vector<double> v(static_cast<std::size_t>(A.rows), 0.0);
  if (c < A.cols) {
    for (I t = A.start[c]; t < A.start[c + 1]; ++t) v[A.row[t]] = A.val[t];
  } else {
    v[c - A.cols] = 1.0;
  }
  return v;
}

// max_i |(B x - b)_i| for B = [A, I](:, basis).
double residual(const Csc& A, const std::vector<I>& basis, const std::vector<double>& x,
                const std::vector<double>& b) {
  std::vector<double> r(b.begin(), b.end());
  for (std::size_t k = 0; k < basis.size(); ++k) {
    const std::vector<double> col = column_of(A, basis[k]);
    for (std::size_t i = 0; i < r.size(); ++i) r[i] -= col[i] * x[k];
  }
  double big = 0;
  for (double t : r) big = std::max(big, std::abs(t));
  return big;
}

}  // namespace

int main() {
  const int m = 60, n = 150;
  std::mt19937 gen(12345);
  const Csc A = random_matrix(m, n, 4, gen);
  bool ok = true;

  lusol::Options options;
  options.pivoting = lusol::Pivoting::kPartial;
  options.refactorization.max_updates = 40;  // advice threshold: refactorize every 40 changes
  lusol::Factorization lu(options);
  lu.reserve(m, m, 20000);  // optional: no allocation below these sizes

  // ---- 1. A singular basis: column 3 twice, the rest structural. Repair it. ----
  std::vector<I> basis(m);
  for (int k = 0; k < m; ++k) basis[k] = static_cast<I>(k);
  basis[10] = 3;  // duplicate of basis[3]: B is singular
  lusol::FactorStatus st = lu.factorize(A.view(), lusol::ColumnSelection<I>{basis});
  std::printf("first basis: status %d, rank %ld of %d\n", static_cast<int>(st),
              static_cast<long>(lu.rank()), m);
  ok = ok && st == lusol::FactorStatus::kSingular;

  for (int round = 0; st == lusol::FactorStatus::kSingular && round < 4; ++round) {
    // LUSOL's slack repair: each dependent basis column -> the slack of its pivot row.
    for (const lusol::Singularity& s : lu.singularities()) {
      if (s.column >= 0 && s.row >= 0) basis[s.column] = static_cast<I>(n + s.row);
    }
    st = lu.factorize(A.view(), lusol::ColumnSelection<I>{basis});
    std::printf("after repair round %d: status %d, rank %ld\n", round, static_cast<int>(st),
                static_cast<long>(lu.rank()));
  }
  ok = ok && st == lusol::FactorStatus::kOk;
  if (!ok) return 1;

  // ---- 2. Solve B x = b and B' y = c. ----
  std::vector<double> b(m), x(m), c(m), y(m);
  for (int i = 0; i < m; ++i) b[i] = c[i] = 1.0 + i % 7;
  lusol::SolveInfo info = lu.solve(b, x);
  ok = ok && info.residual == 0.0 && residual(A, basis, x, b) < 1e-10;
  lusol::SolveWorkspace ws(m);  // a const solve, e.g. from another thread
  info = std::as_const(lu).solve_transpose(c, y, ws);
  ok = ok && info.residual == 0.0;  // nonsingular: nothing beyond the rank

  // ---- 3. 100 basis changes, refactorizing when the object advises it. ----
  std::uniform_int_distribution<int> enter(0, n + m - 1);
  lusol::LSolvedColumn spike;
  std::vector<double> d(m);
  int refactorizations = 0, changes = 0;
  double worst = 0;
  while (changes < 100) {
    const I q = static_cast<I>(enter(gen));
    if (std::find(basis.begin(), basis.end(), q) != basis.end()) continue;
    // FTRAN in two halves: spike = L^{-1} a_q, d = U^{-1} spike = B^{-1} a_q.
    lu.solve_l(column_of(A, q), spike);
    lu.solve_u(spike.values(), d);
    // Leaving position: the largest |d_r| (a pivot that keeps B well conditioned).
    const auto r = static_cast<lusol::Index>(
        std::max_element(d.begin(), d.end(),
                         [](double u, double v) { return std::abs(u) < std::abs(v); }) -
        d.begin());
    if (std::abs(d[r]) < 1e-8) continue;  // q is (nearly) dependent on the basis

    const lusol::UpdateResult up = lu.replace_column(r, spike);
    basis[r] = q;
    ++changes;
    if (up.status != lusol::UpdateStatus::kOk || up.rank_change != 0 ||
        lu.refactorization_advice().due()) {
      st = lu.factorize(A.view(), lusol::ColumnSelection<I>{basis});
      ++refactorizations;
      if (st != lusol::FactorStatus::kOk) {
        std::printf("refactorization: status %d\n", static_cast<int>(st));
        return 1;
      }
    }
    info = lu.solve(b, x);
    worst = std::max(worst, residual(A, basis, x, b));
  }
  ok = ok && worst < 1e-9;

  const lusol::Statistics s = lu.statistics();
  std::printf("100 changes, %d refactorizations, worst residual %.2e\n", refactorizations,
              worst);
  std::printf("rank %ld, nnz L %ld, nnz U %ld, updates %ld, storage %ld (capacity %ld)\n",
              static_cast<long>(s.rank), static_cast<long>(s.l_nonzeros),
              static_cast<long>(s.u_nonzeros), static_cast<long>(s.updates),
              static_cast<long>(s.storage_length), static_cast<long>(s.storage_capacity));
  std::printf("%s\n", ok ? "OK" : "FAILED");
  return ok ? 0 : 1;
}
