// SPDX-License-Identifier: MIT OR BSD-3-Clause
// Copyright (c) 2026 Grant Hecht (C++ port)
//
// std::bad_alloc inside lusol::Factorization. The global operator new of this
// executable is replaced by one that can be told to fail the k-th allocation from
// now on. For every k up to the number of allocations of the call under test:
//   * the call throws std::bad_alloc (or succeeds, which ends the sweep);
//   * after the exception the object holds no factors and refuses solves with
//     std::logic_error, and factorizing again gives exactly the factors, and the
//     solutions, of an object that never failed;
//   * no allocation is left behind (the counts of new and delete agree once the
//     objects are gone). Under the sanitizer builds the same runs also check for
//     leaks and out-of-bounds accesses.
// Calls under test: factorize (first factorization, and replacing existing
// factors by those of a larger matrix), an update that has to grow the storage,
// and the updates that have to enlarge the index arrays (add_column, add_row).
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <new>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#include "lusol/lusol.hpp"

namespace {

// ---------------------------------------------------------------------------
// The allocation hook: fail_at > 0 counts down the allocations made; the one that
// reaches zero throws std::bad_alloc.
// ---------------------------------------------------------------------------
std::atomic<long> g_fail_at{0};
std::atomic<long> g_news{0};
std::atomic<long> g_deletes{0};
std::atomic<long> g_since_arm{0};  // allocations since the hook was armed
long g_thrown = 0;                 // bad_alloc exceptions caught by the tests

void arm(long k) {
  g_since_arm = 0;
  g_fail_at = k;
}
long disarm() {
  g_fail_at = 0;
  return g_since_arm.load();
}

}  // namespace

void* operator new(std::size_t size) {
  ++g_since_arm;
  const long k = g_fail_at.load();
  if (k > 0 && g_fail_at.fetch_sub(1) == 1) throw std::bad_alloc();
  void* p = std::malloc(size ? size : 1);
  if (!p) throw std::bad_alloc();
  ++g_news;
  return p;
}
void operator delete(void* p) noexcept {
  if (!p) return;
  ++g_deletes;
  std::free(p);
}
void operator delete(void* p, std::size_t) noexcept { operator delete(p); }

namespace {

using lusol::Index;

int g_failures = 0;
int g_checks = 0;

void check(bool ok, const std::string& what) {
  ++g_checks;
  if (!ok) {
    ++g_failures;
    if (g_failures <= 40) std::printf("FAIL: %s\n", what.c_str());
  }
}

struct Matrix {
  Index m = 0, n = 0;
  std::vector<Index> ti, tj;
  std::vector<double> tv;
  lusol::TripletView<Index> view() const { return {m, n, ti, tj, tv}; }
};

// Square, sparse, diagonally dominant: nonsingular, well conditioned.
Matrix make_matrix(Index n, std::uint64_t seed) {
  std::mt19937_64 g(seed);
  std::uniform_real_distribution<double> U(-1, 1);
  Matrix a;
  a.m = a.n = n;
  for (Index j = 0; j < n; ++j) {
    a.ti.push_back(j);
    a.tj.push_back(j);
    a.tv.push_back(8.0 + std::abs(U(g)));
    for (int t = 0; t < 3; ++t) {
      const Index i = static_cast<Index>(g() % static_cast<std::uint64_t>(n));
      bool dup = false;
      for (std::size_t k = 0; k < a.ti.size(); ++k)
        dup = dup || (a.ti[k] == i && a.tj[k] == j);
      if (dup) continue;
      a.ti.push_back(i);
      a.tj.push_back(j);
      a.tv.push_back(U(g));
    }
  }
  return a;
}

// Allocations that a caught std::bad_alloc leaves behind in the C++ runtime
// itself (none with libstdc++ and libc++), measured on a plain throw and catch.
long g_per_throw = 0;
void arm(long k);
long disarm();

// New and delete since a start point; the difference must be the runtime's share of
// the exceptions caught since. (Computed before the message of a check is built:
// building it allocates.)
struct Balance {
  long news0 = g_news.load(), deletes0 = g_deletes.load(), thrown0 = g_thrown;
  bool even() const {
    return g_news.load() - news0 - (g_deletes.load() - deletes0) == g_per_throw * (g_thrown - thrown0);
  }
  std::string text() const {
    return std::to_string(g_news.load() - news0) + " / " + std::to_string(g_deletes.load() - deletes0) +
           " with " + std::to_string(g_thrown - thrown0) + " exceptions";
  }
};

void calibrate() {
  const long n0 = g_news.load(), d0 = g_deletes.load();
  for (int k = 0; k < 8; ++k) {
    arm(1);
    try {
      char* p = new char[16];
      delete[] p;
    } catch (const std::bad_alloc&) {
    }
    disarm();
  }
  g_per_throw = ((g_news.load() - n0) - (g_deletes.load() - d0)) / 8;
}

bool same_bits(double x, double y) { return std::memcmp(&x, &y, sizeof x) == 0; }

std::vector<double> rhs(Index m, std::uint64_t seed) {
  std::mt19937_64 g(seed);
  std::uniform_real_distribution<double> U(-1, 1);
  std::vector<double> b(static_cast<std::size_t>(m));
  for (auto& x : b) x = U(g);
  return b;
}

// Same orders and the same solutions, bit for bit.
bool same_factors(const lusol::Factorization& f, const lusol::Factorization& g) {
  if (f.rows() != g.rows() || f.cols() != g.cols() || f.rank() != g.rank()) return false;
  if (!f.has_factors() || !g.has_factors()) return false;
  const auto pf = f.row_order(), pg = g.row_order(), qf = f.column_order(), qg = g.column_order();
  if (!std::equal(pf.begin(), pf.end(), pg.begin(), pg.end()) ||
      !std::equal(qf.begin(), qf.end(), qg.begin(), qg.end()))
    return false;
  const auto b = rhs(f.rows(), 99);
  std::vector<double> x(static_cast<std::size_t>(f.cols())), y(x.size());
  lusol::SolveWorkspace ws;
  (void)f.solve(b, x, ws);
  (void)g.solve(b, y, ws);
  for (std::size_t k = 0; k < x.size(); ++k)
    if (!same_bits(x[k], y[k])) return false;
  return true;
}

bool refuses_solves(lusol::Factorization& f) {
  const std::vector<double> b(static_cast<std::size_t>(f.rows()), 1.0);
  std::vector<double> x(static_cast<std::size_t>(f.cols()));
  try {
    (void)f.solve(b, x);
  } catch (const std::logic_error&) {
    return true;
  } catch (...) {
  }
  return false;
}

// Runs `call(f)` with the k-th allocation failing, for k = 1, 2, ... until the call
// succeeds. After every failure `recover` is checked. Returns the number of
// failing allocation points.
template <class Call, class Recover>
int sweep(const std::string& what, const lusol::Factorization& base, Call&& call, Recover&& recover) {
  int failing = 0;
  for (long k = 1; k < 100000; ++k) {
    lusol::Factorization f = base;  // the copy is made before the hook is armed
    bool thrown = false;
    arm(k);
    try {
      call(f);
    } catch (const std::bad_alloc&) {
      thrown = true;
      ++g_thrown;
    } catch (...) {
      disarm();
      check(false, what + ": an exception other than bad_alloc at allocation " + std::to_string(k));
      return failing;
    }
    const long made = disarm();
    if (!thrown) {
      check(made < k, what + ": the call succeeded although allocation " + std::to_string(k) +
                          " was to fail");
      break;
    }
    ++failing;
    check(!f.has_factors() && !f.has_pivot_order(),
          what + ": the object still has factors after bad_alloc at allocation " + std::to_string(k));
    check(refuses_solves(f), what + ": solve did not throw logic_error after bad_alloc at " +
                                 std::to_string(k));
    recover(f, k);
  }
  return failing;
}

// ---------------------------------------------------------------------------

void test_factorize() {
  const Matrix a = make_matrix(40, 1), big = make_matrix(90, 2);
  lusol::Factorization control, control_big;
  check(control.factorize(a.view()) == lusol::FactorStatus::kOk, "control factorization");
  check(control_big.factorize(big.view()) == lusol::FactorStatus::kOk, "control factorization (big)");
  const Balance balance;
  {
    // A first factorization, an exception at each allocation in turn.
    lusol::Factorization empty;
    const int failing = sweep(
        "factorize", empty, [&](lusol::Factorization& f) { (void)f.factorize(a.view()); },
        [&](lusol::Factorization& f, long k) {
          check(f.factorize(a.view()) == lusol::FactorStatus::kOk && same_factors(f, control),
                "factorize: not usable again after bad_alloc at allocation " + std::to_string(k));
        });
    check(failing >= 4, "factorize: only " + std::to_string(failing) + " allocation points tried");
    // Replacing existing factors: the old ones are gone once the call fails.
    lusol::Factorization had;
    check(had.factorize(a.view()) == lusol::FactorStatus::kOk, "factorization to be replaced");
    const int failing2 = sweep(
        "factorize (replacing factors)", had,
        [&](lusol::Factorization& f) { (void)f.factorize(big.view()); },
        [&](lusol::Factorization& f, long k) {
          check(f.factorize(big.view()) == lusol::FactorStatus::kOk && same_factors(f, control_big),
                "factorize (replacing): not usable again after bad_alloc at allocation " +
                    std::to_string(k));
        });
    check(failing2 >= 4, "factorize (replacing): only " + std::to_string(failing2) +
                             " allocation points tried");
    // A storage schedule that needs several attempts (the hook then also fails the
    // allocation of a longer storage).
    lusol::Options tight;
    tight.storage.initial_length = 1;
    lusol::Factorization tight_control(tight);
    check(tight_control.factorize(big.view()) == lusol::FactorStatus::kOk &&
              tight_control.statistics().factor_attempts > 1,
          "tight storage needs more than one attempt");
    lusol::Factorization tight_base(tight);
    const int failing3 = sweep(
        "factorize (several attempts)", tight_base,
        [&](lusol::Factorization& f) { (void)f.factorize(big.view()); },
        [&](lusol::Factorization& f, long k) {
          check(f.factorize(big.view()) == lusol::FactorStatus::kOk && same_factors(f, tight_control),
                "factorize (several attempts): not usable again after bad_alloc at allocation " +
                    std::to_string(k));
        });
    check(failing3 >= 4, "factorize (several attempts): too few allocation points");
  }
  const bool even = balance.even();
  check(even, "factorize: allocations and deallocations differ (" + balance.text() + ")");
}

// A column of the update sequence: dense enough to make U fill.
std::vector<double> update_column(Index m, Index j, std::uint64_t seed) {
  std::mt19937_64 g(seed);
  std::uniform_real_distribution<double> U(-1, 1);
  std::vector<double> c(static_cast<std::size_t>(m));
  for (auto& x : c) x = U(g);
  c[static_cast<std::size_t>(j)] += 10.0;  // keeps the matrix away from singular
  return c;
}

void test_update_growth() {
  const Index n = 60;
  const Matrix a = make_matrix(n, 3);
  lusol::Options tight;
  tight.storage.initial_length = 1;  // the least the factorization fits in: updates run out soon
  lusol::Factorization control(tight);
  check(control.factorize(a.view()) == lusol::FactorStatus::kOk, "update test: factorization");
  // Find the first update that has to grow the storage.
  const int kMax = 400;
  int grow_at = -1;
  for (int t = 0; t < kMax && grow_at < 0; ++t) {
    const Index j = (t * 7) % n;
    const auto col = update_column(n, j, 1000 + static_cast<std::uint64_t>(t));
    const Index g0 = control.statistics().storage_growths;
    const auto r = control.replace_column(j, col);
    if (r.status == lusol::UpdateStatus::kOutOfStorage) break;
    if (control.statistics().storage_growths > g0) grow_at = t;
  }
  check(grow_at >= 0, "update test: no update needed more storage in " + std::to_string(kMax) +
                          " tries");
  if (grow_at < 0) return;
  // The object just before that update.
  lusol::Factorization base(tight);
  check(base.factorize(a.view()) == lusol::FactorStatus::kOk, "update test: base factorization");
  for (int t = 0; t < grow_at; ++t) {
    const Index j = (t * 7) % n;
    (void)base.replace_column(j, update_column(n, j, 1000 + static_cast<std::uint64_t>(t)));
  }
  const Index jg = (grow_at * 7) % n;
  const auto colg = update_column(n, jg, 1000 + static_cast<std::uint64_t>(grow_at));
  {
    lusol::Factorization probe = base;
    const Index g0 = probe.statistics().storage_growths;
    (void)probe.replace_column(jg, colg);
    check(probe.statistics().storage_growths > g0, "update test: the chosen update does not grow");
  }
  lusol::Factorization fresh_control(tight);
  check(fresh_control.factorize(a.view()) == lusol::FactorStatus::kOk, "update test: reference object");
  const Balance balance;
  {
    const int failing = sweep(
        "replace_column (growing)", base,
        [&](lusol::Factorization& f) { (void)f.replace_column(jg, colg); },
        [&](lusol::Factorization& f, long k) {
          check(f.factorize(a.view()) == lusol::FactorStatus::kOk && same_factors(f, fresh_control),
                "replace_column (growing): not usable again after bad_alloc at allocation " +
                    std::to_string(k));
        });
    check(failing >= 1, "replace_column (growing): no allocation point failed");
    // An object copied before the update is untouched by the failure (go back by copying).
    lusol::Factorization saved = base;
    lusol::Factorization victim = base;
    arm(1);
    bool thrown = false;
    try {
      (void)victim.replace_column(jg, colg);
    } catch (const std::bad_alloc&) {
      thrown = true;
      ++g_thrown;
    }
    disarm();
    check(thrown && !victim.has_factors(), "replace_column (growing): the first allocation did not fail");
    check(saved.has_factors(), "the copy made before the update keeps its factors");
    lusol::Factorization expect = base;
    (void)expect.replace_column(jg, colg);
    lusol::Factorization again = saved;
    (void)again.replace_column(jg, colg);
    check(same_factors(again, expect), "the copy made before the update gives the update's result");
  }
  const bool even = balance.even();
  check(even, "update test: allocations and deallocations differ (" + balance.text() + ")");
}

void test_update_dimensions() {
  const Index n = 40;
  const Matrix a = make_matrix(n, 4);
  lusol::Factorization base;
  check(base.factorize(a.view()) == lusol::FactorStatus::kOk, "dimension test: factorization");
  lusol::Factorization control;
  check(control.factorize(a.view()) == lusol::FactorStatus::kOk, "dimension test: reference object");
  const auto col = update_column(n, 5, 77);
  std::vector<double> row(static_cast<std::size_t>(n));
  for (std::size_t k = 0; k < row.size(); ++k) row[k] = 0.01 * static_cast<double>(k % 7) - 0.02;
  row[3] = 4.0;
  const Balance balance;
  {
    const int f1 = sweep(
        "add_column", base, [&](lusol::Factorization& f) { (void)f.add_column(col); },
        [&](lusol::Factorization& f, long k) {
          check(f.factorize(a.view()) == lusol::FactorStatus::kOk && same_factors(f, control),
                "add_column: not usable again after bad_alloc at allocation " + std::to_string(k));
        });
    check(f1 >= 1, "add_column: no allocation point failed");
    const int f2 = sweep(
        "add_row", base, [&](lusol::Factorization& f) { (void)f.add_row(row); },
        [&](lusol::Factorization& f, long k) {
          check(f.factorize(a.view()) == lusol::FactorStatus::kOk && same_factors(f, control),
                "add_row: not usable again after bad_alloc at allocation " + std::to_string(k));
        });
    check(f2 >= 1, "add_row: no allocation point failed");
  }
  const bool even = balance.even();
  check(even, "dimension test: allocations and deallocations differ (" + balance.text() + ")");
}

}  // namespace

int main() {
  calibrate();
  std::printf("runtime allocations left per caught bad_alloc: %ld\n", g_per_throw);
  test_factorize();
  test_update_growth();
  test_update_dimensions();
  std::printf("allocation failure tests: %d checks, %d failures\n", g_checks, g_failures);
  return g_failures == 0 ? 0 : 1;
}
