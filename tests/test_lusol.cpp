// SPDX-License-Identifier: MIT OR BSD-3-Clause
// Copyright (c) 2026 Grant Hecht (C++ port)
//
// Self-contained tests of the C++ port: factorization of random, singular,
// rank-deficient, rectangular, badly scaled and nearly dense matrices with
// every pivoting option; solve residuals; reported rank on matrices of
// known rank; long random sequences of every update routine with the
// factors checked against a dense copy of A after each update; error
// returns (bad index, duplicate entry, insufficient storage) and argument
// validation at the boundary.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#include "lusol/routines.hpp"
// lu7asv and lu1rec are tested directly (test_lu7asv_fill_at_end).
#include "../src/lusol_internal.hpp"

using lusol::Index;

namespace {

int g_failures = 0;
int g_checks = 0;

void check(bool ok, const std::string& what) {
  ++g_checks;
  if (!ok) {
    ++g_failures;
    if (g_failures <= 40) std::printf("FAIL: %s\n", what.c_str());
  }
}

std::mt19937_64 rng(12345);
double urand() { return std::uniform_real_distribution<double>(0, 1)(rng); }
double nrand() { return std::normal_distribution<double>(0, 1)(rng); }
Index irand(Index lo, Index hi) { return std::uniform_int_distribution<Index>(lo, hi)(rng); }

struct Dense {
  Index m, n;
  std::vector<double> x;
  Dense(Index m_, Index n_) : m(m_), n(n_), x(static_cast<size_t>(m_ * n_), 0.0) {}
  double& operator()(Index i, Index j) { return x[static_cast<size_t>(i + j * m)]; }
  double operator()(Index i, Index j) const { return x[static_cast<size_t>(i + j * m)]; }
  double maxabs() const {
    double r = 0;
    for (double v : x) r = std::max(r, std::abs(v));
    return r;
  }
};

// All LUSOL arrays for one factorization (capacity cap for m and n).
struct LU {
  Index m = 0, n = 0, lena = 0, cap = 0;
  std::vector<Index> luparm = std::vector<Index>(30, 0);
  std::vector<double> parmlu = std::vector<double>(30, 0.0);
  std::vector<double> a, w;
  std::vector<Index> indc, indr, p, q, lenc, lenr, locc, locr, iploc, iqloc, ipinv, iqinv;

  LU(Index m_, Index n_, Index lena_, Index cap_, Index pivot)
      : m(m_), n(n_), lena(lena_), cap(cap_) {
    a.assign(static_cast<size_t>(lena), 0.0);
    indc.assign(static_cast<size_t>(lena), 0);
    indr.assign(static_cast<size_t>(lena), 0);
    for (auto* v : {&p, &q, &lenc, &lenr, &locc, &locr, &iploc, &iqloc, &ipinv, &iqinv})
      v->assign(static_cast<size_t>(cap), 0);
    w.assign(static_cast<size_t>(cap), 0.0);
    const double eps = std::numeric_limits<double>::epsilon();
    luparm[2] = 5;       // maxcol
    luparm[5] = pivot;   // TPP, TRP, TCP, TSP
    luparm[7] = 1;       // keepLU
    parmlu[0] = pivot == 0 ? 10.0 : 4.0;  // Ltol1
    parmlu[1] = 10.0;                     // Ltol2
    parmlu[2] = std::pow(eps, 0.8);       // small
    parmlu[3] = std::pow(eps, 0.67);      // Utol1
    parmlu[4] = std::pow(eps, 0.67);      // Utol2
    parmlu[5] = 3.0;                      // Uspace
    parmlu[6] = 0.3;                      // dens1
    parmlu[7] = 0.5;                      // dens2
  }

  Index factor(const Dense& A) {
    Index nelem = 0;
    for (Index j = 0; j < A.n; ++j)
      for (Index i = 0; i < A.m; ++i)
        if (A(i, j) != 0.0) {
          a[static_cast<size_t>(nelem)] = A(i, j);
          indc[static_cast<size_t>(nelem)] = i;
          indr[static_cast<size_t>(nelem)] = j;
          ++nelem;
        }
    Index inform = -99;
    lusol::raw::lu1fac(m, n, nelem, lena, luparm.data(), parmlu.data(), a.data(), indc.data(),
                  indr.data(), p.data(), q.data(), lenc.data(), lenr.data(), locc.data(),
                  locr.data(), iploc.data(), iqloc.data(), ipinv.data(), iqinv.data(), w.data(),
                  inform);
    return inform;
  }
  Index solve(Index mode, std::vector<double>& v, std::vector<double>& wv) {
    Index inform = -99;
    lusol::raw::lu6sol(mode, m, n, v.data(), wv.data(), lena, luparm.data(), parmlu.data(), a.data(),
                  indc.data(), indr.data(), p.data(), q.data(), lenc.data(), lenr.data(),
                  locc.data(), locr.data(), inform);
    return inform;
  }
  void mul(Index mode, std::vector<double>& v, std::vector<double>& wv) {
    lusol::raw::lu6mul(mode, m, n, v.data(), wv.data(), lena, luparm.data(), parmlu.data(), a.data(),
                  indc.data(), indr.data(), p.data(), q.data(), lenc.data(), lenr.data(),
                  locc.data(), locr.data());
  }
  Index nrank() const { return luparm[15]; }

  // Size every array exactly as LUSOL documents it (m for row arrays, n for
  // column arrays), so a sanitizer build reports any subscript past the end.
  void exact() {
    for (auto* v : {&p, &lenr, &locr, &iqloc, &ipinv}) v->resize(static_cast<size_t>(m));
    for (auto* v : {&q, &lenc, &locc, &iploc, &iqinv}) v->resize(static_cast<size_t>(n));
    w.resize(static_cast<size_t>(n));
  }
  Index mod(Index mode, double beta, std::vector<double>& v, std::vector<double>& wv) {
    Index inform = -99;
    lusol::raw::lu8mod(mode, m, n, beta, v.data(), wv.data(), lena, luparm.data(), parmlu.data(),
                  a.data(), indc.data(), indr.data(), p.data(), q.data(), lenc.data(),
                  lenr.data(), locc.data(), locr.data(), inform);
    return inform;
  }
  Index rpc(Index mode1, Index mode2, Index jrep, std::vector<double>& v,
            std::vector<double>& wv) {
    Index inform = -99;
    double diag = 0, vnorm = 0;
    lusol::raw::lu8rpc(mode1, mode2, m, n, jrep, v.data(), wv.data(), lena, luparm.data(),
                  parmlu.data(), a.data(), indc.data(), indr.data(), p.data(), q.data(),
                  lenc.data(), lenr.data(), locc.data(), locr.data(), inform, diag, vnorm);
    return inform;
  }
  // stored_U: the entries stored in rows p[0..nrank). storage_ok: rows in
  // pivotal positions nrank..m-1 are empty and every row of U lies in
  // 0..lrow. (lenU = stored_U() after lu1fac. After updates lenU can fall
  // short, as in LUSOL: lu7elm stores a new entry without counting it.)
  Index stored_U() const {
    Index sum = 0;
    for (Index k = 0; k < luparm[15]; ++k) sum += lenr[static_cast<size_t>(p[static_cast<size_t>(k)])];
    return sum;
  }
  bool storage_ok() const {
    const Index nr = luparm[15], lrow = luparm[24];
    for (Index k = 0; k < m; ++k) {
      const Index i = p[static_cast<size_t>(k)], len = lenr[static_cast<size_t>(i)];
      if (k >= nr && len != 0) return false;
      if (k < nr && len > 0 && locr[static_cast<size_t>(i)] + len - 1 > lrow) return false;
    }
    return true;
  }
};

// Relative error of the factors as a representation of A:
// max|LU x - A x| / (max|A| max|x| max(m,n)) for a random x.
double factor_error(LU& f, const Dense& A) {
  std::vector<double> x(static_cast<size_t>(f.cap)), y(static_cast<size_t>(f.cap), 0.0);
  for (Index j = 0; j < f.n; ++j) x[static_cast<size_t>(j)] = nrand();
  std::vector<double> xx = x;
  f.mul(5, y, xx);
  double err = 0, nx = 0;
  for (Index j = 0; j < f.n; ++j) nx = std::max(nx, std::abs(x[static_cast<size_t>(j)]));
  for (Index i = 0; i < f.m; ++i) {
    double yi = 0;
    for (Index j = 0; j < f.n; ++j) yi += A(i, j) * x[static_cast<size_t>(j)];
    err = std::max(err, std::abs(yi - y[static_cast<size_t>(i)]));
  }
  double scale = A.maxabs() * nx * static_cast<double>(std::max(f.m, f.n));
  return scale > 0 ? err / scale : err;
}

// max_k |L e_k|, the largest column of L (as a product of its factors).
double lcol_growth(LU& f) {
  double g = 0;
  std::vector<double> v(static_cast<size_t>(f.cap)), w(static_cast<size_t>(f.cap));
  for (Index i = 0; i < f.m; ++i) {
    std::fill(v.begin(), v.end(), 0.0);
    v[static_cast<size_t>(i)] = 1.0;
    lusol::raw::lu6mul(1, f.m, f.n, v.data(), w.data(), f.lena, f.luparm.data(), f.parmlu.data(),
                  f.a.data(), f.indc.data(), f.indr.data(), f.p.data(), f.q.data(),
                  f.lenc.data(), f.lenr.data(), f.locc.data(), f.locr.data());
    for (Index k = 0; k < f.m; ++k) g = std::max(g, std::abs(v[static_cast<size_t>(k)]));
  }
  return g;
}

Dense random_sparse(Index m, Index n, double dens, bool diag) {
  Dense A(m, n);
  for (Index j = 0; j < n; ++j)
    for (Index i = 0; i < m; ++i)
      if (urand() < dens) A(i, j) = nrand();
  if (diag)
    for (Index k = 0; k < std::min(m, n); ++k) A(k, k) = 2.0 + urand();
  return A;
}

// ---------------------------------------------------------------------
void test_factor_and_solve() {
  for (Index piv = 0; piv <= 3; ++piv)
    for (Index nn : {1, 2, 7, 30, 120, 400}) {
      // Diagonally dominant symmetric (valid for TSP too).
      Dense A(nn, nn);
      for (Index j = 0; j < nn; ++j)
        for (Index i = j + 1; i < nn; ++i)
          if (urand() < 4.0 / static_cast<double>(nn)) A(i, j) = A(j, i) = nrand();
      for (Index k = 0; k < nn; ++k) {
        double s = 0;
        for (Index i = 0; i < nn; ++i) s += std::abs(A(i, k));
        A(k, k) = s + 1.0;
      }
      LU f(nn, nn, std::max<Index>(10000, 10 * nn * nn / 4), nn, piv);
      std::string tag = "piv=" + std::to_string(piv) + " n=" + std::to_string(nn);
      check(f.factor(A) == 0, "factor nonsingular " + tag);
      check(f.nrank() == nn, "full rank " + tag);
      check(factor_error(f, A) < 1e-13, "factor error " + tag);
      // A x = b and A'y = c residuals.
      for (Index mode : {5, 6}) {
        std::vector<double> b(static_cast<size_t>(nn)), v(static_cast<size_t>(nn)),
            wv(static_cast<size_t>(nn));
        for (auto& x : b) x = nrand();
        if (mode == 5) v = b; else wv = b;
        check(f.solve(mode, v, wv) == 0, "solve inform " + tag);
        const std::vector<double>& x = mode == 5 ? wv : v;
        double res = 0, bn = 0;
        for (Index i = 0; i < nn; ++i) {
          double s = 0;
          for (Index j = 0; j < nn; ++j)
            s += (mode == 5 ? A(i, j) : A(j, i)) * x[static_cast<size_t>(j)];
          res = std::max(res, std::abs(s - b[static_cast<size_t>(i)]));
          bn = std::max(bn, std::abs(b[static_cast<size_t>(i)]));
        }
        check(res <= 1e-12 * (bn + 1.0), "solve residual mode " + std::to_string(mode) + " " + tag);
      }
    }
}

void test_shapes_and_scaling() {
  for (Index piv = 0; piv <= 2; ++piv)
    for (auto [m, n] : std::vector<std::pair<Index, Index>>{
             {1, 5}, {5, 1}, {40, 25}, {25, 40}, {200, 150}, {150, 200}, {60, 60}}) {
      for (int kind = 0; kind < 4; ++kind) {
        Dense A = random_sparse(m, n, kind == 2 ? 0.8 : 0.08, kind != 3);
        if (kind == 1) {  // badly scaled rows and columns
          for (Index j = 0; j < n; ++j)
            for (Index i = 0; i < m; ++i)
              A(i, j) *= std::pow(10.0, static_cast<double>((i * 7 + j * 3) % 13) - 6.0);
        }
        if (kind == 3) {  // empty rows and columns
          for (Index j = 0; j < n; ++j) A(m / 2, j) = 0.0;
          for (Index i = 0; i < m; ++i) A(i, n / 3) = 0.0;
        }
        LU f(m, n, std::max<Index>(10000, 6 * m * n), std::max(m, n), piv);
        std::string tag = "piv=" + std::to_string(piv) + " " + std::to_string(m) + "x" +
                          std::to_string(n) + " kind=" + std::to_string(kind);
        Index inform = f.factor(A);
        check(inform == 0 || inform == 1, "factor inform " + tag);
        check(f.nrank() <= std::min(m, n), "rank bound " + tag);
        if (kind == 3) check(f.nrank() < std::min(m, n), "empty row/col lowers rank " + tag);
        check(factor_error(f, A) < 1e-12, "factor error " + tag);
      }
    }
}

void test_known_rank() {
  // A = B*C with exact small-integer data: rank r exactly.
  for (Index piv : {1, 2})
    for (auto [m, n, r] : std::vector<std::tuple<Index, Index, Index>>{
             {10, 10, 3}, {30, 20, 7}, {20, 30, 7}, {50, 50, 25}, {80, 80, 79}}) {
      Dense B(m, r), C(r, n), A(m, n);
      for (auto& x : B.x) x = static_cast<double>(irand(-3, 3));
      for (auto& x : C.x) x = static_cast<double>(irand(-3, 3));
      for (Index k = 0; k < r; ++k) B(k, k) = 7.0, C(k, k) = 7.0;  // B, C full rank
      for (Index j = 0; j < n; ++j)
        for (Index i = 0; i < m; ++i)
          for (Index k = 0; k < r; ++k) A(i, j) += B(i, k) * C(k, j);
      LU f(m, n, std::max<Index>(10000, 6 * m * n), std::max(m, n), piv);
      std::string tag = "piv=" + std::to_string(piv) + " " + std::to_string(m) + "x" +
                        std::to_string(n) + " r=" + std::to_string(r);
      Index inform = f.factor(A);
      check(inform == (r < n ? 1 : 0), "singular inform " + tag);
      // LUSOL's numerical rank is n - nsing (nrank counts nonempty rows of U).
      check(n - f.luparm[10] == r, "rank " + tag + " got " + std::to_string(n - f.luparm[10]));
      Index nneg = 0;
      for (Index j = 0; j < n; ++j) nneg += f.w[static_cast<size_t>(j)] <= 0.0;
      check(nneg == n - r, "w marks dependent columns " + tag);
      check(factor_error(f, A) < 1e-12, "factor error " + tag);
    }
}

void test_errors() {
  Dense A = random_sparse(6, 6, 0.4, true);
  {  // bad index -> inform 3
    LU f(6, 6, 1000, 6, 0);
    Index nelem = 0;
    for (Index j = 0; j < 6; ++j)
      for (Index i = 0; i < 6; ++i)
        if (A(i, j) != 0) {
          f.a[static_cast<size_t>(nelem)] = A(i, j);
          f.indc[static_cast<size_t>(nelem)] = i;
          f.indr[static_cast<size_t>(nelem)] = j;
          ++nelem;
        }
    f.indc[0] = 6;  // rows are 0..5
    Index inform = 0;
    lusol::raw::lu1fac(6, 6, nelem, f.lena, f.luparm.data(), f.parmlu.data(), f.a.data(),
                  f.indc.data(), f.indr.data(), f.p.data(), f.q.data(), f.lenc.data(),
                  f.lenr.data(), f.locc.data(), f.locr.data(), f.iploc.data(), f.iqloc.data(),
                  f.ipinv.data(), f.iqinv.data(), f.w.data(), inform);
    check(inform == 3, "bad index gives inform 3");
  }
  {  // duplicate -> inform 4
    LU f(2, 2, 100, 2, 0);
    f.a[0] = 1;
    f.indc[0] = 0;
    f.indr[0] = 0;
    f.a[1] = 2;
    f.indc[1] = 0;
    f.indr[1] = 0;
    Index inform = 0;
    lusol::raw::lu1fac(2, 2, 2, f.lena, f.luparm.data(), f.parmlu.data(), f.a.data(), f.indc.data(),
                  f.indr.data(), f.p.data(), f.q.data(), f.lenc.data(), f.lenr.data(),
                  f.locc.data(), f.locr.data(), f.iploc.data(), f.iqloc.data(), f.ipinv.data(),
                  f.iqinv.data(), f.w.data(), inform);
    check(inform == 4, "duplicate gives inform 4");
  }
  {  // insufficient storage -> inform 7 and minlen reported
    Dense D = random_sparse(80, 80, 0.3, true);
    Index nelem = 0;
    for (double x : D.x) nelem += x != 0;
    LU f(80, 80, nelem + 2 * 160 + 5, 80, 0);
    check(f.factor(D) == 7, "insufficient storage gives inform 7");
    check(f.luparm[12] > f.lena, "minlen exceeds lena");
  }
  {  // all-zero matrix
    LU f(4, 3, 1000, 4, 0);
    Dense Z(4, 3);
    check(f.factor(Z) == 1, "zero matrix is singular");
    check(f.nrank() == 0, "zero matrix rank 0");
  }
  // Boundary validation.
  auto throws = [](auto&& fn) {
    try {
      fn();
    } catch (const std::invalid_argument&) {
      return true;
    }
    return false;
  };
  LU f(3, 3, 100, 3, 0);
  Index inform = 0;
  check(throws([&] {
          lusol::raw::lu1fac(0, 3, 0, f.lena, f.luparm.data(), f.parmlu.data(), f.a.data(),
                        f.indc.data(), f.indr.data(), f.p.data(), f.q.data(), f.lenc.data(),
                        f.lenr.data(), f.locc.data(), f.locr.data(), f.iploc.data(),
                        f.iqloc.data(), f.ipinv.data(), f.iqinv.data(), f.w.data(), inform);
        }),
        "m = 0 rejected");
  check(throws([&] {
          lusol::raw::lu1fac(3, 3, 200, f.lena, f.luparm.data(), f.parmlu.data(), f.a.data(),
                        f.indc.data(), f.indr.data(), f.p.data(), f.q.data(), f.lenc.data(),
                        f.lenr.data(), f.locc.data(), f.locr.data(), f.iploc.data(),
                        f.iqloc.data(), f.ipinv.data(), f.iqinv.data(), f.w.data(), inform);
        }),
        "nelem > lena rejected");
  f.luparm[5] = 4;
  check(throws([&] { f.factor(Dense(3, 3)); }), "luparm[5] = 4 (TDP, not implemented) rejected");
  f.luparm[5] = 0;
  f.factor(random_sparse(3, 3, 0.5, true));
  std::vector<double> v(3), wv(3);
  check(throws([&] { f.solve(9, v, wv); }), "lu6sol mode 9 rejected");
  check(!throws([&] { f.solve(5, v, wv); }), "lu6sol mode 5 accepted");
}

// Long random update sequences with a dense copy of A kept in step.
void test_updates() {
  for (Index piv = 0; piv <= 2; ++piv)
    for (Index seq = 0; seq < 6; ++seq) {
      Index m = irand(5, 60), n = irand(5, 60), nupd = 150;
      Dense A = random_sparse(m, n, 0.1, true);
      Index cap = std::max(m, n) + nupd + 1;
      LU f(m, n, 20 * (cap + 50) * 10, cap, piv);
      Index inform = f.factor(A);
      std::string base = "updates piv=" + std::to_string(piv) + " seq=" + std::to_string(seq);
      check(inform == 0 || inform == 1, base + " initial factor");
      double dropped = 0;  // bound on |E x| / |x| from deleted rows of U
      for (Index step = 0; step < nupd; ++step) {
        int op = static_cast<int>(irand(0, 7));
        std::vector<double> v(static_cast<size_t>(cap), 0.0), wv(static_cast<size_t>(cap), 0.0),
            wn(static_cast<size_t>(cap), 0.0);
        auto fill = [&](std::vector<double>& x, Index len) {
          for (Index k = 0; k < len; ++k)
            if (urand() < 0.3) x[static_cast<size_t>(k)] = nrand();
          x[static_cast<size_t>(irand(0, len - 1))] = nrand();
        };
        double diag = 0, vnorm = 0;
        std::string name;
        if (op <= 2) {
          name = "lu8rpc";
          Index jrep = irand(0, n - 1);
          fill(v, m);
          for (Index i = 0; i < m; ++i) A(i, jrep) = v[static_cast<size_t>(i)];
          lusol::raw::lu8rpc(1, 1, f.m, f.n, jrep, v.data(), wv.data(), f.lena, f.luparm.data(),
                        f.parmlu.data(), f.a.data(), f.indc.data(), f.indr.data(), f.p.data(),
                        f.q.data(), f.lenc.data(), f.lenr.data(), f.locc.data(), f.locr.data(),
                        inform, diag, vnorm);
        } else if (op == 3) {
          name = "lu8adc";
          fill(v, m);
          Dense B(m, n + 1);
          for (Index j = 0; j < n; ++j)
            for (Index i = 0; i < m; ++i) B(i, j) = A(i, j);
          for (Index i = 0; i < m; ++i) B(i, n) = v[static_cast<size_t>(i)];
          A = B;
          f.n = ++n;
          lusol::raw::lu8adc(1, f.m, f.n, v.data(), wv.data(), f.lena, f.luparm.data(),
                        f.parmlu.data(), f.a.data(), f.indc.data(), f.indr.data(), f.p.data(),
                        f.q.data(), f.lenc.data(), f.lenr.data(), f.locc.data(), f.locr.data(),
                        inform, diag, vnorm);
        } else if (op == 4) {
          name = "lu8adr";
          fill(wv, n);
          Dense B(m + 1, n);
          for (Index j = 0; j < n; ++j) {
            for (Index i = 0; i < m; ++i) B(i, j) = A(i, j);
            B(m, j) = wv[static_cast<size_t>(j)];
          }
          A = B;
          f.m = ++m;
          lusol::raw::lu8adr(f.m, f.n, wv.data(), f.lena, f.luparm.data(), f.parmlu.data(),
                        f.a.data(), f.indc.data(), f.indr.data(), f.p.data(), f.q.data(),
                        f.lenc.data(), f.lenr.data(), f.locc.data(), f.locr.data(), inform, diag);
        } else if (op == 5) {
          if (n <= 2) continue;
          name = "lu8dlc";
          Index jdel = irand(0, n - 1);
          lusol::raw::lu8dlc(f.m, f.n, jdel, f.lena, f.luparm.data(), f.parmlu.data(), f.a.data(),
                        f.indc.data(), f.indr.data(), f.p.data(), f.q.data(), f.lenc.data(),
                        f.lenr.data(), f.locc.data(), f.locr.data(), inform);
          Dense B(m, n - 1);
          for (Index j = 0, jj = 0; j < n; ++j) {
            if (j == jdel) continue;
            for (Index i = 0; i < m; ++i) B(i, jj) = A(i, j);
            ++jj;
          }
          A = B;
          f.n = --n;
        } else if (op == 6) {
          name = "lu8mod";
          double beta = nrand();
          fill(v, m);
          fill(wv, n);
          for (Index j = 0; j < n; ++j)
            for (Index i = 0; i < m; ++i)
              A(i, j) += beta * v[static_cast<size_t>(i)] * wv[static_cast<size_t>(j)];
          lusol::raw::lu8mod(1, f.m, f.n, beta, v.data(), wv.data(), f.lena, f.luparm.data(),
                        f.parmlu.data(), f.a.data(), f.indc.data(), f.indr.data(), f.p.data(),
                        f.q.data(), f.lenc.data(), f.lenr.data(), f.locc.data(), f.locr.data(),
                        inform);
        } else {
          if (urand() < 0.5) {
            name = "lu8rpr";
            Index irep = irand(0, m - 1);
            fill(wn, n);
            for (Index j = 0; j < n; ++j) A(irep, j) = wn[static_cast<size_t>(j)];
            lusol::raw::lu8rpr(1, 1, f.m, f.n, irep, v.data(), wv.data(), wn.data(), f.lena,
                          f.luparm.data(), f.parmlu.data(), f.a.data(), f.indc.data(),
                          f.indr.data(), f.p.data(), f.q.data(), f.lenc.data(), f.lenr.data(),
                          f.locc.data(), f.locr.data(), inform);
          } else {
            name = "lu8dlr";
            Index idel = irand(0, m - 1);
            lusol::raw::lu8dlr(1, f.m, f.n, idel, v.data(), wv.data(), f.lena, f.luparm.data(),
                          f.parmlu.data(), f.a.data(), f.indc.data(), f.indr.data(), f.p.data(),
                          f.q.data(), f.lenc.data(), f.lenr.data(), f.locc.data(),
                          f.locr.data(), inform);
            Dense B(m, n);  // row idel zeroed and moved to the bottom
            for (Index j = 0; j < n; ++j)
              for (Index i = 0, ii = 0; i < m; ++i)
                if (i != idel) B(ii++, j) = A(i, j);
            A = B;
          }
        }
        std::string tag = base + " step " + std::to_string(step) + " " + name;
        check(inform != 7 && inform != 8, tag + " inform " + std::to_string(inform));
        if (inform == 7 || inform == 8) break;
        // Contract (routines.hpp, "What the factors represent"): L*U = A - E,
        // where E gathers the rows of U deleted as negligible, each one
        // (L e_k) u' with max|u| <= Utol1 for lu8mod, lu8adr, lu8dlc (and
        // lu8dlr, lu8rpr through lu8mod), or max|u| = |diag| on exit for
        // lu8rpc and lu8adc. Such a deletion can hide behind inform 0
        // (the rank rose by one, then the new row was deleted).
        if (inform <= 0) {
          double u = 0;
          const double Utol1 = f.parmlu[3], Utol2 = f.parmlu[4];
          if (name == "lu8rpc" || name == "lu8adc") {
            if (inform == -1 || std::abs(diag) <= std::max(Utol1, Utol2 * vnorm))
              u = std::abs(diag);
          } else {
            u = Utol1;
          }
          dropped += lcol_growth(f) * static_cast<double>(n) * u;
        }
        double err = factor_error(f, A);
        const double tol = 1e-10 + dropped / (A.maxabs() * static_cast<double>(std::max(m, n)));
        check(err < tol, tag + " factor error " + std::to_string(err));
        if (err >= tol) break;
      }
    }
}

// ---------------------------------------------------------------------
// Regression tests for the places where this port differs from the
// Fortran reference (README, "Differences from LUSOL"). Each fails on the
// reference behaviour and passes on the port's.

// P*U*Q is upper trapezoidal: row p[k] starts with its diagonal in column
// q[k] and has no entry in an earlier column position.
bool trapezoid_ok(const LU& f) {
  std::vector<Index> pos(static_cast<size_t>(f.n), 0);
  for (Index k = 0; k < f.n; ++k) pos[static_cast<size_t>(f.q[static_cast<size_t>(k)])] = k;
  for (Index k = 0; k < f.nrank(); ++k) {
    const Index i = f.p[static_cast<size_t>(k)];
    const Index l1 = f.locr[static_cast<size_t>(i)], len = f.lenr[static_cast<size_t>(i)];
    for (Index l = l1; l < l1 + len; ++l) {
      const Index j = f.indr[static_cast<size_t>(l)];
      if (j < 0 || j >= f.n) return false;
      if (pos[static_cast<size_t>(j)] < k) return false;
      if (l == l1 && pos[static_cast<size_t>(j)] != k) return false;
    }
  }
  return true;
}

Dense diag_matrix(std::initializer_list<double> d) {
  Dense A(static_cast<Index>(d.size()), static_cast<Index>(d.size()));
  Index k = 0;
  for (double x : d) A(k, k) = x, ++k;
  return A;
}

// lu8mod on a rank-deficient U (nrank < m) must examine v at position
// nrank (0-based). lusol8b.f raised nrank before calling lu7elm, which skipped it.
void test_lu8mod_below_rank() {
  for (Index piv = 0; piv <= 2; ++piv) {
    Dense A = diag_matrix({1.0, 2.0, 0.0});
    LU f(3, 3, 200, 3, piv);
    f.exact();
    check(f.factor(A) == 1 && f.nrank() == 2, "lu8mod below rank: factor");
    std::vector<double> v{0, 0, 1}, wv{0, 0, 1};
    A(2, 2) = 1.0;
    Index inform = f.mod(1, 1.0, v, wv);
    check(inform == 1, "lu8mod below rank: inform 1 (rank rises), got " + std::to_string(inform));
    check(f.nrank() == 3, "lu8mod below rank: nrank 3");
    check(factor_error(f, A) < 1e-14, "lu8mod below rank: LU = A");
  }
}

// After lu7elm, lu8mod must add w only to rows in positions 0..nrank-1: v
// still holds the eliminated entries below, and on wide matrices the first
// nonzero of w can lie past position m (lusol8b.f read ip(k) for k > m).
void test_lu8mod_rows_beyond_rank() {
  {  // square: w's first nonzero lies beyond the new rank
    Dense A = diag_matrix({1.0, 0.0, 0.0});
    LU f(3, 3, 200, 3, 0);
    f.exact();
    check(f.factor(A) == 1 && f.nrank() == 1, "w beyond rank: factor");
    const Index jlast = f.q[2];  // the column in the last position
    std::vector<double> v{0, 1, 1}, wv(3, 0.0);
    wv[static_cast<size_t>(jlast)] = 1.0;
    for (Index i = 1; i < 3; ++i) A(i, jlast) += 1.0;
    Index inform = f.mod(1, 1.0, v, wv);
    check(inform == 1 && f.nrank() == 2, "w beyond rank: inform 1, nrank 2");
    check(f.storage_ok(), "w beyond rank: rows beyond nrank empty");
    check(factor_error(f, A) < 1e-14, "w beyond rank: LU = A");
    // A further update must see consistent storage.
    std::vector<double> c{3, 0, 0}, dw(3, 0.0);
    for (Index i = 0; i < 3; ++i) A(i, 0) = c[static_cast<size_t>(i)];
    inform = f.rpc(1, 1, 0, c, dw);
    check(inform >= -1 && inform <= 1 && f.storage_ok(), "w beyond rank: later lu8rpc");
    check(factor_error(f, A) < 1e-14, "w beyond rank: later LU = A");
  }
  for (Index piv = 0; piv <= 2; ++piv) {  // wide: kfirst > m
    Dense A(2, 4);
    A(0, 0) = 1.0;
    A(1, 1) = 1.0;
    LU f(2, 4, 200, 4, piv);
    f.exact();
    check(f.factor(A) == 1 && f.nrank() == 2, "wide lu8mod: factor (rank 2 < n: inform 1)");
    std::vector<double> v{1, 1}, wv{0, 0, 0, 0};
    wv[static_cast<size_t>(f.q[3])] = 2.0;  // only the last column position
    for (Index i = 0; i < 2; ++i) A(i, f.q[3]) += 2.0;
    Index inform = f.mod(1, 1.0, v, wv);
    check(inform == 0 && f.storage_ok(), "wide lu8mod: inform 0, storage");
    check(factor_error(f, A) < 1e-14, "wide lu8mod: LU = A");
  }
}

// lu1fac leaves no stale rows beyond nrank and its row file ends at the
// last row of U (lusol.f90 kept lenr < 0 or > 0 for those rows and set
// lrow past entries it did not move; lu1rec later glued those entries onto
// the next row moved to the end of the file).
void test_lu1fac_rows_beyond_rank() {
  auto run = [](const Dense& A, Index piv, const std::string& tag) {
    LU f(A.m, A.n, 20 * A.m * A.n + 100, std::max(A.m, A.n), piv);
    f.exact();
    Index inform = f.factor(A);
    check(inform == 0 || inform == 1, tag + " inform");
    check(f.storage_ok(), tag + " storage (lenr beyond nrank, lrow)");
    check(f.luparm[23] == f.stored_U(), tag + " lenU = stored entries of U");
    check(f.luparm[24] == f.luparm[23] - 1, tag + " row file is compact (lrow = lenU - 1)");
    check(factor_error(f, A) < 1e-12, tag + " LU = A");
  };
  for (Index piv = 0; piv <= 2; ++piv) {
    for (Index nn : {12, 40}) {  // dense, rank nn/2
      Dense A(nn, nn);
      const Index r = nn / 2;
      Dense B(nn, r), C(r, nn);
      for (auto& x : B.x) x = nrand();
      for (auto& x : C.x) x = nrand();
      for (Index i = 0; i < nn; ++i)
        for (Index j = 0; j < nn; ++j)
          for (Index k = 0; k < r; ++k) A(i, j) += B(i, k) * C(k, j);
      run(A, piv, "lu1fac beyond rank piv=" + std::to_string(piv) + " n=" + std::to_string(nn));
    }
    // Tall, sparse enough to start sparse and finish in the dense phase,
    // which leaves the rows it does not pivot on with stale lenr.
    const Index shapes[][2] = {{5, 3}, {30, 18}, {100, 70}};
    for (const auto& sh : shapes)
      for (int rep = 0; rep < 4; ++rep) {
        Dense A = random_sparse(sh[0], sh[1], 0.3, false);
        run(A, piv, "lu1fac beyond rank piv=" + std::to_string(piv) + " " +
                        std::to_string(sh[0]) + "x" + std::to_string(sh[1]) + " rep " +
                        std::to_string(rep));
      }
  }
}

// lu1fac with TRP or TCP and lena near minlen: the final compaction of the
// factors assumed they end at lena, but TRP and TCP keep workspace above
// them (lusol.f90 then overwrote blocks not yet moved: inform 1 with a U
// that is not triangular, nwh/lusol#8). Every lena must give inform 7 or
// factors that reproduce A.
void test_tight_storage_factor() {
  {  // nwh/lusol#8: 800 x 900 banded, rank deficient, TRP, lena 10000
    const Index m = 800, n = 900;
    Dense A(m, n);
    for (Index i = 0; i < m; ++i)
      for (Index j = 1; j <= 10; ++j) {
        const Index c = i + j - 5;
        if (c >= 0 && c < n - 1) A(i, c) = static_cast<double>(i + 1);
      }
    for (Index lena : {10000, 11390, 12000, 100000}) {
      LU f(m, n, lena, n, 1);
      f.parmlu[0] = 1.5;
      f.parmlu[1] = 1.5;
      f.exact();
      Index inform = f.factor(A);
      std::string tag = "issue 8 lena=" + std::to_string(lena);
      check(inform == 7 || inform == 1, tag + " inform " + std::to_string(inform));
      if (inform == 1) {
        check(trapezoid_ok(f), tag + " U trapezoidal");
        check(factor_error(f, A) < 1e-12, tag + " LU = A");
      }
    }
  }
  for (Index piv = 0; piv <= 2; ++piv)
    for (int kind = 0; kind < 3; ++kind) {
      const Index m = kind == 2 ? 60 : 50, n = kind == 2 ? 70 : 50;
      Dense A = random_sparse(m, n, kind == 0 ? 0.1 : 0.3, kind != 1);
      if (kind == 1)  // rank deficient: duplicate some rows
        for (Index i = 0; i < 10; ++i)
          for (Index j = 0; j < n; ++j) A(m - 1 - i, j) = A(i, j);
      LU big(m, n, 100000, std::max(m, n), piv);
      big.factor(A);
      const Index minlen = big.luparm[12];
      Index n7 = 0, nok = 0;
      for (Index lena = minlen / 2; lena <= 3 * minlen; lena += std::max<Index>(1, minlen / 40)) {
        LU f(m, n, lena, std::max(m, n), piv);
        f.exact();
        Index inform = f.factor(A);
        std::string tag = "tight lu1fac piv=" + std::to_string(piv) + " kind=" +
                          std::to_string(kind) + " lena=" + std::to_string(lena);
        if (inform == 7) {
          ++n7;
          continue;
        }
        ++nok;
        check(inform == 0 || inform == 1, tag + " inform " + std::to_string(inform));
        check(trapezoid_ok(f) && f.storage_ok(), tag + " storage");
        check(factor_error(f, A) < 1e-12, tag + " LU = A");
      }
      check(n7 > 0 && nok > 0, "tight lu1fac sweep spans inform 7 and success");
    }
}

// Long update sequences with lena small enough that the row file is
// compressed during the updates (lu1rec inside lu7bak, lu7for, lu8mod),
// on matrices with dependent rows. Covers the stale markers lusol7b.f's
// lu7bak cancelled after a compression followed by a row swap, and the
// stale row-file entries left by lu1fac.
void test_tight_storage_updates() {
  for (Index piv = 0; piv <= 2; ++piv)
    for (Index seq = 0; seq < 8; ++seq) {
      const Index nn = irand(20, 90);
      Dense A = random_sparse(nn, nn, 0.08, true);
      for (Index i = 0; i < nn / 5; ++i)  // dependent rows
        for (Index j = 0; j < nn; ++j) A(nn - 1 - i, j) = A(i, j) + A(i + 1, j);
      LU big(nn, nn, 200000, nn, piv);
      big.factor(A);
      LU f(nn, nn, big.luparm[12] + 3 * nn, nn, piv);
      f.exact();
      Index inform = f.factor(A);
      std::string base = "tight updates piv=" + std::to_string(piv) + " seq=" + std::to_string(seq);
      if (inform == 7) continue;
      check(inform == 0 || inform == 1, base + " factor");
      Index compressions = f.luparm[25];
      for (Index step = 0; step < 200; ++step) {
        std::vector<double> v(static_cast<size_t>(nn), 0.0), wv(static_cast<size_t>(nn), 0.0),
            wn(static_cast<size_t>(nn), 0.0);
        auto fill = [&](std::vector<double>& x) {
          for (auto& t : x)
            if (urand() < 0.15) t = nrand();
          x[static_cast<size_t>(irand(0, nn - 1))] = nrand();
        };
        const int op = static_cast<int>(irand(0, 3));
        if (op == 0) {
          Index jrep = irand(0, nn - 1);
          fill(v);
          for (Index i = 0; i < nn; ++i) A(i, jrep) = v[static_cast<size_t>(i)];
          inform = f.rpc(1, 1, jrep, v, wv);
        } else if (op == 1) {
          double beta = nrand();
          fill(v);
          fill(wv);
          for (Index j = 0; j < nn; ++j)
            for (Index i = 0; i < nn; ++i)
              A(i, j) += beta * v[static_cast<size_t>(i)] * wv[static_cast<size_t>(j)];
          inform = f.mod(1, beta, v, wv);
        } else if (op == 2) {
          Index irep = irand(0, nn - 1);
          fill(wn);
          for (Index j = 0; j < nn; ++j) A(irep, j) = wn[static_cast<size_t>(j)];
          lusol::raw::lu8rpr(1, 1, f.m, f.n, irep, v.data(), wv.data(), wn.data(), f.lena,
                        f.luparm.data(), f.parmlu.data(), f.a.data(), f.indc.data(),
                        f.indr.data(), f.p.data(), f.q.data(), f.lenc.data(), f.lenr.data(),
                        f.locc.data(), f.locr.data(), inform);
        } else {
          Index idel = irand(0, nn - 1);
          lusol::raw::lu8dlr(1, f.m, f.n, idel, v.data(), wv.data(), f.lena, f.luparm.data(),
                        f.parmlu.data(), f.a.data(), f.indc.data(), f.indr.data(), f.p.data(),
                        f.q.data(), f.lenc.data(), f.lenr.data(), f.locc.data(), f.locr.data(),
                        inform);
          Dense B(nn, nn);
          for (Index j = 0; j < nn; ++j)
            for (Index i = 0, ii = 0; i < nn; ++i)
              if (i != idel) B(ii++, j) = A(i, j);
          A = B;
        }
        if (inform == 7) break;  // out of storage: the factors must be rebuilt
        std::string tag = base + " step " + std::to_string(step) + " op " + std::to_string(op);
        check(inform >= -1 && inform <= 2, tag + " inform " + std::to_string(inform));
        check(f.storage_ok(), tag + " storage");
        const double err = factor_error(f, A);
        check(err < 1e-10, tag + " factor error " + std::to_string(err));
        if (err >= 1e-10 || !f.storage_ok()) break;
      }
      check(f.luparm[25] > compressions || seq > 0, base + " compressions happened");
    }
}

// lu7asv adding fill to the last row of the row file when only free slots
// follow it up to lrow (lu1rec leaves one per empty row): lusol7b.f scanned
// past lrow, wrote the fill there and left lrow unchanged, so the next row
// moved to the end overwrote it.
void test_lu7asv_fill_at_end() {
  const Index m = 2, n = 4, lena = 40;
  // indr = -1: free slots; indc = -1: not a marker; locc = -1: unmarked.
  std::vector<Index> luparm(30, 0), indc(lena, -1), indr(lena, -1), lenr{1, 0}, locr{4, -1},
      locc(n, -1);
  std::vector<double> parmlu(30, 0.0), a(lena, 0.0);
  parmlu[2] = 1e-13;
  a[4] = 1.0;  // row 0 = (1, 0, 0, 0) at position 4; row 1 empty
  indr[4] = 0;
  Index lrow = 4, ilast = -1, lenU = 1;  // lrow = last used position
  lusol::detail::lu1rec(m, true, luparm.data(), lrow, ilast, lena, a.data(), indr.data(),
                        lenr.data(), locr.data());
  check(lrow == 1 && locr[0] == 0 && indr[1] == -1, "lu7asv: lu1rec leaves a free slot at lrow");
  // w = (0, 2, 3, 4) packed at positions 29..31, marked by locc.
  for (Index k = 0; k < 3; ++k) {
    a[static_cast<size_t>(29 + k)] = 2.0 + static_cast<double>(k);
    indr[static_cast<size_t>(29 + k)] = 1 + k;
    indc[static_cast<size_t>(29 + k)] = -1;
    locc[static_cast<size_t>(1 + k)] = 29 + k;
  }
  bool nonfinite = false;
  lusol::detail::lu7asv(m, n, 0, 3, 29, 31, 0, 1.0, lena, luparm.data(), parmlu.data(), lenU,
                        lrow, a.data(), indc.data(), indr.data(), lenr.data(), locc.data(),
                        locr.data(), nonfinite);
  check(lenr[0] == 4 && locr[0] + lenr[0] - 1 <= lrow, "lu7asv: row 0 ends within lrow");
  for (auto& x : indc) x = -1;
  lusol::detail::lu7asv(m, n, 1, 3, 29, 31, 1, -1.0, lena, luparm.data(), parmlu.data(), lenU,
                        lrow, a.data(), indc.data(), indr.data(), lenr.data(), locc.data(),
                        locr.data(), nonfinite);
  double row0[4] = {0, 0, 0, 0};
  for (Index l = locr[0]; l < locr[0] + lenr[0]; ++l)
    row0[indr[static_cast<size_t>(l)]] += a[static_cast<size_t>(l)];
  check(row0[0] == 1 && row0[1] == 2 && row0[2] == 3 && row0[3] == 4,
        "lu7asv: row 0 intact after row 1 is moved to the end");
  check(lenU == 7, "lu7asv: lenU");
  check(!nonfinite, "lu7asv: finite entries are not reported as NaN or Inf");
}

// Tall matrix at full column rank: replacing a column with one that has
// entries below the triangle raises nrank to n+1 inside lu8rpc; the column
// permutation must stop at the last position n-1 (lusol.f90 cycled q
// through q(n+1), one past its end). lu8mod on a tall matrix at nrank = n
// is checked as well; its accesses to q stay within q[0..n) in the
// reference too.
void test_tall_full_rank_updates() {
  for (Index piv = 0; piv <= 2; ++piv) {
    Dense A(4, 1);
    A(0, 0) = 1.0;
    LU f(4, 1, 200, 4, piv);
    f.exact();
    check(f.factor(A) == 0 && f.nrank() == 1, "tall lu8rpc: factor");
    std::vector<double> v{0, 2, 0, 3}, wv(1, 0.0);
    A(0, 0) = 0.0;
    A(1, 0) = 2.0;
    A(3, 0) = 3.0;
    Index inform = f.rpc(1, 1, 0, v, wv);
    check(inform == 0 && f.nrank() == 1, "tall lu8rpc: inform 0, nrank 1, got " +
                                             std::to_string(inform) + " " +
                                             std::to_string(f.nrank()));
    check(f.storage_ok() && factor_error(f, A) < 1e-14, "tall lu8rpc: LU = A");
  }
  for (Index piv = 0; piv <= 2; ++piv) {
    Dense A(3, 2);
    A(0, 0) = 1.0;
    A(1, 1) = 1.0;
    LU f(3, 2, 200, 3, piv);
    f.exact();
    check(f.factor(A) == 0 && f.nrank() == 2, "tall lu8mod: factor");
    std::vector<double> v{0, 0, 1}, wv{1, 0};
    A(2, 0) = 1.0;
    Index inform = f.mod(1, 1.0, v, wv);
    check(inform == 0 && f.nrank() == 2, "tall lu8mod: inform 0, nrank 2");
    check(f.storage_ok() && factor_error(f, A) < 1e-14, "tall lu8mod: LU = A");
  }
}

// lu8dlc on a factorization of rank 0 (lusol8b.f read ip(0) in lu7for and
// lu7rnk and returned nrank = -1).
void test_lu8dlc_rank_zero() {
  Dense A(3, 3);
  LU f(3, 3, 200, 3, 0);
  check(f.factor(A) == 1 && f.nrank() == 0, "lu8dlc rank 0: factor");
  Index inform = -99;
  lusol::raw::lu8dlc(f.m, f.n, 1, f.lena, f.luparm.data(), f.parmlu.data(), f.a.data(), f.indc.data(),
                f.indr.data(), f.p.data(), f.q.data(), f.lenc.data(), f.lenr.data(),
                f.locc.data(), f.locr.data(), inform);
  f.n = 2;
  check(inform == 0 && f.nrank() == 0, "lu8dlc rank 0: inform 0, nrank 0");
  std::vector<Index> qs(f.q.begin(), f.q.begin() + 2);
  std::sort(qs.begin(), qs.end());
  check(qs[0] == 0 && qs[1] == 1, "lu8dlc rank 0: q is a permutation of 0..n-2");
  Dense B(3, 2);
  B(1, 1) = 5.0;
  std::vector<double> v{0, 5, 0}, wv(3, 0.0);
  inform = f.rpc(1, 1, 1, v, wv);
  // inform 2 ("unstable"), as in LUSOL: lu8rpc compares the new diagonal
  // with vnorm, the norm of the part of the column above row nrank, which
  // is 0 here. The factors are exact.
  check(inform == 2 && f.nrank() == 1 && factor_error(f, B) < 1e-14, "lu8dlc rank 0: later lu8rpc");
}

// lu8rpc and lu8adc on a factorization of rank 0 with a new column that
// is zero, or has no entry larger than small (lusol.f90 swapped q(krep)
// with q(0) and read p(0)). The rank stays 0: inform 0, U stays empty.
void test_lu8rpc_rank_zero() {
  auto rpc = [](LU& f, Index mode1, Index mode2, Index jrep, std::vector<double>& v,
                double& diag, double& vnorm) {
    std::vector<double> wv(static_cast<size_t>(f.n), 0.0);
    Index inform = -99;
    lusol::raw::lu8rpc(mode1, mode2, f.m, f.n, jrep, v.data(), wv.data(), f.lena, f.luparm.data(),
                  f.parmlu.data(), f.a.data(), f.indc.data(), f.indr.data(), f.p.data(),
                  f.q.data(), f.lenc.data(), f.lenr.data(), f.locc.data(), f.locr.data(),
                  inform, diag, vnorm);
    return inform;
  };
  auto q_is_perm = [](const LU& f) {
    std::vector<Index> qs(f.q.begin(), f.q.begin() + f.n);
    std::sort(qs.begin(), qs.end());
    for (Index k = 0; k < f.n; ++k)
      if (qs[static_cast<size_t>(k)] != k) return false;
    return true;
  };
  struct Case {
    const char* name;
    Index mode1, mode2, jrep;
    double v1;    // v = (0, v1, 0)
    bool tiny;    // A has one entry <= small (dropped by lu1fac)
  };
  const Case cases[] = {{"zero A, mode1 1, mode2 1", 1, 1, 1, 0.0, false},
                        {"zero A, mode1 1, mode2 2", 1, 2, 1, 0.0, false},
                        {"zero A, mode1 0, mode2 1", 0, 1, 2, 0.0, false},
                        {"zero A, v <= small", 1, 1, 0, 1e-14, false},
                        {"A = 1e-300 e0 e0', mode2 2", 1, 2, 2, 0.0, true}};
  for (const Case& c : cases) {
    const std::string tag = std::string("lu8rpc rank 0 (") + c.name + "): ";
    Dense A(3, 3);
    if (c.tiny) A(0, 0) = 1e-300;
    LU f(3, 3, 200, 3, 0);
    f.exact();
    check(f.factor(A) == 1 && f.nrank() == 0, tag + "factor");
    std::vector<double> v{0.0, c.v1, 0.0};
    double diag = -1, vnorm = -1;
    const Index inform = rpc(f, c.mode1, c.mode2, c.jrep, v, diag, vnorm);
    check(inform == 0 && f.nrank() == 0 && f.luparm[9] == 0, tag + "inform 0, nrank 0");
    check(diag == 0.0 && vnorm == 0.0, tag + "diag = vnorm = 0");
    check(q_is_perm(f) && f.storage_ok() && f.stored_U() == 0, tag + "q, storage");
    // The factors are still usable: a later replacement raises the rank.
    Dense B(3, 3);
    B(1, 1) = 5.0;
    std::vector<double> v2{0.0, 5.0, 0.0};
    check(rpc(f, 1, 1, 1, v2, diag, vnorm) == 2 && f.nrank() == 1 &&
              factor_error(f, B) < 1e-14,
          tag + "later lu8rpc");
  }
  {  // lu8adc: a zero third column added to a 3 x 2 zero matrix.
    LU f(3, 2, 200, 3, 0);
    f.exact();
    check(f.factor(Dense(3, 2)) == 1 && f.nrank() == 0, "lu8adc rank 0: factor");
    f.n = 3;
    f.exact();
    std::vector<double> v(3, 0.0), wv(3, 0.0);
    Index inform = -99;
    double diag = -1, vnorm = -1;
    lusol::raw::lu8adc(1, f.m, f.n, v.data(), wv.data(), f.lena, f.luparm.data(), f.parmlu.data(),
                  f.a.data(), f.indc.data(), f.indr.data(), f.p.data(), f.q.data(),
                  f.lenc.data(), f.lenr.data(), f.locc.data(), f.locr.data(), inform, diag,
                  vnorm);
    check(inform == 0 && f.nrank() == 0 && diag == 0.0 && vnorm == 0.0,
          "lu8adc rank 0: inform 0, nrank 0");
    check(q_is_perm(f) && f.storage_ok() && f.stored_U() == 0, "lu8adc rank 0: q, storage");
  }
}

// Index 0 wherever LUSOL used 0 as "none": row 0 and column 0 replaced,
// added, deleted, judged singular, in the last pivot position or empty,
// in every update routine and in lu1fac's outputs (jsing, jumin, lrow).
bool is_perm(const std::vector<Index>& x, Index len) {
  std::vector<Index> s(x.begin(), x.begin() + len);
  std::sort(s.begin(), s.end());
  for (Index k = 0; k < len; ++k)
    if (s[static_cast<size_t>(k)] != k) return false;
  return true;
}
// Rows p[k] that hold an entry in column j, k < nrank.
Index rows_with_column(const LU& f, Index j) {
  Index cnt = 0;
  for (Index k = 0; k < f.nrank(); ++k) {
    const Index i = f.p[static_cast<size_t>(k)];
    for (Index l = f.locr[static_cast<size_t>(i)];
         l < f.locr[static_cast<size_t>(i)] + f.lenr[static_cast<size_t>(i)]; ++l)
      if (f.indr[static_cast<size_t>(l)] == j) ++cnt;
  }
  return cnt;
}
bool locc_unmarked(const LU& f) {
  for (Index j = 0; j < f.n; ++j)
    if (f.locc[static_cast<size_t>(j)] != -1) return false;
  return true;
}
Index call_adc(LU& f, std::vector<double>& v) {
  std::vector<double> wv(static_cast<size_t>(f.cap), 0.0);
  Index inform = -99;
  double diag = 0, vnorm = 0;
  lusol::raw::lu8adc(1, f.m, f.n, v.data(), wv.data(), f.lena, f.luparm.data(), f.parmlu.data(),
                f.a.data(), f.indc.data(), f.indr.data(), f.p.data(), f.q.data(), f.lenc.data(),
                f.lenr.data(), f.locc.data(), f.locr.data(), inform, diag, vnorm);
  return inform;
}
Index call_adr(LU& f, std::vector<double>& w) {
  Index inform = -99;
  double diag = 0;
  lusol::raw::lu8adr(f.m, f.n, w.data(), f.lena, f.luparm.data(), f.parmlu.data(), f.a.data(),
                f.indc.data(), f.indr.data(), f.p.data(), f.q.data(), f.lenc.data(),
                f.lenr.data(), f.locc.data(), f.locr.data(), inform, diag);
  return inform;
}
Index call_dlc(LU& f, Index jdel) {
  Index inform = -99;
  lusol::raw::lu8dlc(f.m, f.n, jdel, f.lena, f.luparm.data(), f.parmlu.data(), f.a.data(),
                f.indc.data(), f.indr.data(), f.p.data(), f.q.data(), f.lenc.data(),
                f.lenr.data(), f.locc.data(), f.locr.data(), inform);
  return inform;
}
Index call_dlr(LU& f, Index idel) {
  std::vector<double> v(static_cast<size_t>(f.cap)), w(static_cast<size_t>(f.cap));
  Index inform = -99;
  lusol::raw::lu8dlr(1, f.m, f.n, idel, v.data(), w.data(), f.lena, f.luparm.data(),
                f.parmlu.data(), f.a.data(), f.indc.data(), f.indr.data(), f.p.data(),
                f.q.data(), f.lenc.data(), f.lenr.data(), f.locc.data(), f.locr.data(), inform);
  return inform;
}
Index call_rpr(LU& f, Index mode1, Index mode2, Index irep, std::vector<double>& wnew) {
  std::vector<double> v(static_cast<size_t>(f.cap)), w(static_cast<size_t>(f.cap), 0.0);
  Index inform = -99;
  lusol::raw::lu8rpr(mode1, mode2, f.m, f.n, irep, v.data(), w.data(), wnew.data(), f.lena,
                f.luparm.data(), f.parmlu.data(), f.a.data(), f.indc.data(), f.indr.data(),
                f.p.data(), f.q.data(), f.lenc.data(), f.lenr.data(), f.locc.data(),
                f.locr.data(), inform);
  return inform;
}
Dense random_nonsingular(Index n) {
  Dense A = random_sparse(n, n, 0.5, true);
  for (Index k = 0; k < n; ++k) A(k, k) += 4.0;
  return A;
}

void test_index_zero() {
  const double tol = 1e-12;
  for (Index piv = 0; piv <= 2; ++piv) {
    const std::string P = " piv=" + std::to_string(piv);
    // lu1fac: jsing and jumin are -1 when there is no such column, 0 when
    // the column is column 0; an empty row file has lrow = -1.
    {
      LU f(3, 3, 200, 3, piv);
      f.exact();
      Dense A = random_nonsingular(3);
      check(f.factor(A) == 0 && f.luparm[11] == -1 && f.luparm[18] >= 0 &&
                f.luparm[18] < 3 && locc_unmarked(f),
            "index 0: lu1fac nonsingular: jsing = -1" + P);
      Dense S(3, 3);  // column 0 and row 0 zero, rank 2
      S(1, 1) = 2.0;
      S(2, 2) = 3.0;
      S(1, 2) = 1.0;
      LU g(3, 3, 200, 3, piv);
      g.exact();
      check(g.factor(S) == 1 && g.nrank() == 2 && g.luparm[10] == 1 && g.luparm[11] == 0 &&
                g.w[0] <= 0.0 && g.q[2] == 0 && g.p[2] == 0 && g.lenr[0] == 0,
            "index 0: lu1fac column 0 singular: jsing = 0, q[2] = 0, row 0 last and empty" + P);
      check(factor_error(g, S) < tol && g.storage_ok(), "index 0: lu1fac S factors" + P);
      LU z(3, 3, 200, 3, piv);
      z.exact();
      check(z.factor(Dense(3, 3)) == 1 && z.nrank() == 0 && z.luparm[24] == -1 &&
                z.luparm[18] == -1 && z.luparm[22] == 0 && z.luparm[23] == 0,
            "index 0: lu1fac zero matrix: lrow = -1, jumin = -1" + P);
    }
    // lu8rpc: column 0 replaced by a new column, by zero, then (mode1 = 0)
    // restored into the last pivot position; out-of-range jrep.
    {
      LU f(4, 4, 400, 4, piv);
      f.exact();
      Dense A = random_nonsingular(4);
      check(f.factor(A) == 0, "index 0: lu8rpc factor" + P);
      std::vector<double> v(4), wv(4, 0.0);
      for (Index i = 0; i < 4; ++i) A(i, 0) = v[static_cast<size_t>(i)] = nrand();
      A(0, 0) += 5.0;
      v[0] += 5.0;
      Index inform = f.rpc(1, 1, 0, v, wv);
      check(inform == 0 && f.nrank() == 4 && factor_error(f, A) < tol && f.storage_ok() &&
                is_perm(f.q, 4) && locc_unmarked(f),
            "index 0: lu8rpc replaces column 0" + P);
      for (Index i = 0; i < 4; ++i) A(i, 0) = 0.0;
      inform = f.rpc(1, 0, 0, v, wv);
      check(inform == -1 && f.nrank() == 3 && f.q[3] == 0 && rows_with_column(f, 0) == 0 &&
                factor_error(f, A) < tol && f.storage_ok(),
            "index 0: lu8rpc column 0 replaced by zero goes beyond the rank" + P);
      for (Index i = 0; i < 4; ++i) A(i, 0) = v[static_cast<size_t>(i)] = nrand();
      A(0, 0) += 5.0;
      v[0] += 5.0;
      inform = f.rpc(0, 1, 0, v, wv);
      check(inform == 1 && f.nrank() == 4 && f.q[3] == 0 && factor_error(f, A) < tol &&
                f.storage_ok() && locc_unmarked(f),
            "index 0: lu8rpc mode1 = 0 puts column 0 in the last pivot position" + P);
      check(f.rpc(1, 1, -1, v, wv) == 8 && f.rpc(1, 1, 4, v, wv) == 8,
            "index 0: lu8rpc jrep = -1 and jrep = n give inform 8" + P);
    }
    // lu8rpc: the new column 0 is judged singular (its diagonal is small
    // relative to vnorm), so lu7rnk is called with jsing = 0 and must not
    // keep column 0 even though it holds the largest entry of the row.
    {
      LU f(2, 2, 100, 2, piv);
      f.exact();
      Dense A(2, 2);
      A(0, 0) = A(1, 1) = 1.0;
      check(f.factor(A) == 0, "index 0: jsing = 0 factor" + P);
      std::vector<double> v{1.0, 1e12}, wv(2, 0.0);
      const Index inform = f.rpc(1, 1, 0, v, wv);
      A(1, 0) = 1e12;
      check(inform == -1 && f.nrank() == 1 && f.q[1] == 0 && factor_error(f, A) < tol,
            "index 0: lu8rpc with jsing = 0 lowers the rank and leaves column 0 last" + P);
    }
    // lu8rpc on a wide matrix (nrank < n, so lu7rnk is called although the
    // new column is not singular, with jsing = -1): column 0 becomes the
    // pivot of row 0 and holds its largest entry; the rank must stay 1.
    {
      LU f(1, 2, 100, 2, piv);
      f.exact();
      Dense A(1, 2);
      A(0, 1) = 1.0;
      // inform 1: lu6chk counts the column beyond the rank (column 0) as
      // singular, so jsing = 0.
      check(f.factor(A) == 1 && f.nrank() == 1 && f.q[0] == 1 && f.luparm[11] == 0,
            "index 0: wide factor" + P);
      std::vector<double> v{5.0}, wv(2, 0.0);
      const Index inform = f.rpc(1, 1, 0, v, wv);
      A(0, 0) = 5.0;
      check(inform == 0 && f.nrank() == 1 && f.q[0] == 0 && factor_error(f, A) < tol &&
                f.storage_ok(),
            "index 0: lu8rpc wide: column 0 becomes the pivot (lu7rnk, jsing = -1)" + P);
    }
    // lu8adc adds column 0 (n grows from 0 to 1, after lu8dlc deleted the
    // only column 0 of a 2 x 1 matrix).
    {
      LU f(2, 1, 100, 2, piv);
      Dense A(2, 1);
      A(0, 0) = 2.0;
      A(1, 0) = 1.0;
      check(f.factor(A) == 0 && f.nrank() == 1, "index 0: lu8adc factor" + P);
      check(call_dlc(f, 0) == -1 && f.nrank() == 0 && f.stored_U() == 0,
            "index 0: lu8dlc deletes the only column 0" + P);
      std::vector<double> v{0.0, 3.0};
      const Index inform = call_adc(f, v);
      Dense B(2, 1);
      B(1, 0) = 3.0;
      // inform 2 as in LUSOL (see test_lu8dlc_rank_zero): U had no rows, so
      // vnorm = 0 and the new diagonal counts as unstable; the factors are
      // exact.
      check(inform == 2 && f.nrank() == 1 && f.q[0] == 0 && f.locc[0] == -1 &&
                factor_error(f, B) < tol && f.storage_ok(),
            "index 0: lu8adc adds column 0" + P);
    }
    // lu8adr adds row 0 (m grows from 0 to 1) to an empty factorization,
    // then a row whose largest entry is in column 0 to a rank-deficient
    // one (lu7rnk with jsing = -1 must keep column 0).
    {
      LU f(1, 2, 100, 2, piv);
      check(f.factor(Dense(1, 2)) == 1 && f.nrank() == 0 && f.luparm[24] == -1,
            "index 0: lu8adr empty factor" + P);
      std::vector<double> w{0.0, 4.0};
      Index inform = call_adr(f, w);
      Dense B(1, 2);
      B(0, 1) = 4.0;
      check(inform == 1 && f.nrank() == 1 && f.p[0] == 0 && factor_error(f, B) < tol &&
                f.storage_ok(),
            "index 0: lu8adr adds row 0" + P);
      f.m = 2;
      std::vector<double> w2{5.0, 1.0};
      inform = call_adr(f, w2);
      Dense C(2, 2);
      C(0, 1) = 4.0;
      C(1, 0) = 5.0;
      C(1, 1) = 1.0;
      check(inform == 1 && f.nrank() == 2 && factor_error(f, C) < tol && f.storage_ok() &&
                locc_unmarked(f),
            "index 0: lu8adr row with its largest entry in column 0 raises the rank" + P);
    }
    // lu8dlc deletes column 0; out-of-range jdel.
    {
      LU f(4, 4, 400, 4, piv);
      f.exact();
      Dense A = random_nonsingular(4);
      check(f.factor(A) == 0, "index 0: lu8dlc factor" + P);
      check(call_dlc(f, -1) == 8 && call_dlc(f, 4) == 8,
            "index 0: lu8dlc jdel = -1 and jdel = n give inform 8" + P);
      const Index inform = call_dlc(f, 0);
      f.n = 3;
      Dense B(4, 3);
      for (Index j = 0; j < 3; ++j)
        for (Index i = 0; i < 4; ++i) B(i, j) = A(i, j + 1);
      check(inform == -1 && f.nrank() == 3 && is_perm(f.q, 3) && factor_error(f, B) < tol &&
                f.storage_ok() && locc_unmarked(f),
            "index 0: lu8dlc deletes column 0" + P);
    }
    // lu8dlr deletes row 0 (it becomes the zero row m-1); out-of-range idel.
    {
      LU f(4, 4, 400, 4, piv);
      f.exact();
      Dense A = random_nonsingular(4);
      check(f.factor(A) == 0, "index 0: lu8dlr factor" + P);
      check(call_dlr(f, -1) == 8 && call_dlr(f, 4) == 8,
            "index 0: lu8dlr idel = -1 and idel = m give inform 8" + P);
      const Index inform = call_dlr(f, 0);
      Dense B(4, 4);
      for (Index j = 0; j < 4; ++j)
        for (Index i = 0; i < 3; ++i) B(i, j) = A(i + 1, j);
      check(inform == -1 && f.nrank() == 3 && is_perm(f.p, 4) && factor_error(f, B) < tol &&
                f.storage_ok() && locc_unmarked(f),
            "index 0: lu8dlr deletes row 0" + P);
    }
    // lu8rpr replaces row 0, by a new row, by zero, then (mode1 = 0) by a
    // new row again; out-of-range irep.
    {
      LU f(4, 4, 400, 4, piv);
      f.exact();
      Dense A = random_nonsingular(4);
      check(f.factor(A) == 0, "index 0: lu8rpr factor" + P);
      std::vector<double> wnew(4);
      for (Index j = 0; j < 4; ++j) A(0, j) = wnew[static_cast<size_t>(j)] = nrand();
      A(0, 0) += 5.0;
      wnew[0] += 5.0;
      Index inform = call_rpr(f, 1, 1, 0, wnew);
      check(inform == 0 && f.nrank() == 4 && factor_error(f, A) < tol && f.storage_ok(),
            "index 0: lu8rpr replaces row 0" + P);
      for (Index j = 0; j < 4; ++j) A(0, j) = 0.0;
      inform = call_rpr(f, 1, 0, 0, wnew);
      check(inform == -1 && f.nrank() == 3 && factor_error(f, A) < tol && f.storage_ok(),
            "index 0: lu8rpr row 0 replaced by zero lowers the rank" + P);
      for (Index j = 0; j < 4; ++j) A(0, j) = wnew[static_cast<size_t>(j)] = nrand();
      A(0, 0) += 5.0;
      wnew[0] += 5.0;
      inform = call_rpr(f, 0, 1, 0, wnew);
      check(inform == 1 && f.nrank() == 4 && factor_error(f, A) < tol && f.storage_ok() &&
                locc_unmarked(f),
            "index 0: lu8rpr mode1 = 0 restores row 0" + P);
      check(call_rpr(f, 1, 1, -1, wnew) == 8 && call_rpr(f, 1, 1, 4, wnew) == 8,
            "index 0: lu8rpr irep = -1 and irep = m give inform 8" + P);
    }
    // lu8mod with v = w = e0 on a matrix whose row 0 and column 0 are zero
    // (rank 2 -> 3), and with v = e0, w = -e0 * A(0,0) back to rank 2.
    {
      LU f(3, 3, 200, 3, piv);
      f.exact();
      Dense S(3, 3);
      S(1, 1) = 2.0;
      S(2, 2) = 3.0;
      S(1, 2) = 1.0;
      check(f.factor(S) == 1 && f.nrank() == 2, "index 0: lu8mod factor" + P);
      std::vector<double> v{1.0, 0.0, 0.0}, w{1.0, 0.0, 0.0};
      Index inform = f.mod(1, 7.0, v, w);
      S(0, 0) = 7.0;
      check(inform == 1 && f.nrank() == 3 && factor_error(f, S) < tol && f.storage_ok() &&
                locc_unmarked(f),
            "index 0: lu8mod adds e0 e0' to the zero row and column 0" + P);
      std::vector<double> v2{1.0, 0.0, 0.0}, w2{1.0, 0.0, 0.0};
      inform = f.mod(1, -7.0, v2, w2);
      S(0, 0) = 0.0;
      check(inform == -1 && f.nrank() == 2 && factor_error(f, S) < tol && f.storage_ok(),
            "index 0: lu8mod removes it again" + P);
    }
  }
}

// TSP: no acceptable diagonal pivot gives inform 9, as documented
// (lusol.f90 returned 1 with factors that do not reproduce A).
void test_tsp_no_diagonal_pivot() {
  Dense A(3, 3);
  A(0, 1) = A(1, 0) = A(1, 2) = A(2, 1) = 1.0;
  LU f(3, 3, 200, 3, 3);
  check(f.factor(A) == 9, "TSP without a diagonal pivot gives inform 9");
}

// TSP on a rectangular matrix is rejected at the boundary (lusol.f90 can
// return inform 0 with factors that do not reproduce A, or that hold an
// out-of-range row index).
void test_tsp_rectangular() {
  bool threw = false;
  try {
    LU g(3, 2, 200, 3, 3);
    g.factor(Dense(3, 2));
  } catch (const std::invalid_argument&) {
    threw = true;
  }
  check(threw, "TSP on a rectangular matrix is rejected");
}

// nwh/lusol#6: TRP on a matrix with zero columns.
void test_trp_zero_columns() {
  Dense A(3, 5);
  A(0, 0) = 1.0;
  A(1, 3) = 1.0;
  A(2, 4) = 1.0;
  LU f(3, 5, 200, 5, 1);
  f.exact();
  check(f.factor(A) == 1 && f.nrank() == 3, "issue 6: TRP with zero columns");
  check(trapezoid_ok(f) && factor_error(f, A) < 1e-15, "issue 6: LU = A");
}

// nwh/lusol#7: rows added to a rank-deficient factorization, then one
// deleted: lu8dlr lost the rank through the lu8mod defect nwh/lusol#9
// (see test_lu8mod_below_rank).
void test_add_rows_then_delete() {
  const double init[3][6] = {{1, 2, 3, 4, 0, 0}, {5, 6, 0, 0, 0, 0}, {0, 0, 0, 0, 7, 8}};
  Dense A(3, 6);
  for (Index i = 0; i < 3; ++i)
    for (Index j = 0; j < 6; ++j) A(i, j) = init[i][j];
  LU f(3, 6, 500, 6, 1);
  f.parmlu[0] = 2.0;
  f.parmlu[1] = 2.0;
  check(f.factor(A) == 1, "issue 7: factor (rank deficient in columns)");
  auto addrow = [&](Index col, double val) {
    Dense B(f.m + 1, 6);
    for (Index i = 0; i < f.m; ++i)
      for (Index j = 0; j < 6; ++j) B(i, j) = A(i, j);
    B(f.m, col) = val;
    A = B;
    std::vector<double> wv(6, 0.0);
    wv[static_cast<size_t>(col)] = val;
    f.m += 1;
    Index inform = -99;
    double diag = 0;
    lusol::raw::lu8adr(f.m, f.n, wv.data(), f.lena, f.luparm.data(), f.parmlu.data(), f.a.data(),
                  f.indc.data(), f.indr.data(), f.p.data(), f.q.data(), f.lenc.data(),
                  f.lenr.data(), f.locc.data(), f.locr.data(), inform, diag);
    return inform;
  };
  check(addrow(0, 5.0) == 1 && factor_error(f, A) < 1e-14, "issue 7: add row 3");
  // Row 4 = row 1 - row 3: the rank stays 4.
  check(addrow(1, 6.0) == 0 && factor_error(f, A) < 1e-14, "issue 7: add row 4 (dependent)");
  std::vector<double> v(6, 0.0), wv(6, 0.0);
  Index inform = -99;
  lusol::raw::lu8dlr(1, f.m, f.n, 3, v.data(), wv.data(), f.lena, f.luparm.data(), f.parmlu.data(),
                f.a.data(), f.indc.data(), f.indr.data(), f.p.data(), f.q.data(),
                f.lenc.data(), f.lenr.data(), f.locc.data(), f.locr.data(), inform);
  Dense B(5, 6);
  for (Index j = 0; j < 6; ++j)
    for (Index i = 0, ii = 0; i < 5; ++i)
      if (i != 3) B(ii++, j) = A(i, j);
  // Rows 0, 1, 2, 4 of the 5 x 6 matrix have rank 4.
  check(inform == 0 && f.nrank() == 4, "issue 7: delete row 3 keeps rank 4, got inform " +
                                           std::to_string(inform) + " nrank " +
                                           std::to_string(f.nrank()));
  check(factor_error(f, B) < 1e-14, "issue 7: LU = A after deleting row 3");
}

}  // namespace

int main(int argc, char** argv) {
  // With arguments, run only the tests named there.
  auto run = [&](const char* name, void (*test)()) {
    bool wanted = argc == 1;
    for (int k = 1; k < argc; ++k) wanted = wanted || std::strcmp(argv[k], name) == 0;
    if (wanted) test();
  };
  run("test_factor_and_solve", test_factor_and_solve);
  run("test_shapes_and_scaling", test_shapes_and_scaling);
  run("test_known_rank", test_known_rank);
  run("test_errors", test_errors);
  run("test_updates", test_updates);
  run("test_lu8mod_below_rank", test_lu8mod_below_rank);
  run("test_lu8mod_rows_beyond_rank", test_lu8mod_rows_beyond_rank);
  run("test_lu1fac_rows_beyond_rank", test_lu1fac_rows_beyond_rank);
  run("test_tight_storage_factor", test_tight_storage_factor);
  run("test_tight_storage_updates", test_tight_storage_updates);
  run("test_lu7asv_fill_at_end", test_lu7asv_fill_at_end);
  run("test_tall_full_rank_updates", test_tall_full_rank_updates);
  run("test_lu8dlc_rank_zero", test_lu8dlc_rank_zero);
  run("test_lu8rpc_rank_zero", test_lu8rpc_rank_zero);
  run("test_tsp_no_diagonal_pivot", test_tsp_no_diagonal_pivot);
  run("test_tsp_rectangular", test_tsp_rectangular);
  run("test_add_rows_then_delete", test_add_rows_then_delete);
  run("test_trp_zero_columns", test_trp_zero_columns);
  run("test_index_zero", test_index_zero);
  std::printf("%d checks, %d failures\n", g_checks, g_failures);
  return g_failures == 0 ? 0 : 1;
}
