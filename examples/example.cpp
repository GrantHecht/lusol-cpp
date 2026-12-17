// SPDX-License-Identifier: MIT OR BSD-3-Clause
// Copyright (c) 2026 Grant Hecht (C++ port)
//
// Factorize a small sparse matrix, solve A x = b, then replace a column
// and solve again. All indices are 0-based. Returns 1 if a result is wrong.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <vector>

#include "lusol/routines.hpp"

int main() {
  using lusol::Index;
  const Index m = 3, n = 3;
  // A = [ 4 0 1 ; 2 5 0 ; 0 1 3 ] as (value, row, column) triples, 0-based.
  const std::vector<double> val = {4, 2, 5, 1, 1, 3};
  const std::vector<Index> row = {0, 1, 1, 2, 0, 2};
  const std::vector<Index> col = {0, 0, 1, 1, 2, 2};

  const Index nelem = static_cast<Index>(val.size());
  const Index lena = 10000;  // LUSOL suggests lena > max(2*nelem, 10*m, 10*n, 10000)
  std::vector<double> a(lena), w(n);
  std::vector<Index> indc(lena), indr(lena), p(m), q(n), lenc(n), lenr(m), locc(n), locr(m),
      iploc(n), iqloc(m), ipinv(m), iqinv(n);
  for (Index k = 0; k < nelem; ++k) {
    a[k] = val[k];
    indc[k] = row[k];  // row indices go in indc
    indr[k] = col[k];  // column indices go in indr
  }

  // Parameters (luparm[k] is LUSOL's luparm(k+1)); values as recommended by LUSOL.
  std::vector<Index> luparm(30, 0);
  std::vector<double> parmlu(30, 0.0);
  const double eps = std::numeric_limits<double>::epsilon();
  luparm[2] = 5;  // maxcol
  luparm[5] = 0;  // TPP: threshold partial pivoting
  luparm[7] = 1;  // keepLU
  parmlu[0] = 10.0;                // Ltol1
  parmlu[1] = 10.0;                // Ltol2
  parmlu[2] = std::pow(eps, 0.8);  // small
  parmlu[3] = std::pow(eps, 0.67); // Utol1
  parmlu[4] = std::pow(eps, 0.67); // Utol2
  parmlu[5] = 3.0;                 // Uspace
  parmlu[6] = 0.3;                 // dens1
  parmlu[7] = 0.5;                 // dens2

  Index inform = 0;
  lusol::raw::lu1fac(m, n, nelem, lena, luparm.data(), parmlu.data(), a.data(), indc.data(),
                indr.data(), p.data(), q.data(), lenc.data(), lenr.data(), locc.data(),
                locr.data(), iploc.data(), iqloc.data(), ipinv.data(), iqinv.data(), w.data(),
                inform);
  std::printf("lu1fac inform = %ld, rank = %ld\n", static_cast<long>(inform),
              static_cast<long>(luparm[15]));
  bool ok = inform == 0 && luparm[15] == 3;

  // |A x - b| for the current A (dense copy, for checking only).
  double A[3][3] = {{4, 0, 1}, {2, 5, 0}, {0, 1, 3}};
  auto residual = [&](const std::vector<double>& x, const std::vector<double>& b) {
    double r = 0;
    for (int i = 0; i < 3; ++i)
      r = std::max(r, std::abs(A[i][0] * x[0] + A[i][1] * x[1] + A[i][2] * x[2] - b[i]));
    return r;
  };

  // Solve A x = b (mode 5: v holds b on entry, x is returned in w).
  std::vector<double> v = {5, 7, 4}, x(n);
  lusol::raw::lu6sol(5, m, n, v.data(), x.data(), lena, luparm.data(), parmlu.data(), a.data(),
                indc.data(), indr.data(), p.data(), q.data(), lenc.data(), lenr.data(),
                locc.data(), locr.data(), inform);
  std::printf("x = %g %g %g\n", x[0], x[1], x[2]);
  ok = ok && inform == 0 && residual(x, {5, 7, 4}) < 1e-14;

  // Replace column 1 of A by (1, 1, 1)' and solve again.
  std::vector<double> anew = {1, 1, 1}, unused(n);
  double diag = 0, vnorm = 0;
  for (int i = 0; i < 3; ++i) A[i][1] = 1;
  lusol::raw::lu8rpc(1, 1, m, n, 1, anew.data(), unused.data(), lena, luparm.data(), parmlu.data(),
                a.data(), indc.data(), indr.data(), p.data(), q.data(), lenc.data(), lenr.data(),
                locc.data(), locr.data(), inform, diag, vnorm);
  std::printf("lu8rpc inform = %ld\n", static_cast<long>(inform));
  ok = ok && inform == 0;
  v = {5, 7, 4};
  lusol::raw::lu6sol(5, m, n, v.data(), x.data(), lena, luparm.data(), parmlu.data(), a.data(),
                indc.data(), indr.data(), p.data(), q.data(), lenc.data(), lenr.data(),
                locc.data(), locr.data(), inform);
  std::printf("x = %g %g %g\n", x[0], x[1], x[2]);
  ok = ok && inform == 0 && residual(x, {5, 7, 4}) < 1e-14;
  std::printf("%s\n", ok ? "ok" : "WRONG RESULT");
  return ok ? 0 : 1;
}
