// SPDX-License-Identifier: MIT OR BSD-3-Clause
// Consumer of the installed package: factorize a 2 x 2 matrix with the
// routines and with the class, check the rank and the permutations, and
// solve A x = b.
#include <cmath>
#include <vector>

#include "lusol/lusol.hpp"
#include "lusol/routines.hpp"

int main() {
  using lusol::Index;
  const Index m = 2, n = 2, lena = 100;
  // A = [ 2 0 ; 1 3 ] as (value, row, column) triples, 0-based.
  std::vector<double> a(lena), w(n), parmlu(30, 0.0);
  std::vector<Index> indc(lena), indr(lena), luparm(30, 0), p(m), q(n), lenc(n), lenr(m),
      locc(n), locr(m), iploc(n), iqloc(m), ipinv(m), iqinv(n);
  a[0] = 2.0, indc[0] = 0, indr[0] = 0;
  a[1] = 1.0, indc[1] = 1, indr[1] = 0;
  a[2] = 3.0, indc[2] = 1, indr[2] = 1;
  luparm[2] = 5;
  luparm[7] = 1;
  parmlu[0] = 10.0;
  parmlu[1] = 10.0;
  parmlu[2] = 1e-13;
  parmlu[3] = 1e-11;
  parmlu[4] = 1e-11;
  parmlu[5] = 3.0;
  parmlu[6] = 0.3;
  parmlu[7] = 0.5;
  Index inform = -1;
  lusol::raw::lu1fac(m, n, 3, lena, luparm.data(), parmlu.data(), a.data(), indc.data(), indr.data(),
                p.data(), q.data(), lenc.data(), lenr.data(), locc.data(), locr.data(),
                iploc.data(), iqloc.data(), ipinv.data(), iqinv.data(), w.data(), inform);
  if (inform != 0 || luparm[15] != 2) return 1;  // nrank
  if (p[0] + p[1] != 1 || p[0] * p[1] != 0 || q[0] + q[1] != 1 || q[0] * q[1] != 0) return 2;
  // Solve A x = b with b = A (1, 1)' = (2, 4)'.
  std::vector<double> v = {2.0, 4.0}, x(n);
  lusol::raw::lu6sol(5, m, n, v.data(), x.data(), lena, luparm.data(), parmlu.data(), a.data(),
                indc.data(), indr.data(), p.data(), q.data(), lenc.data(), lenr.data(),
                locc.data(), locr.data(), inform);
  if (inform != 0 || std::abs(x[0] - 1.0) > 1e-14 || std::abs(x[1] - 1.0) > 1e-14) return 3;
  // The class: the same matrix in triplets.
  const std::vector<Index> ti = {0, 1, 1}, tj = {0, 0, 1};
  const std::vector<double> tv = {2.0, 1.0, 3.0};
  lusol::Factorization lu;
  if (lu.factorize(lusol::TripletView<Index>{m, n, ti, tj, tv}) != lusol::FactorStatus::kOk)
    return 4;
  if (lu.rank() != 2) return 5;
  return 0;
}
