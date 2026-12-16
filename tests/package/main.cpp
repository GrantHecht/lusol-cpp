// SPDX-License-Identifier: MIT OR BSD-3-Clause
#include <vector>

#include "lusol/lusol.hpp"

int main() {
  using lusol::Index;
  const Index lena = 100;
  std::vector<double> a(lena), w(1), parmlu(30, 0.0);
  std::vector<Index> indc(lena), indr(lena), luparm(30, 0), v1(1), v2(1), v3(1), v4(1), v5(1),
      v6(1), v7(1), v8(1), v9(1), v10(1);
  a[0] = 2.0;
  indc[0] = 1;
  indr[0] = 1;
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
  lusol::lu1fac(1, 1, 1, lena, luparm.data(), parmlu.data(), a.data(), indc.data(), indr.data(),
                v1.data(), v2.data(), v3.data(), v4.data(), v5.data(), v6.data(), v7.data(),
                v8.data(), v9.data(), v10.data(), w.data(), inform);
  return inform == 0 ? 0 : 1;
}
