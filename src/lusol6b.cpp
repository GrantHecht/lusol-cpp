// SPDX-License-Identifier: MIT OR BSD-3-Clause
// Copyright (c) 2016 Systems Optimization Laboratory (LUSOL)
// Copyright (c) 2026 Grant Hecht (C++ port)
//
// Port of lusol6b.f: lu6mul (products with the factors).
// lu6prt is print-only and is not ported. lu6set (default parameters, or
// the factors of a diagonal matrix) is used by none of the ported
// routines nor by LUSOL's C interface, and is not ported.
#include "lusol_internal.hpp"

#include <algorithm>

namespace lusol {

using detail::F1;
using detail::kZero;
using std::min;

// Port of lusol6b.f: lu6mul.
// lu6mul  uses the factorization   A = L*U   as follows...
//
// mode
// ----
//  1    v  is changed to  L*v.             w  is not touched.
//  2    v  is changed to  L(t)*v.          w  is not touched.
//  3    v  is set to      U*w.             w  is not altered.
//  4    w  is set to      U(t)*v.          v  is not altered.
//  5    v  is set to      A*w.             w  is not altered.
//  6    w  is set to      A(t)*v.          v  is changed to  L(t)*v.
//
// If  mode .ge. 3,  v  and  w  must not be the same arrays.
//
// lenc(*)  and  locc(*)  are not used.
//
// 09 May 1988: First F77 version.
// 30 Jan 1996: Converted to lower case (finally!).
// 03 Mar 2004: Time to abolish the computed go to!!
// 14 Jul 2011: v = L'*v fixed.
void lu6mul(Index mode, Index m, Index n, double* __restrict v_, double* __restrict w_,
            Index lena, Index* __restrict luparm_, double* __restrict parmlu_,
            const double* __restrict a_, const Index* __restrict indc_,
            const Index* __restrict indr_, const Index* __restrict p_,
            const Index* __restrict q_, const Index* __restrict lenc_,
            const Index* __restrict lenr_, const Index* __restrict locc_,
            const Index* __restrict locr_) {
  detail::check_update_args("lu6mul", m, n, lena, luparm_, parmlu_, a_, indc_, indr_, p_, q_,
                            lenc_, lenr_, locc_, locr_);
  detail::check_mode("lu6mul", "mode", mode, 1, 6);
  detail::check_vector("lu6mul", "v", v_, true);
  detail::check_vector("lu6mul", "w", w_, mode >= 3);
  (void)parmlu_;
  (void)lenc_;
  (void)locc_;
  F1 v{v_};
  F1 w{w_};
  F1 luparm{luparm_};
  F1 a{a_};
  F1 indc{indc_};
  F1 indr{indr_};
  F1 ip{p_};
  F1 iq{q_};
  F1 lenr{lenr_};
  F1 locr{locr_};

  Index i = 0, j = 0, k = 0, klast = 0, l = 0, l1 = 0, l2 = 0, lenl = 0, nrank = 0;
  double t = 0;

  nrank = luparm(16);
  lenl = luparm(23);
  if (mode == 1) goto L100;
  if (mode == 2) goto L200;
  if (mode == 3) goto L300;
  if (mode == 4) goto L400;
  if (mode == 5) goto L300;
  if (mode == 6) goto L200;

  // ==================================================================
  // mode = 1 or 5.    Set  v = L*v.
  // ==================================================================
L100:
  l1 = lena + 1 - lenl;
  for (l = l1; l <= lena; ++l) {
    i = indr(l);
    if (v(i) != kZero) {
      j = indc(l);
      v(j) = v(j) - a(l) * v(i);
    }
  }

  return;

  // ==================================================================
  // mode = 2 or 6.    Set  v = L(t)*v.
  // 14 Jul 2011: We have to run forward thru the columns of L.
  //              The first column is at the end of memory.
  // ==================================================================
L200:
  l1 = lena + 1 - lenl;
  for (l = lena; l >= l1; --l) {
    j = indc(l);
    if (v(j) != kZero) {
      i = indr(l);
      v(i) = v(i) - a(l) * v(j);
    }
  }

  if (mode == 6) goto L400;
  return;

  // ==================================================================
  // mode = 3 or 5.    set  v = U*w.
  // ==================================================================

  // Find the last nonzero in  w(*).
  // (If there is none, the loop leaves klast = 0, as the Fortran DO.)
L300:
  for (klast = n; klast >= 1; --klast) {
    j = iq(klast);
    if (w(j) != kZero) goto L320;
  }

L320:
  klast = min(klast, nrank);
  for (k = klast + 1; k <= m; ++k) {
    i = ip(k);
    v(i) = kZero;
  }

  // Form U*w, using rows 1 to klast of U.
  for (k = 1; k <= klast; ++k) {
    t = kZero;
    i = ip(k);
    l1 = locr(i);
    l2 = l1 + lenr(i) - 1;

    for (l = l1; l <= l2; ++l) {
      j = indr(l);
      t = t + a(l) * w(j);
    }

    v(i) = t;
  }

  if (mode == 5) goto L100;
  return;

  // ==================================================================
  // mode = 4.    set  w = U(transpose)*v.
  // ==================================================================

  // Find the last nonzero in  v(*).
L400:
  for (klast = m; klast >= 1; --klast) {
    i = ip(klast);
    if (v(i) != kZero) goto L420;
  }

L420:
  klast = min(klast, nrank);

  for (j = 1; j <= n; ++j) {
    w(j) = kZero;
  }

  for (k = 1; k <= klast; ++k) {
    i = ip(k);
    t = v(i);
    if (t == kZero) continue;  // go to 480
    l1 = locr(i);
    l2 = l1 + lenr(i) - 1;

    for (l = l1; l <= l2; ++l) {
      j = indr(l);
      w(j) = w(j) + a(l) * t;
    }
  }
}

}  // namespace lusol
