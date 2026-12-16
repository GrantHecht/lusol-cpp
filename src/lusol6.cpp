// SPDX-License-Identifier: MIT OR BSD-3-Clause
// Copyright (c) 2016 Systems Optimization Laboratory (LUSOL)
// Copyright (c) 2026 Grant Hecht (C++ port)
//
// Port of the solve routines of lusol.f90 (lu6sol and its subsidiaries,
// "lusol6a"), and of lu6chk.
#include "lusol_internal.hpp"

#include <algorithm>
#include <cmath>

namespace lusol {

using detail::kOne;
using detail::kZero;
using std::abs;
using std::max;
using std::min;

// Port of lusol.f90: lu6sol.
// lu6sol  uses the factorization  A = L U  as follows:
//
// mode
//  1    v  solves   L v = v(input).   w  is not touched.
//  2    v  solves   L'v = v(input).   w  is not touched.
//  3    w  solves   U w = v.          v  is not altered.
//  4    v  solves   U'v = w.          w  is destroyed.
//  5    w  solves   A w = v.          v  is altered as in 1.
//  6    v  solves   A'v = w.          w  is destroyed.
//  7    v  solves   L D v = v(input)  (as in the reference: lu6LD, then lu6Lt).
//  8    v  solves   L|D|v = v(input)  (as in the reference: lu6LD, then lu6Lt).
//
// If mode = 3,4,5,6, v and w must not be the same arrays.
// If lu1fac has just been used to factorize a symmetric matrix A
// (which must be definite or quasi-definite), the factors A = L U
// may be regarded as A = LDL', where D = diag(U).  In such cases,
// mode 7 and 8 involve the factors of the symmetric matrix.
//
// inform = 0 if the solve was performed, = 1 if the system was found to
// be incompatible (resid > 0 in lu6U or lu6Ut).
void lu6sol_1b(Index mode, Index m, Index n, double* __restrict v, double* __restrict w,
            Index lena, Index* __restrict luparm, double* __restrict parmlu,
            const double* __restrict a, const Index* __restrict indc,
            const Index* __restrict indr, const Index* __restrict p,
            const Index* __restrict q, const Index* __restrict lenc,
            const Index* __restrict lenr, const Index* __restrict locc,
            const Index* __restrict locr, Index& inform) {
  detail::check_lu6sol_args(mode, m, n, v, w, lena, luparm, parmlu, a, indc, indr, p,
                            q, lenc, lenr, locc, locr);
  (void)locc;
  if (mode == 1) {  // Solve  L v(new) = v.
    detail::lu6L(inform, m, n, v, lena, luparm, parmlu, a, indc, indr, lenc);
  } else if (mode == 2) {  // Solve  L'v(new) = v.
    detail::lu6Lt(inform, m, n, v, lena, luparm, parmlu, a, indc, indr, lenc);
  } else if (mode == 3) {  // Solve  U w = v.
    detail::lu6U(inform, m, n, v, w, lena, luparm, parmlu, a, indr, p, q, lenr, locr);
  } else if (mode == 4) {  // Solve  U'v = w.
    detail::lu6Ut(inform, m, n, v, w, lena, luparm, parmlu, a, indr, p, q, lenr,
                  locr);
  } else if (mode == 5) {  // Solve  A w      = v
    detail::lu6L(inform, m, n, v, lena, luparm, parmlu, a, indc, indr, lenc);
    detail::lu6U(inform, m, n, v, w, lena, luparm, parmlu, a, indr, p, q, lenr, locr);
  } else if (mode == 6) {  // Solve  A'v = w
    detail::lu6Ut(inform, m, n, v, w, lena, luparm, parmlu, a, indr, p, q, lenr,
                  locr);
    detail::lu6Lt(inform, m, n, v, lena, luparm, parmlu, a, indc, indr, lenc);
  } else if (mode == 7) {  // Solve  LDv(bar) = v
    detail::lu6LD(inform, 1, m, n, v, lena, luparm, parmlu, a, indc, indr, lenc, locr);
    detail::lu6Lt(inform, m, n, v, lena, luparm, parmlu, a, indc, indr, lenc);
  } else if (mode == 8) {  // Solve  L|D|v(bar) = v
    detail::lu6LD(inform, 2, m, n, v, lena, luparm, parmlu, a, indc, indr, lenc, locr);
    detail::lu6Lt(inform, m, n, v, lena, luparm, parmlu, a, indc, indr, lenc);
  }
}

namespace detail {

// Port of lusol.f90: lu6L.
// lu6L   solves   L v = v(input).
//
// 15 Dec 2002: First version derived from lu6sol.
// 15 Dec 2002: Current version.
void lu6L(Index& inform, Index m, Index n, double* __restrict v, Index lena,
          Index* __restrict luparm, double* __restrict parmlu, const double* __restrict a,
          const Index* __restrict indc, const Index* __restrict indr,
          const Index* __restrict lenc) {
  (void)m;
  (void)n;

  Index i = 0, ipiv = 0, j = 0, k = 0, l = 0, l1 = 0, len = 0, lenL = 0, lenL0 = 0;
  Index numL = 0, numL0 = 0;
  double small = 0, vpiv = 0;

  numL0 = luparm[19];
  lenL0 = luparm[20];
  lenL = luparm[22];
  small = parmlu[2];
  inform = 0;
  l1 = lena + 1;

  for (k = 1; k <= numL0; ++k) {
    len = lenc[k - 1];
    l = l1;
    l1 = l1 - len;
    ipiv = indr[l1 - 1];
    vpiv = v[ipiv - 1];

    if (abs(vpiv) > small) {
      // ***** This loop could be coded specially.
      for (Index ldummy = 1; ldummy <= len; ++ldummy) {
        l = l - 1;
        j = indc[l - 1];
        v[j - 1] = v[j - 1] + a[l - 1] * vpiv;
      }
    }
  }

  l = lena - lenL0 + 1;
  numL = lenL - lenL0;

  // ***** This loop could be coded specially.
  for (Index ldummy = 1; ldummy <= numL; ++ldummy) {
    l = l - 1;
    i = indr[l - 1];
    if (abs(v[i - 1]) > small) {
      j = indc[l - 1];
      v[j - 1] = v[j - 1] + a[l - 1] * v[i - 1];
    }
  }

  // Exit.
  luparm[9] = inform;
}

// Port of lusol.f90: lu6Lt.
// lu6Lt  solves   L'v = v(input).
//
// 15 Dec 2002: First version derived from lu6sol.
// 15 Dec 2002: Current version.
void lu6Lt(Index& inform, Index m, Index n, double* __restrict v, Index lena,
           Index* __restrict luparm, double* __restrict parmlu, const double* __restrict a,
           const Index* __restrict indc, const Index* __restrict indr,
           const Index* __restrict lenc) {
  (void)m;
  (void)n;

  Index i = 0, ipiv = 0, j = 0, k = 0, l = 0, l1 = 0, l2 = 0, len = 0, lenL = 0, lenL0 = 0;
  Index numL0 = 0;
  double small = 0, sum = 0;

  numL0 = luparm[19];
  lenL0 = luparm[20];
  lenL = luparm[22];
  small = parmlu[2];
  inform = 0;
  l1 = lena - lenL + 1;
  l2 = lena - lenL0;

  // ***** This loop could be coded specially.
  for (l = l1; l <= l2; ++l) {
    j = indc[l - 1];
    if (abs(v[j - 1]) > small) {
      i = indr[l - 1];
      v[i - 1] = v[i - 1] + a[l - 1] * v[j - 1];
    }
  }

  for (k = numL0; k >= 1; --k) {
    len = lenc[k - 1];
    sum = kZero;
    l1 = l2 + 1;
    l2 = l2 + len;

    // ***** This loop could be coded specially.
    for (l = l1; l <= l2; ++l) {
      j = indc[l - 1];
      sum = sum + a[l - 1] * v[j - 1];
    }

    ipiv = indr[l1 - 1];
    v[ipiv - 1] = v[ipiv - 1] + sum;
  }

  // Exit.
  luparm[9] = inform;
}

// Port of lusol.f90: lu6U.
// lu6U   solves   U w = v.          v  is not altered.
//
// 15 Dec 2002: First version derived from lu6sol.
// 15 Dec 2002: Current version.
void lu6U(Index& inform, Index m, Index n, double* __restrict v, double* __restrict w,
          Index lena, Index* __restrict luparm, double* __restrict parmlu,
          const double* __restrict a, const Index* __restrict indr,
          const Index* __restrict p, const Index* __restrict q,
          const Index* __restrict lenr, const Index* __restrict locr) {
  (void)lena;

  Index i = 0, j = 0, k = 0, klast = 0, l = 0, l1 = 0, l2 = 0, l3 = 0, nrank = 0;
  Index nrank1 = 0;
  double resid = 0, small = 0, t = 0;

  nrank = luparm[15];
  small = parmlu[2];
  inform = 0;
  nrank1 = nrank + 1;
  resid = kZero;

  // Find the first nonzero in v(1:nrank), counting backwards.
  for (klast = nrank; klast >= 1; --klast) {
    i = p[klast - 1];
    if (abs(v[i - 1]) > small) break;
  }

  for (k = klast + 1; k <= n; ++k) {
    j = q[k - 1];
    w[j - 1] = kZero;
  }

  // Do the back-substitution, using rows 1:klast of U.
  for (k = klast; k >= 1; --k) {
    i = p[k - 1];
    t = v[i - 1];
    l1 = locr[i - 1];
    l2 = l1 + 1;
    l3 = l1 + lenr[i - 1] - 1;

    // ***** This loop could be coded specially.
    for (l = l2; l <= l3; ++l) {
      j = indr[l - 1];
      t = t - a[l - 1] * w[j - 1];
    }

    j = q[k - 1];
    if (abs(t) <= small) {
      w[j - 1] = kZero;
    } else {
      w[j - 1] = t / a[l1 - 1];
    }
  }

  // Compute residual for overdetermined systems.
  for (k = nrank1; k <= m; ++k) {
    i = p[k - 1];
    resid = resid + abs(v[i - 1]);
  }

  // Exit.
  if (resid > kZero) inform = 1;
  luparm[9] = inform;
  parmlu[19] = resid;
}

// Port of lusol.f90: lu6Ut.
// lu6Ut  solves   U'v = w.          w  is destroyed.
//
// 15 Dec 2002: First version derived from lu6sol.
// 15 Dec 2002: Current version.
void lu6Ut(Index& inform, Index m, Index n, double* __restrict v, double* __restrict w,
           Index lena, Index* __restrict luparm, double* __restrict parmlu,
           const double* __restrict a, const Index* __restrict indr,
           const Index* __restrict p, const Index* __restrict q,
           const Index* __restrict lenr, const Index* __restrict locr) {
  (void)lena;

  Index i = 0, j = 0, k = 0, l = 0, l1 = 0, l2 = 0, nrank = 0, nrank1 = 0;
  double resid = 0, small = 0, t = 0;

  nrank = luparm[15];
  small = parmlu[2];
  inform = 0;
  nrank1 = nrank + 1;
  resid = kZero;

  for (k = nrank1; k <= m; ++k) {
    i = p[k - 1];
    v[i - 1] = kZero;
  }

  // Do the forward-substitution, skipping columns of U(transpose)
  // when the associated element of w(*) is negligible.
  for (k = 1; k <= nrank; ++k) {
    i = p[k - 1];
    j = q[k - 1];
    t = w[j - 1];
    if (abs(t) <= small) {
      v[i - 1] = kZero;
      continue;
    }

    l1 = locr[i - 1];
    t = t / a[l1 - 1];
    v[i - 1] = t;
    l2 = l1 + lenr[i - 1] - 1;
    l1 = l1 + 1;

    // ***** This loop could be coded specially.
    for (l = l1; l <= l2; ++l) {
      j = indr[l - 1];
      w[j - 1] = w[j - 1] - t * a[l - 1];
    }
  }

  // Compute residual for overdetermined systems.
  for (k = nrank1; k <= n; ++k) {
    j = q[k - 1];
    resid = resid + abs(w[j - 1]);
  }

  // Exit.
  if (resid > kZero) inform = 1;
  luparm[9] = inform;
  parmlu[19] = resid;
}

// Port of lusol.f90: lu6LD.
// lu6LD  assumes lu1fac has computed factors A = LU of a
// symmetric definite or quasi-definite matrix A,
// using Threshold Symmetric Pivoting (TSP),   luparm(6) = 3,
// or    Threshold Diagonal  Pivoting (TDP),   luparm(6) = 4.
// It also assumes that no updates have been performed.
// In such cases,  U = D L', where D = diag(U).
// lu6LD solves L D v = v(input)    if mode = 1,
//              L|D|v = v(input)    if mode = 2.
//
// 15 Dec 2002: First version derived from lu6sol.
// 15 Dec 2002: Current version.
void lu6LD(Index& inform, Index mode, Index m, Index n, double* __restrict v, Index lena,
           Index* __restrict luparm, double* __restrict parmlu, const double* __restrict a,
           const Index* __restrict indc, const Index* __restrict indr,
           const Index* __restrict lenc, const Index* __restrict locr) {
  (void)m;
  (void)n;

  Index ipiv = 0, j = 0, k = 0, l = 0, l1 = 0, len = 0, numL0 = 0;
  double diag = 0, small = 0, vpiv = 0;

  numL0 = luparm[19];
  small = parmlu[2];
  inform = 0;

  // Solve L D v(new) = v  or  L|D|v(new) = v, depending on mode.
  // The code for L is the same as in lu6L,
  // but when a nonzero entry of v arises, we divide by
  // the corresponding entry of D or |D|.
  l1 = lena + 1;

  for (k = 1; k <= numL0; ++k) {
    len = lenc[k - 1];
    l = l1;
    l1 = l1 - len;
    ipiv = indr[l1 - 1];
    vpiv = v[ipiv - 1];

    if (abs(vpiv) > small) {
      // ***** This loop could be coded specially.
      for (Index ldummy = 1; ldummy <= len; ++ldummy) {
        l = l - 1;
        j = indc[l - 1];
        v[j - 1] = v[j - 1] + a[l - 1] * vpiv;
      }

      // Find diag = U(ipiv,ipiv) and divide by diag or |diag|.
      l = locr[ipiv - 1];
      diag = a[l - 1];
      if (mode == 2) diag = abs(diag);
      v[ipiv - 1] = vpiv / diag;
    }
  }
}

// Port of lusol.f90: lu6chk.
// lu6chk  looks at the LU factorization  A = L*U.
// If mode = 1, lu6chk is being called by lu1fac.
// (Other modes not yet implemented.)
//
// The important input parameters are
//   luparm(6) = 1 if TRP,  keepLU = luparm(8),
//   Utol1 = parmlu(4),  Utol2 = parmlu(5),
// and the significant output parameters are
//   inform = luparm(10), nsing = luparm(11), jsing = luparm(12),
//   jumin = luparm(19), Lmax = parmlu(11), Umax = parmlu(12),
//   DUmax = parmlu(13), DUmin = parmlu(14), and w(*).
//
// In general, w(j) is set to the maximum absolute element in the j-th
// column of U.  However, if the corresponding diagonal of U is small in
// absolute terms or relative to w(j) (as judged by Utol1, Utol2), then
// w(j) is changed to - w(j).
//
// 12 Dec 2015: nslack ensures slacks are kept with w(j) > 0.
void lu6chk(Index mode, Index m, Index n, Index nslack, double* __restrict w, Index lena,
            Index* __restrict luparm, double* __restrict parmlu,
            const double* __restrict a, const Index* __restrict indc,
            const Index* __restrict indr, const Index* __restrict p,
            const Index* __restrict q, const Index* __restrict lenc,
            const Index* __restrict lenr, const Index* __restrict locc,
            const Index* __restrict locr, Index& inform) {
  (void)m;
  (void)indc;
  (void)lenc;
  (void)locc;

  bool keepLU = false, TRP = false;
  Index i = 0, j = 0, jsing = 0, jumin = 0, k = 0, l = 0, l1 = 0, l2 = 0, ldiagU = 0;
  Index lenL = 0, nrank = 0, nsing = 0;
  double aij = 0, diag = 0, DUmax = 0, DUmin = 0, Lmax = 0, Umax = 0, Utol1 = 0, Utol2 = 0;

  TRP = luparm[5] == 1;  // Threshold Rook Pivoting
  keepLU = luparm[7] != 0;
  nrank = luparm[15];
  lenL = luparm[22];
  Utol1 = parmlu[3];
  Utol2 = parmlu[4];

  inform = 0;
  Lmax = kZero;
  Umax = kZero;
  nsing = 0;
  jsing = 0;
  jumin = 0;
  DUmax = kZero;
  DUmin = 1.0e+30;

  // w(j) is already set by lu1slk.
  if (keepLU) {
    // --------------------------------------------------------------
    // Find  Lmax.
    // --------------------------------------------------------------
    for (l = lena + 1 - lenL; l <= lena; ++l) {
      Lmax = max(Lmax, abs(a[l - 1]));
    }

    // --------------------------------------------------------------
    // Find Umax and set w(j) = maximum element in j-th column of U.
    // --------------------------------------------------------------
    for (k = nslack + 1; k <= nrank; ++k) {  // 12 Dec 2015: Allow for nslack.
      i = p[k - 1];
      l1 = locr[i - 1];
      l2 = l1 + lenr[i - 1] - 1;

      for (l = l1; l <= l2; ++l) {
        j = indr[l - 1];
        aij = abs(a[l - 1]);
        w[j - 1] = max(w[j - 1], aij);
        Umax = max(Umax, aij);
      }
    }

    parmlu[10] = Lmax;
    parmlu[11] = Umax;

    // --------------------------------------------------------------
    // Find DUmax and DUmin, the extreme diagonals of U.
    // --------------------------------------------------------------
    for (k = nslack + 1; k <= nrank; ++k) {  // 12 Dec 2015: Allow for nslack.
      j = q[k - 1];
      i = p[k - 1];
      l1 = locr[i - 1];
      diag = abs(a[l1 - 1]);
      DUmax = max(DUmax, diag);
      if (DUmin > diag) {
        DUmin = diag;
        jumin = j;
      }
    }
  } else {
    // --------------------------------------------------------------
    // keepLU = 0.
    // Only diag(U) is stored.  Set w(*) accordingly.
    // Find DUmax and DUmin, the extreme diagonals of U.
    // --------------------------------------------------------------
    ldiagU = lena - n;

    for (k = nslack + 1; k <= nrank; ++k) {  // 12 Dec 2015: Allow for nslack.
      j = q[k - 1];
      diag = abs(a[ldiagU + j - 1]);  // are in natural order
      w[j - 1] = diag;
      DUmax = max(DUmax, diag);
      if (DUmin > diag) {
        DUmin = diag;
        jumin = j;
      }
    }
  }

  // --------------------------------------------------------------
  // Negate w(j) if the corresponding diagonal of U is
  // too small in absolute terms or relative to the other elements
  // in the same column of  U.
  //
  // 23 Apr 2004: TRP ensures that diags are NOT small relative to
  //              other elements in their own column.
  //              Much better, we can compare all diags to DUmax.
  // 13 Nov 2015: This causes slacks to replace slacks when DUmax
  //              is big.  It seems better to leave Utol1 alone.
  // 12 Dec 2015: Allow for nslack.
  //              DUmax now excludes slack rows, so we can
  //              reset Utol1 again for TRP.
  // --------------------------------------------------------------
  if (mode == 1 && TRP) {
    Utol1 = max(Utol1, Utol2 * DUmax);
  }

  if (keepLU) {
    for (k = nslack + 1; k <= n; ++k) {  // 12 Dec 2015: Allow for nslack.
      j = q[k - 1];
      if (k > nrank) {
        diag = kZero;
      } else {
        i = p[k - 1];
        l1 = locr[i - 1];
        diag = abs(a[l1 - 1]);
      }

      if (diag <= Utol1 || diag <= Utol2 * w[j - 1]) {
        nsing = nsing + 1;
        jsing = j;
        w[j - 1] = -w[j - 1];
      }
    }
  } else {  // keepLU = 0
    for (k = nslack + 1; k <= n; ++k) {  // 12 Dec 2015: Allow for nslack.
      j = q[k - 1];
      diag = w[j - 1];
      if (diag <= Utol1) {
        nsing = nsing + 1;
        jsing = j;
        w[j - 1] = -w[j - 1];
      }
    }
  }

  // -----------------------------------------------------------------
  // Set output parameters.
  // -----------------------------------------------------------------
  if (jumin == 0) DUmin = kZero;
  luparm[10] = nsing;
  luparm[11] = jsing;
  luparm[18] = jumin;
  parmlu[12] = DUmax;
  parmlu[13] = DUmin;

  if (nsing > 0) {  // The matrix has been judged singular.
    inform = 1;
  }

  // Exit.
  luparm[9] = inform;
}

}  // namespace detail
}  // namespace lusol
