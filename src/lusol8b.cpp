// SPDX-License-Identifier: MIT OR BSD-3-Clause
// Copyright (c) 2016 Systems Optimization Laboratory (LUSOL)
// Copyright (c) 2026 Grant Hecht (C++ port)
//
// Port of lusol8b.f: lu8adc, lu8adr, lu8dlc, lu8dlr, lu8mod, lu8rpr.
// These routines call lu7asv and lu7bak (lusol7b.cpp). All printing of
// the reference is dropped.
#include "lusol_internal.hpp"

#include <algorithm>
#include <cmath>

namespace lusol::detail {

using detail::kOne;
using detail::kZero;
using std::abs;

// Port of lusol8b.f: lu8adc.
// lu8adc  updates the LU factorization  A = L*U  when the vector
// a(new)  is added to become the last column of  A  (column n-1).
// The dimension of  A  is assumed to increase from  n-1  to  n
// (not from  n  to  n+1).
//
// If  mode = 1,  v[*]  must contain  a(new).
// If  mode = 2,  v[*]  must satisfy  L*v = a(new).
// On exit,  L*v = a(new)  in both cases.
//
// The array  w[*]  is not used or altered.
//
// On entry, all elements of  locc  are assumed to be -1 (unmarked).
// On a successful exit (inform ne 7), this will again be true.
//
// On exit:
// inform =  0  if the rank of U stayed the same.
// inform =  1  if the rank of U increased by 1.
// inform =  7  if the update was not completed (lack of storage).
// (lu8rpc's other codes, -1 and 2, are passed through unchanged.)
//
// -- Feb 1985: Last  F66 version.
// 12 May 1988: First F77 version.  Now uses lu8rpc.
template <bool kGrow>
void lu8adc_t(Index mode, Index m, Index n, double* __restrict v_, double* __restrict w, Index lena,
              Index* __restrict luparm, double* __restrict parmlu, double* __restrict a,
              Index* __restrict indc, Index* __restrict indr, Index* __restrict p,
              Index* __restrict q, Index* __restrict lenc, Index* __restrict lenr,
              Index* __restrict locc, Index* __restrict locr, Index& inform, double& diag,
              double& vnorm, Growth* g) {
  Index lprint = 0;

  lprint = luparm[1];

  // Set  locc[n-1]  in case the user forgot.
  // Then let lu8rpc do the job (but stop it from printing messages).
  locc[n - 1] = -1;
  q[n - 1] = n - 1;
  luparm[1] = -1;

  lu8rpc_t<kGrow>(0, mode, m, n, n - 1, v_, w, lena, luparm, parmlu, a, indc, indr, p, q, lenc,
                  lenr, locc, locr, inform, diag, vnorm, g);

  // (The reference prints a warning if the rank did not increase, or an
  // error message if inform = 7.)

  luparm[1] = lprint;
}

// Port of lusol8b.f: lu8adr.
// lu8adr  updates the LU factorization  A = L*U  when the vector
// w[*]  is added to become the last row of  A  (row m-1).
// The dimension of  A  is assumed to increase from  m-1  to  m
// (not from  m  to  m+1).
//
// w[*]  is not altered.
//
// On entry, all elements of  locc  are assumed to be -1 (unmarked).
// On a successful exit (inform ne 7), this will again be true.
//
// On exit:
// inform =  0  if the rank of U stayed the same.
// inform =  1  if the rank of U increased by 1.
// inform =  7  if the update was not completed (lack of storage).
//
// -- Feb 1985: Last  F66 version.
// 17 May 1988: First F77 version.
template <bool kGrow>
void lu8adr_t(Index m, Index n, double* __restrict w, Index lena, Index* __restrict luparm,
              double* __restrict parmlu, double* __restrict a, Index* __restrict indc,
              Index* __restrict indr, Index* __restrict ip, Index* __restrict iq,
              Index* __restrict lenc, Index* __restrict lenr, Index* __restrict locc,
              Index* __restrict locr, Index& inform, double& diag, Growth* g) {
  (void)lenc;

  Index ilast = 0, j = 0, k = 0, kfirst = -1, lenl = 0, lenu = 0, lenw = 0, lrow = 0;
  Index minfre = 0, nfree = 0, nrank = 0, nrank1 = 0;
  double small = 0;
  bool nonfinite = false;  // (not in the reference: see inform 12)

  nrank = luparm[15];
  lenl = luparm[22];
  lenu = luparm[23];
  lrow = luparm[24];
  small = parmlu[2];
  diag = kZero;
  nrank1 = nrank;  // first position beyond the rank

  // Compress row file if necessary.
  minfre = n;
  nfree = lena - lenl - (lrow + 1);
  if (nfree >= minfre) goto L100;
  // lusol8b.f calls lu1rec with the old 9-argument list (no ilast);
  // the call is made here with the current lu1rec argument list and
  // ilast is discarded.
  {
    Index delta = 0;
    if (!grow_before_compression<kGrow>(g, kGrowLu8adr, lena - lenl, minfre, m, lenr, a, indc,
                                         indr, lena, delta))
      goto L970;
  }
  detail::lu1rec(m, true, luparm, lrow, ilast, lena, a, indr, lenr, locr);
  nfree = lena - lenl - (lrow + 1);
  if (nfree < minfre) {
    if (!grow_storage<kGrow>(g, kGrowLu8adr, lena - lenl, minfre - nfree, a, indc, indr, lena))
      goto L970;
  }

  // Pack the nonzeros of  w  at the end of the row file.
  // Go backwards in order to set  kfirst.
L100:
  locr[m - 1] = lrow + 1;
  ip[m - 1] = m - 1;
  lenr[m - 1] = 0;

  for (k = n - 1; k >= 0; --k) {
    j = iq[k];
    if (abs(w[j]) <= small) continue;  // go to 120
    if (!is_finite(w[j])) nonfinite = true;
    kfirst = k;
    lrow = lrow + 1;
    a[lrow] = w[j];
    indr[lrow] = j;
  }

  lenw = lrow + 1 - locr[m - 1];
  lenu = lenu + lenw;
  lenr[m - 1] = lenw;

  // ------------------------------------------------------------------
  // Triangularize the new row.
  // ------------------------------------------------------------------
  if (lenw > 0) {
    // Swap the new row into position nrank1.
    ip[m - 1] = ip[nrank1];
    ip[nrank1] = m - 1;

    // Perform a forward sweep to eliminate subdiagonal elements.
    if (kfirst <= nrank1) {
      detail::lu7for<kGrow>(m, n, kfirst, nrank1, lena, luparm, parmlu, lenl, lenu, lrow, a, indc,
                            indr, ip, iq, lenr, locc, locr, inform, diag, nonfinite, g);
      reload_storage<kGrow>(g, a, indc, indr, lena);
      if (inform == 7) goto L970;
    }

    // See if the rank increases.
    if (nrank < n) {
      nrank = nrank1 + 1;
      detail::lu7rnk(m, n, -1, lena, parmlu, lenl, lenu, lrow, nrank, a, indc, indr, ip, iq,
                     lenr, locc, locr, inform, diag);
    }
  }

  // ------------------------------------------------------------------
  // Set inform for normal exit.
  // ------------------------------------------------------------------
  if (nrank != nrank1 + 1) {
    inform = 0;
    // (The reference prints a warning here if nrank = m - 1.)
  } else {
    inform = 1;
  }
  goto L990;

  // Not enough storage.
L970:
  inform = 7;

  // Exit.
L990:
  if (nonfinite) inform = 12;
  luparm[9] = inform;
  luparm[14] = luparm[14] + 1;
  luparm[15] = nrank;
  luparm[22] = lenl;
  luparm[23] = lenu;
  luparm[24] = lrow;
}

// Port of lusol8b.f: lu8dlc.
// lu8dlc  updates the LU factorization  A = L*U  when column  jdel
// is deleted.  The dimension of  A  decreases from  n  to  n-1.
// The column permutation  iq[*]  and the column indices in  U
// are altered accordingly.
//
// NOTE:  The calling program must change  n  to  n-1.
//
// In some cases it may be more efficient to use  lu8rpc  to
// replace column  jdel  by zero, leaving it in the current position.
//
// On entry, all elements of  locc  are assumed to be -1 (unmarked).
// On a successful exit (inform ne 7), this will again be true.
//
// On exit:
// inform = -1  if the rank of U decreased by 1.
// inform =  0  if the rank of U stayed the same.
// inform =  7  if the update was not completed (lack of storage).
// inform =  8  if jdel is not between 0 and n-1.
//
// -- Feb 1985: Last  F66 version.
// 17 May 1988: First F77 version.
template <bool kGrow>
void lu8dlc_t(Index m, Index n, Index jdel, Index lena, Index* __restrict luparm,
              double* __restrict parmlu, double* __restrict a, Index* __restrict indc,
              Index* __restrict indr, Index* __restrict ip, Index* __restrict iq,
              Index* __restrict lenc, Index* __restrict lenr, Index* __restrict locc,
              Index* __restrict locr, Index& inform, Growth* g) {
  (void)lenc;

  Index i = 0, j = 0, k = 0, kdel = 0, l = 0, lenl = 0, lenu = 0, lr1 = 0, lr2 = 0;
  Index lrow = 0, n1 = 0, nrank = 0;
  double diag = 0;
  bool nonfinite = false;  // (not in the reference: see inform 12)

  nrank = luparm[15];
  lenl = luparm[22];
  lenu = luparm[23];
  lrow = luparm[24];
  n1 = n - 1;
  if (jdel < 0) goto L980;
  if (jdel >= n) goto L980;

  // Remove column jdel from U, and set kdel so that iq[kdel] = jdel.
  detail::lu7zap(m, n, jdel, kdel, lena, lenu, lrow, nrank, a, indr, ip, iq, lenr, locr);

  // Renumber columns of  U  that are to the right of column  jdel.
  // In effect, those columns are shifted one place to the left.
  if (jdel < n - 1) {
    for (k = 0; k < nrank; ++k) {
      i = ip[k];
      lr1 = locr[i];
      lr2 = lr1 + lenr[i] - 1;

      for (l = lr1; l <= lr2; ++l) {
        j = indr[l];
        if (j > jdel) indr[l] = j - 1;
      }
    }

    for (k = 0; k < n; ++k) {
      j = iq[k];
      if (j > jdel) iq[k] = j - 1;
    }
  }

  // Perform cyclic permutations to move column kdel to the end
  // and the corresponding row to position nrank-1.
  // Then eliminate the resulting row spike.
  detail::lu7cyc(kdel, nrank - 1, ip);
  detail::lu7cyc(kdel, n - 1, iq);

  // U has no rows: there is no spike to eliminate and the rank stays 0.
  // (lusol8b.f calls lu7for and lu7rnk here, which read ip(0) and set
  // nrank = -1.)
  if (nrank == 0) {
    inform = 0;
    goto L990;
  }

  detail::lu7for<kGrow>(m, n1, kdel, nrank - 1, lena, luparm, parmlu, lenl, lenu, lrow, a, indc,
                        indr, ip, iq, lenr, locc, locr, inform, diag, nonfinite, g);
  reload_storage<kGrow>(g, a, indc, indr, lena);
  if (inform == 7) goto L970;

  // See if the rank decreased.
  detail::lu7rnk(m, n1, -1, lena, parmlu, lenl, lenu, lrow, nrank, a, indc, indr, ip, iq,
                 lenr, locc, locr, inform, diag);
  goto L990;

  // Not enough storage.
L970:
  inform = 7;
  goto L990;

  // jdel  is out of range.
L980:
  inform = 8;

  // Exit.
L990:
  if (nonfinite) inform = 12;
  luparm[9] = inform;
  luparm[14] = luparm[14] + 1;
  luparm[15] = nrank;
  luparm[22] = lenl;
  luparm[23] = lenu;
  luparm[24] = lrow;
}

// Port of lusol8b.f: lu8dlr.
// lu8dlr  updates the LU factorization  A = L*U  when row  idel
// (the vector  w) is deleted from  A. The update is implemented as
// the rank-one modification
//
//       A(new)  =  A  -  e(idel) * w',
//
// followed by a renumbering that makes row  idel  the last row of  A
// and shifts rows  idel + 1,  idel + 2,  ...,  m - 1  one place up.
// Thus, row  idel  is replaced by the zero vector (rather than being
// deleted), and is then cyclically permuted to the bottom of  A.
// The dimensions of  A  do not alter, but  A  and  U  may become
// singular.
//
// If  mode = 1,  the old row is assumed to be unknown.  It will be
//                computed from the LU factors of  A.
// If  mode = 2,  w[*]  must contain the old row.
//
// v[*]  is a work array of length  m.
//
// On entry, all elements of  locc  are assumed to be -1 (unmarked).
// On a successful exit (inform = 0), this will again be true.
//
// Note --- significant overhead is involved in permuting row  idel
// to the bottom.  In some cases it may be better to use  lu8rpr  to
// replace row  idel  by zero, leaving it in the current position.
// The growth of nonzeros in  L  and  U  is identical, but less
// housekeeping is required than with  lu8dlr.
//
// On exit:
// inform = -1  if the rank of U decreased by 1.
// inform =  0  if the rank of U stayed the same.
// inform =  1  if the rank of U increased by 1.
// inform =  7  if the update was not completed (lack of storage).
// inform =  8  if idel is not between 0 and m-1.
//
// -- Feb 1985: Last  F66 version.
// 18 May 1988: First F77 version.
template <bool kGrow>
void lu8dlr_t(Index mode, Index m, Index n, Index idel, double* __restrict v, double* __restrict w_,
              Index lena, Index* __restrict luparm, double* __restrict parmlu, double* __restrict a,
              Index* __restrict indc, Index* __restrict indr, Index* __restrict ip,
              Index* __restrict q, Index* __restrict lenc, Index* __restrict lenr,
              Index* __restrict locc, Index* __restrict locr, Index& inform, Growth* g) {
  Index i = 0, k = 0, l = 0, l1 = 0, lenl = 0, lprint = 0;
  double beta = 0;

  lprint = luparm[1];
  if (idel < 0) goto L980;
  if (idel >= m) goto L980;

  if (mode == 1) {
    // Compute row idel as the vector w = A(transpose) * e(idel).
    for (i = 0; i < m; ++i) {
      v[i] = kZero;
    }
    v[idel] = kOne;
    raw::lu6mul(6, m, n, v, w_, lena, luparm, parmlu, a, indc, indr, ip, q, lenc, lenr,
           locc, locr);
  }

  // Set up the required vectors and do the rank-one mod
  // (but don't let lu8mod print anything).
  for (i = 0; i < m; ++i) {
    v[i] = kZero;
  }

  v[idel] = kOne;
  beta = -kOne;
  luparm[1] = -1;

  lu8mod_t<kGrow>(1, m, n, beta, v, w_, lena, luparm, parmlu, a, indc, indr, ip, q, lenc, lenr,
                  locc, locr, inform, g);
  reload_storage<kGrow>(g, a, indc, indr, lena);
  if (inform == 7) goto L970;

  // ------------------------------------------------------------------
  // Permute the deleted row to the bottom.
  // ------------------------------------------------------------------
  if (idel < m - 1) {
    detail::lu7cyc(idel, m - 1, lenr);
    detail::lu7cyc(idel, m - 1, locr);

    for (k = 0; k < m; ++k) {
      i = ip[k];
      if (i < idel) continue;  // go to 320
      ip[k] = i - 1;
      if (i == idel) ip[k] = m - 1;
    }

    lenl = luparm[22];
    l1 = lena - lenl;  // first position of the L file

    for (l = l1; l < lena; ++l) {
      i = indc[l];
      if (i < idel) goto L350;
      indc[l] = i - 1;
      if (i == idel) indc[l] = m - 1;

    L350:
      i = indr[l];
      if (i < idel) continue;  // go to 400
      indr[l] = i - 1;
      if (i == idel) indr[l] = m - 1;
    }
  }

  goto L990;

  // Not enough storage.
L970:
  inform = 7;
  goto L990;

  // idel  is out of range.
L980:
  inform = 8;

  // Exit.
L990:
  luparm[1] = lprint;
  luparm[9] = inform;
}

// Port of lusol8b.f: lu8mod.
// lu8mod  updates the LU factorization  A = L*U  when the
// m by n matrix  A  is subjected to a rank-one modification
// to become
//                A  +  beta * v * w(transpose)
// for the given scalar  beta  and vectors  v, w.
//
// If mode = 1, v[*] must contain the vector  v.
//              On exit, v[*] will contain  y  satisfying  L*y = v.
//
// If MODE = 2, v[*] must already contain   y  satisfying  L*y = v.
//
// In both cases, w[*] is unaltered.
//
// On entry, the elements of  locc  are assumed to be -1 (unmarked).
// On a successful exit (inform ne 7), this will again be true.
//
// On exit:
// inform = -1  if the rank of U decreased by 1.
// inform =  0  if the rank of U stayed the same.
// inform =  1  if the rank of U increased by 1.
// inform =  7  if the update was not completed (lack of storage).
//
// -- Mar 1985: Last  F66 version.
// 18 May 1988: First F77 version.
template <bool kGrow>
void lu8mod_t(Index mode, Index m, Index n, double beta, double* __restrict v, double* __restrict w,
              Index lena, Index* __restrict luparm, double* __restrict parmlu, double* __restrict a,
              Index* __restrict indc, Index* __restrict indr, Index* __restrict ip,
              Index* __restrict iq, Index* __restrict lenc, Index* __restrict lenr,
              Index* __restrict locc, Index* __restrict locr, Index& inform, Growth* g) {
  bool singlr = false;
  Index i = 0, ilast = 0, iv = 0, iw = 0, j = 0, j1 = 0, jelm = 0, jsing = 0, jw = 0, k = 0;
  Index kfirst = -1, klast = -1, l1 = 0, lenl = 0, lenu = 0, lenw = 0, lfree = 0, lrow = 0;
  Index lw = 0, lw1 = 0, lw2 = 0, marker = 0, minfre = 0, nfree = 0, nrank = 0, nrank0 = 0;
  // jrep is never assigned in lusol8b.f's lu8mod (it is read below in
  // the singularity test, copied from lu8rpc). In the 1-based port it
  // was 0, like every local, i.e. no column; here it is -1 (no column),
  // so the test "the row's first entry is column jrep" never holds.
  Index jrep = -1;
  double cv = 0, diag = 0, small = 0, utol1 = 0, wmult = 0;
  bool nonfinite = false;  // (not in the reference: see inform 12)

  nrank = luparm[15];
  lenl = luparm[22];
  lenu = luparm[23];
  lrow = luparm[24];
  small = parmlu[2];
  utol1 = parmlu[3];
  nrank0 = nrank;

  // If necessary, solve  L*v(new) = v.
  // (lu6sol with mode 1 is lu6L.)
  if (mode == 1) {
    detail::lu6L(inform, m, n, v, lena, luparm, parmlu, a, indc, indr, lenc);
  }

  // ------------------------------------------------------------------
  // Find the first nonzero in  w  (in pivotal column order).
  // ------------------------------------------------------------------
  // (Not in the reference: a NaN, which the test skips, is noted.)
  for (k = 0; k < n; ++k) {
    kfirst = k;
    j = iq[k];
    if (abs(w[j]) > small) goto L120;
    if (std::isnan(w[j])) nonfinite = true;
  }
  goto L900;

  // ------------------------------------------------------------------
  // Eliminate any nonzeros in  v  below the trapezoid.
  // ------------------------------------------------------------------
L120:
  if (nrank < m) {
    jelm = -1;

    detail::lu7elm<kGrow>(m, n, jelm, v, lena, luparm, parmlu, lenl, lenu, lrow, nrank, a, indc,
                          indr, ip, iq, lenr, locc, locr, inform, diag, nonfinite, g);
    reload_storage<kGrow>(g, a, indc, indr, lena);
    if (inform == 7) goto L970;

    if (inform == 1) nrank = nrank + 1;
  }

  // ------------------------------------------------------------------
  // Find the last nonzero in  v  (in pivotal row order).
  // ------------------------------------------------------------------
  // (Not in the reference: a NaN, which the test skips, is noted.)
  for (k = nrank - 1; k >= 0; --k) {
    klast = k;
    i = ip[k];
    if (abs(v[i]) > small) goto L220;
    if (std::isnan(v[i])) nonfinite = true;
  }
  goto L900;

  // ------------------------------------------------------------------
  // Perform a backward sweep of eliminations to reduce part of  v
  // to a multiple of the unit vector  e(iw),  where  iw = ip[klast].
  // Elements  ip[kfirst+1],  ip[kfirst+2],  ...,  ip[klast]  of  v
  // are involved.
  // L, U  and  ip  are updated accordingly.
  // U  will then be trapezoidal except for row  iw = ip[klast].
  // ------------------------------------------------------------------
L220:
  if (kfirst + 1 < klast) {
    detail::lu7bak<kGrow>(m, n, kfirst, klast, v, lena, luparm, parmlu, lenl, lenu, lrow, a, indc,
                          indr, ip, iq, lenr, locc, locr, inform, nonfinite, g);
    reload_storage<kGrow>(g, a, indc, indr, lena);
    if (inform != 0) goto L970;
  }

  // ------------------------------------------------------------------
  // Pack the nonzeros of  w  in pivotal order in front of  L.
  // (We will treat the packed  w  much like a normal row of  U.)
  // Set markers on  w  and initialize the corresponding
  // elements of  indc[*],  which are later used by  lu7asv.
  // ------------------------------------------------------------------
  lfree = lena - lenl - 1;  // last free position before the L file
  minfre = n - kfirst;       // n + 1 - (kfirst + 1): columns kfirst .. n-1, plus one
  nfree = lfree - lrow;
  if (nfree >= minfre) goto L310;
  // lusol8b.f calls lu1rec with the old 9-argument list (no ilast);
  // the call is made here with the current lu1rec argument list and
  // ilast is discarded.
  {
    Index delta = 0;
    if (!grow_before_compression<kGrow>(g, kGrowLu8modW, lfree + 1, minfre, m, lenr, a, indc,
                                         indr, lena, delta))
      goto L970;
    lfree += delta;
  }
  detail::lu1rec(m, true, luparm, lrow, ilast, lena, a, indr, lenr, locr);
  nfree = lfree - lrow;
  if (nfree < minfre) {
    const Index old_lena = lena;
    if (!grow_storage<kGrow>(g, kGrowLu8modW, lfree + 1, minfre - nfree, a, indc, indr, lena))
      goto L970;
    lfree += lena - old_lena;
  }

L310:
  lw = lfree + 1;

  for (k = n - 1; k >= kfirst; --k) {
    j = iq[k];
    if (abs(w[j]) <= small) continue;  // go to 320
    lw = lw - 1;
    a[lw] = w[j];
    indr[lw] = j;
    indc[lw] = -1;  // not a marker (markers are positions k >= 0, or m)
    locc[j] = lw;
  }

  lw1 = lw;
  lw2 = lfree;
  lenw = lw2 + 1 - lw1;
  lfree = lfree - lenw;

  // ------------------------------------------------------------------
  // Add multiples of  w  to the rows of  U  in positions 0 .. kfirst.
  // (This does not alter the trapezoidal form of  U.)
  // ------------------------------------------------------------------
  for (k = 0; k < std::min(kfirst + 1, nrank); ++k) {
    iv = ip[k];
    cv = v[iv];
    if (abs(cv) <= small) continue;  // go to 450

    // ===============================================================
    // Compress storage if necessary, so there will be room if
    // row  iv  has to be moved to the end.
    // ===============================================================
    minfre = n;
    nfree = lfree - lrow;
    if (nfree >= minfre) goto L420;
    // (Old 9-argument lu1rec call in lusol8b.f; see above.)
    {
      Index delta = 0;
      if (!grow_before_compression<kGrow>(g, kGrowLu8modRow, lw1, minfre, m, lenr, a, indc, indr,
                                           lena, delta))
        goto L970;
      if (delta > 0) {
        lw1 += delta;
        lw2 += delta;
        lfree += delta;
        for (lw = lw1; lw <= lw2; ++lw) locc[indr[lw]] = lw;
      }
    }
    detail::lu1rec(m, true, luparm, lrow, ilast, lena, a, indr, lenr, locr);
    nfree = lfree - lrow;
    if (nfree < minfre) {
      // Grow: w (packed at lw1..lw2) and the L file move to the end; so do
      // the markers locc[j] on w.
      const Index old_lena = lena;
      if (!grow_storage<kGrow>(g, kGrowLu8modRow, lw1, minfre - nfree, a, indc, indr, lena))
        goto L970;
      const Index delta = lena - old_lena;
      lw1 += delta;
      lw2 += delta;
      lfree += delta;
      for (lw = lw1; lw <= lw2; ++lw) locc[indr[lw]] = lw;
    }

    // ===============================================================
    // Set  v  =  v  +  wmult * w.
    // ===============================================================
  L420:
    wmult = beta * cv;
    detail::lu7asv(m, n, iv, lenw, lw1, lw2, k, wmult, lena, luparm, parmlu, lenu, lrow, a,
                   indc, indr, lenr, locc, locr, nonfinite);
  }

  // ------------------------------------------------------------------
  // Add a multiple of  w  to row  iw  of  U.
  // ------------------------------------------------------------------
  if (kfirst < klast) {
    minfre = n;
    nfree = lfree - lrow;
    if (nfree >= minfre) goto L500;
    // (Old 9-argument lu1rec call in lusol8b.f; see above.)
    {
      Index delta = 0;
      if (!grow_before_compression<kGrow>(g, kGrowLu8modIw, lw1, minfre, m, lenr, a, indc, indr,
                                           lena, delta))
        goto L970;
      if (delta > 0) {
        lw1 += delta;
        lw2 += delta;
        lfree += delta;
        for (lw = lw1; lw <= lw2; ++lw) locc[indr[lw]] = lw;
      }
    }
    detail::lu1rec(m, true, luparm, lrow, ilast, lena, a, indr, lenr, locr);
    nfree = lfree - lrow;
    if (nfree < minfre) {
      const Index old_lena = lena;
      if (!grow_storage<kGrow>(g, kGrowLu8modIw, lw1, minfre - nfree, a, indc, indr, lena))
        goto L970;
      const Index delta = lena - old_lena;
      lw1 += delta;
      lw2 += delta;
      lfree += delta;
      for (lw = lw1; lw <= lw2; ++lw) locc[indr[lw]] = lw;
    }

  L500:
    iw = ip[klast];
    marker = m;  // no position k < m
    wmult = beta * v[iw];
    detail::lu7asv(m, n, iw, lenw, lw1, lw2, marker, wmult, lena, luparm, parmlu, lenu, lrow,
                   a, indc, indr, lenr, locc, locr, nonfinite);
  }

  // ------------------------------------------------------------------
  // Cancel the markers on  w.
  // ------------------------------------------------------------------
  for (lw = lw1; lw <= lw2; ++lw) {
    jw = indr[lw];
    locc[jw] = -1;
  }

  // ------------------------------------------------------------------
  // Apply a forward sweep to eliminate the nonzeros in row  iw.
  // ------------------------------------------------------------------
  if (kfirst > klast) {
    if (klast < nrank - 1) goto L900;
  } else {
    detail::lu7for<kGrow>(m, n, kfirst, klast, lena, luparm, parmlu, lenl, lenu, lrow, a, indc,
                          indr, ip, iq, lenr, locc, locr, inform, diag, nonfinite, g);
    reload_storage<kGrow>(g, a, indc, indr, lena);
    if (inform == 7) goto L970;
  }

  // ------------------------------------------------------------------
  // Test for singularity in column klast (if klast < nrank).
  // The code is similar to part of lu8rpc with klast in place of krep.
  // ------------------------------------------------------------------
  if (klast < nrank) {
    diag = kZero;
    iw = ip[klast];
    singlr = lenr[iw] == 0;

    if (!singlr) {
      l1 = locr[iw];
      j1 = indr[l1];
      singlr = j1 != jrep;

      if (!singlr) {
        diag = a[l1];
        singlr = abs(diag) <= utol1;
      }
    }

    if (singlr && klast < nrank - 1) {
      // Perform cyclic permutations to move column klast
      // to the end and the corresponding row to position nrank-1.
      // Then eliminate the resulting row spike.
      detail::lu7cyc(klast, nrank - 1, ip);
      detail::lu7cyc(klast, n - 1, iq);

      detail::lu7for<kGrow>(m, n, klast, nrank - 1, lena, luparm, parmlu, lenl, lenu, lrow, a, indc,
                            indr, ip, iq, lenr, locc, locr, inform, diag, nonfinite, g);
      reload_storage<kGrow>(g, a, indc, indr, lena);
      if (inform == 7) goto L970;
    }

    // Find the best column to be in position nrank-1.
    // If nothing satisfactory exists, nrank will be decreased.
    jsing = -1;
    detail::lu7rnk(m, n, jsing, lena, parmlu, lenl, lenu, lrow, nrank, a, indc, indr, ip, iq,
                   lenr, locc, locr, inform, diag);
  }

  // ------------------------------------------------------------------
  // Set inform for exit.
  // ------------------------------------------------------------------
L900:
  if (nrank == nrank0) {
    inform = 0;
  } else if (nrank < nrank0) {
    inform = -1;
  } else {
    inform = 1;
  }
  goto L990;

  // Not enough storage.
L970:
  inform = 7;

  // Exit.
L990:
  if (nonfinite) inform = 12;
  luparm[9] = inform;
  luparm[14] = luparm[14] + 1;
  luparm[15] = nrank;
  luparm[22] = lenl;
  luparm[23] = lenu;
  luparm[24] = lrow;
}

// Port of lusol8b.f: lu8rpr.
// lu8rpr  updates the LU factorization  A = L*U  when row  irep
// (a vector  w(old)) is replaced by some vector  w(new).
// The update is implemented as the rank-one modification
//
//       A(new)  =  A  -  e(irep) * ( w(old) - w(new) )'
//
// with variations determined by  mode1  and  mode2  as follows.
//
// mode1
// -----
//   0     w(old)  is assumed to be zero.
//         w[*]    need not be set on entry, but will be altered.
//
//   1     w(old)  is assumed to be unknown.  it will be computed
//                 from the LU factors of  A.
//         w[*]    need not be set on entry, but will be altered.
//
//   2     w[*]    must contain  w(old).
//                 On exit, it will contain  w(old) - w(new).
//
//   3     w[*]    must contain  w(old) - w(new).  It is not altered.
//                 wnew[*] is not used.
//
//   4     w[*]    must contain  w(new) - w(old).  It is not altered.
//                 wnew[*] is not used.
//
// If  mode1 = 3 or 4,  mode2  is not used.  It may be set to 0 or 1.
// Otherwise,  mode2  is used as follows.
//
// mode2
// -----
//   0     w(new)  is assumed to be zero.   wnew[*]  is not used.
//
//   1     wnew[*] must contain the new row.
//
// v[*]    is a work array of length  m.
// On entry, all elements of  locc  are assumed to be -1 (unmarked).
// On a successful exit (inform ne 7), this will again be true.
//
// On exit:
// inform = -1  if the rank of U decreased by 1.
// inform =  0  if the rank of U stayed the same.
// inform =  1  if the rank of U increased by 1.
// inform =  7  if the update was not completed (lack of storage).
// inform =  8  if irep is not between 0 and m-1.
//
// -- Mar 1985: Last  F66 version.
// 18 May 1988: First F77 version.
template <bool kGrow>
void lu8rpr_t(Index mode1, Index mode2, Index m, Index n, Index irep, double* __restrict v,
              double* __restrict w, double* __restrict wnew, Index lena, Index* __restrict luparm,
              double* __restrict parmlu, double* __restrict a, Index* __restrict indc,
              Index* __restrict indr, Index* __restrict p, Index* __restrict q,
              Index* __restrict lenc, Index* __restrict lenr, Index* __restrict locc,
              Index* __restrict locr, Index& inform, Growth* g) {
  Index i = 0, j = 0, lprint = 0;
  double beta = 0;

  lprint = luparm[1];
  if (irep < 0) goto L980;
  if (irep >= m) goto L980;

  if (mode1 == 0) {
    // The old row  irep  is zero.
    for (j = 0; j < n; ++j) {
      w[j] = kZero;
    }
  } else if (mode1 == 1) {
    // Compute row irep as the vector  w  =  A(transpose) * e(irep).
    for (i = 0; i < m; ++i) {
      v[i] = kZero;
    }
    v[irep] = kOne;
    raw::lu6mul(6, m, n, v, w, lena, luparm, parmlu, a, indc, indr, p, q, lenc, lenr,
           locc, locr);
  }

  if (mode1 <= 2) {
    // Compute the difference except if  wnew = 0.
    if (mode2 > 0) {
      for (j = 0; j < n; ++j) {
        w[j] = w[j] - wnew[j];
      }
    }
  }

  // ------------------------------------------------------------------
  // Set  v = a unit vector  and do the rank-one modification
  // (but don't let lu8mod print anything).
  // ------------------------------------------------------------------
  for (i = 0; i < m; ++i) {
    v[i] = kZero;
  }

  v[irep] = kOne;
  beta = -kOne;
  if (mode1 == 4) beta = kOne;
  luparm[1] = -1;

  lu8mod_t<kGrow>(1, m, n, beta, v, w, lena, luparm, parmlu, a, indc, indr, p, q, lenc, lenr, locc,
                  locr, inform, g);
  reload_storage<kGrow>(g, a, indc, indr, lena);
  if (inform == 7) goto L970;
  goto L990;

  // Not enough storage.
L970:
  inform = 7;
  goto L990;

  // irep  is out of range.
L980:
  inform = 8;

  // Exit.
L990:
  luparm[1] = lprint;
  luparm[9] = inform;
}

template void lu8adc_t<false>(Index, Index, Index, double* __restrict, double* __restrict, Index,
                              Index* __restrict, double* __restrict, double* __restrict,
                              Index* __restrict, Index* __restrict, Index* __restrict,
                              Index* __restrict, Index* __restrict, Index* __restrict,
                              Index* __restrict, Index* __restrict, Index&, double&, double&,
                              Growth*);
template void lu8adc_t<true>(Index, Index, Index, double* __restrict, double* __restrict, Index,
                             Index* __restrict, double* __restrict, double* __restrict,
                             Index* __restrict, Index* __restrict, Index* __restrict,
                             Index* __restrict, Index* __restrict, Index* __restrict,
                             Index* __restrict, Index* __restrict, Index&, double&, double&,
                             Growth*);
template void lu8adr_t<false>(Index, Index, double* __restrict, Index, Index* __restrict,
                              double* __restrict, double* __restrict, Index* __restrict,
                              Index* __restrict, Index* __restrict, Index* __restrict,
                              Index* __restrict, Index* __restrict, Index* __restrict,
                              Index* __restrict, Index&, double&, Growth*);
template void lu8adr_t<true>(Index, Index, double* __restrict, Index, Index* __restrict,
                             double* __restrict, double* __restrict, Index* __restrict,
                             Index* __restrict, Index* __restrict, Index* __restrict,
                             Index* __restrict, Index* __restrict, Index* __restrict,
                             Index* __restrict, Index&, double&, Growth*);
template void lu8dlc_t<false>(Index, Index, Index, Index, Index* __restrict, double* __restrict,
                              double* __restrict, Index* __restrict, Index* __restrict,
                              Index* __restrict, Index* __restrict, Index* __restrict,
                              Index* __restrict, Index* __restrict, Index* __restrict, Index&,
                              Growth*);
template void lu8dlc_t<true>(Index, Index, Index, Index, Index* __restrict, double* __restrict,
                             double* __restrict, Index* __restrict, Index* __restrict,
                             Index* __restrict, Index* __restrict, Index* __restrict,
                             Index* __restrict, Index* __restrict, Index* __restrict, Index&,
                             Growth*);
template void lu8dlr_t<false>(Index, Index, Index, Index, double* __restrict, double* __restrict,
                              Index, Index* __restrict, double* __restrict, double* __restrict,
                              Index* __restrict, Index* __restrict, Index* __restrict,
                              Index* __restrict, Index* __restrict, Index* __restrict,
                              Index* __restrict, Index* __restrict, Index&, Growth*);
template void lu8dlr_t<true>(Index, Index, Index, Index, double* __restrict, double* __restrict,
                             Index, Index* __restrict, double* __restrict, double* __restrict,
                             Index* __restrict, Index* __restrict, Index* __restrict,
                             Index* __restrict, Index* __restrict, Index* __restrict,
                             Index* __restrict, Index* __restrict, Index&, Growth*);
template void lu8mod_t<false>(Index, Index, Index, double, double* __restrict, double* __restrict,
                              Index, Index* __restrict, double* __restrict, double* __restrict,
                              Index* __restrict, Index* __restrict, Index* __restrict,
                              Index* __restrict, Index* __restrict, Index* __restrict,
                              Index* __restrict, Index* __restrict, Index&, Growth*);
template void lu8mod_t<true>(Index, Index, Index, double, double* __restrict, double* __restrict,
                             Index, Index* __restrict, double* __restrict, double* __restrict,
                             Index* __restrict, Index* __restrict, Index* __restrict,
                             Index* __restrict, Index* __restrict, Index* __restrict,
                             Index* __restrict, Index* __restrict, Index&, Growth*);
template void lu8rpr_t<false>(Index, Index, Index, Index, Index, double* __restrict,
                              double* __restrict, double* __restrict, Index, Index* __restrict,
                              double* __restrict, double* __restrict, Index* __restrict,
                              Index* __restrict, Index* __restrict, Index* __restrict,
                              Index* __restrict, Index* __restrict, Index* __restrict,
                              Index* __restrict, Index&, Growth*);
template void lu8rpr_t<true>(Index, Index, Index, Index, Index, double* __restrict,
                             double* __restrict, double* __restrict, Index, Index* __restrict,
                             double* __restrict, double* __restrict, Index* __restrict,
                             Index* __restrict, Index* __restrict, Index* __restrict,
                             Index* __restrict, Index* __restrict, Index* __restrict,
                             Index* __restrict, Index&, Growth*);

}  // namespace lusol::detail

namespace lusol::raw {

void lu8adc(Index mode, Index m, Index n, double* __restrict v_, double* __restrict w,
            Index lena, Index* __restrict luparm, double* __restrict parmlu,
            double* __restrict a, Index* __restrict indc, Index* __restrict indr,
            Index* __restrict p, Index* __restrict q, Index* __restrict lenc,
            Index* __restrict lenr, Index* __restrict locc, Index* __restrict locr,
            Index& inform, double& diag, double& vnorm) {
  detail::check_update_args("lu8adc", m, n, lena, luparm, parmlu, a, indc, indr, p, q,
                            lenc, lenr, locc, locr);
  detail::check_mode("lu8adc", "mode", mode, 1, 2);
  detail::check_vector("lu8adc", "v", v_, true);
  detail::lu8adc_t<false>(mode, m, n, v_, w, lena, luparm, parmlu, a, indc, indr, p, q, lenc, lenr,
                          locc, locr, inform, diag, vnorm, nullptr);
}

void lu8adr(Index m, Index n, double* __restrict w, Index lena, Index* __restrict luparm,
            double* __restrict parmlu, double* __restrict a, Index* __restrict indc,
            Index* __restrict indr, Index* __restrict ip, Index* __restrict iq,
            Index* __restrict lenc, Index* __restrict lenr, Index* __restrict locc,
            Index* __restrict locr, Index& inform, double& diag) {
  detail::check_update_args("lu8adr", m, n, lena, luparm, parmlu, a, indc, indr, ip, iq,
                            lenc, lenr, locc, locr);
  detail::check_vector("lu8adr", "w", w, true);
  detail::lu8adr_t<false>(m, n, w, lena, luparm, parmlu, a, indc, indr, ip, iq, lenc, lenr, locc,
                          locr, inform, diag, nullptr);
}

void lu8dlc(Index m, Index n, Index jdel, Index lena, Index* __restrict luparm,
            double* __restrict parmlu, double* __restrict a, Index* __restrict indc,
            Index* __restrict indr, Index* __restrict ip, Index* __restrict iq,
            Index* __restrict lenc, Index* __restrict lenr, Index* __restrict locc,
            Index* __restrict locr, Index& inform) {
  detail::check_update_args("lu8dlc", m, n, lena, luparm, parmlu, a, indc, indr, ip, iq,
                            lenc, lenr, locc, locr);
  detail::lu8dlc_t<false>(m, n, jdel, lena, luparm, parmlu, a, indc, indr, ip, iq, lenc, lenr, locc,
                          locr, inform, nullptr);
}

void lu8dlr(Index mode, Index m, Index n, Index idel, double* __restrict v,
            double* __restrict w_, Index lena, Index* __restrict luparm,
            double* __restrict parmlu, double* __restrict a, Index* __restrict indc,
            Index* __restrict indr, Index* __restrict ip, Index* __restrict q,
            Index* __restrict lenc, Index* __restrict lenr, Index* __restrict locc,
            Index* __restrict locr, Index& inform) {
  detail::check_update_args("lu8dlr", m, n, lena, luparm, parmlu, a, indc, indr, ip, q,
                            lenc, lenr, locc, locr);
  detail::check_mode("lu8dlr", "mode", mode, 1, 2);
  detail::check_vector("lu8dlr", "v", v, true);
  detail::check_vector("lu8dlr", "w", w_, true);
  detail::lu8dlr_t<false>(mode, m, n, idel, v, w_, lena, luparm, parmlu, a, indc, indr, ip, q, lenc,
                          lenr, locc, locr, inform, nullptr);
}

void lu8mod(Index mode, Index m, Index n, double beta, double* __restrict v,
            double* __restrict w, Index lena, Index* __restrict luparm,
            double* __restrict parmlu, double* __restrict a, Index* __restrict indc,
            Index* __restrict indr, Index* __restrict ip, Index* __restrict iq,
            Index* __restrict lenc, Index* __restrict lenr, Index* __restrict locc,
            Index* __restrict locr, Index& inform) {
  detail::check_update_args("lu8mod", m, n, lena, luparm, parmlu, a, indc, indr, ip, iq,
                            lenc, lenr, locc, locr);
  detail::check_mode("lu8mod", "mode", mode, 1, 2);
  detail::check_vector("lu8mod", "v", v, true);
  detail::check_vector("lu8mod", "w", w, true);
  detail::lu8mod_t<false>(mode, m, n, beta, v, w, lena, luparm, parmlu, a, indc, indr, ip, iq, lenc,
                          lenr, locc, locr, inform, nullptr);
}

void lu8rpr(Index mode1, Index mode2, Index m, Index n, Index irep, double* __restrict v,
            double* __restrict w, double* __restrict wnew, Index lena,
            Index* __restrict luparm, double* __restrict parmlu, double* __restrict a,
            Index* __restrict indc, Index* __restrict indr, Index* __restrict p,
            Index* __restrict q, Index* __restrict lenc, Index* __restrict lenr,
            Index* __restrict locc, Index* __restrict locr, Index& inform) {
  detail::check_update_args("lu8rpr", m, n, lena, luparm, parmlu, a, indc, indr, p, q,
                            lenc, lenr, locc, locr);
  detail::check_mode("lu8rpr", "mode1", mode1, 0, 4);
  if (mode1 <= 2) detail::check_mode("lu8rpr", "mode2", mode2, 0, 1);
  detail::check_vector("lu8rpr", "v", v, true);
  detail::check_vector("lu8rpr", "w", w, true);
  detail::check_vector("lu8rpr", "wnew", wnew, mode1 <= 2 && mode2 > 0);
  detail::lu8rpr_t<false>(mode1, mode2, m, n, irep, v, w, wnew, lena, luparm, parmlu, a, indc, indr,
                          p, q, lenc, lenr, locc, locr, inform, nullptr);
}

}  // namespace lusol::raw
