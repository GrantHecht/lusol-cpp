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

namespace lusol {

using detail::F1;
using detail::kOne;
using detail::kZero;
using std::abs;

// Port of lusol8b.f: lu8adc.
// lu8adc  updates the LU factorization  A = L*U  when the vector
// a(new)  is added to become the  n-th  column of  A.
// The dimension of  A  is assumed to increase from  n-1  to  n
// (not from  n  to  n+1).
//
// If  mode = 1,  v(*)  must contain  a(new).
// If  mode = 2,  v(*)  must satisfy  L*v = a(new).
// On exit,  L*v = a(new)  in both cases.
//
// The array  w(*)  is not used or altered.
//
// On entry, all elements of  locc  are assumed to be zero.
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
void lu8adc(Index mode, Index m, Index n, double* __restrict v_, double* __restrict w_,
            Index lena, Index* __restrict luparm_, double* __restrict parmlu_,
            double* __restrict a_, Index* __restrict indc_, Index* __restrict indr_,
            Index* __restrict p_, Index* __restrict q_, Index* __restrict lenc_,
            Index* __restrict lenr_, Index* __restrict locc_, Index* __restrict locr_,
            Index& inform, double& diag, double& vnorm) {
  detail::check_update_args("lu8adc", m, n, lena, luparm_, parmlu_, a_, indc_, indr_, p_, q_,
                            lenc_, lenr_, locc_, locr_);
  detail::check_mode("lu8adc", "mode", mode, 1, 2);
  detail::check_vector("lu8adc", "v", v_, true);
  F1 luparm{luparm_};
  F1 q{q_};
  F1 locc{locc_};

  Index lprint = 0;

  lprint = luparm(2);

  // Set  locc(n)  in case the user forgot.
  // Then let lu8rpc do the job (but stop it from printing messages).
  locc(n) = 0;
  q(n) = n;
  luparm(2) = -1;

  lu8rpc(0, mode, m, n, n, v_, w_, lena, luparm_, parmlu_, a_, indc_, indr_, p_, q_, lenc_,
         lenr_, locc_, locr_, inform, diag, vnorm);

  // (The reference prints a warning if the rank did not increase, or an
  // error message if inform = 7.)

  luparm(2) = lprint;
}

// Port of lusol8b.f: lu8adr.
// lu8adr  updates the LU factorization  A = L*U  when the vector
// w(*)  is added to become the  m-th  row of  A.
// The dimension of  A  is assumed to increase from  m-1  to  m
// (not from  m  to  m+1).
//
// w(*)  is not altered.
//
// On entry, all elements of  locc  are assumed to be zero.
// On a successful exit (inform ne 7), this will again be true.
//
// On exit:
// inform =  0  if the rank of U stayed the same.
// inform =  1  if the rank of U increased by 1.
// inform =  7  if the update was not completed (lack of storage).
//
// -- Feb 1985: Last  F66 version.
// 17 May 1988: First F77 version.
void lu8adr(Index m, Index n, double* __restrict w_, Index lena, Index* __restrict luparm_,
            double* __restrict parmlu_, double* __restrict a_, Index* __restrict indc_,
            Index* __restrict indr_, Index* __restrict p_, Index* __restrict q_,
            Index* __restrict lenc_, Index* __restrict lenr_, Index* __restrict locc_,
            Index* __restrict locr_, Index& inform, double& diag) {
  detail::check_update_args("lu8adr", m, n, lena, luparm_, parmlu_, a_, indc_, indr_, p_, q_,
                            lenc_, lenr_, locc_, locr_);
  detail::check_vector("lu8adr", "w", w_, true);
  F1 w{w_};
  F1 luparm{luparm_};
  F1 parmlu{parmlu_};
  F1 a{a_};
  F1 indr{indr_};
  F1 ip{p_};
  F1 iq{q_};
  F1 lenr{lenr_};
  F1 locr{locr_};

  Index ilast = 0, j = 0, k = 0, kfirst = 0, lenl = 0, lenu = 0, lenw = 0, lrow = 0;
  Index minfre = 0, nfree = 0, nrank = 0, nrank1 = 0;
  double small = 0;

  nrank = luparm(16);
  lenl = luparm(23);
  lenu = luparm(24);
  lrow = luparm(25);
  small = parmlu(3);
  diag = kZero;
  nrank1 = nrank + 1;

  // Compress row file if necessary.
  minfre = n;
  nfree = lena - lenl - lrow;
  if (nfree >= minfre) goto L100;
  // lusol8b.f calls lu1rec with the old 9-argument list (no ilast);
  // the call is made here with the current lu1rec argument list and
  // ilast is discarded.
  detail::lu1rec(m, true, luparm_, lrow, ilast, lena, a_, indr_, lenr_, locr_);
  nfree = lena - lenl - lrow;
  if (nfree < minfre) goto L970;

  // Pack the nonzeros of  w  at the end of the row file.
  // Go backwards in order to set  kfirst.
L100:
  locr(m) = lrow + 1;
  ip(m) = m;
  lenr(m) = 0;

  for (k = n; k >= 1; --k) {
    j = iq(k);
    if (abs(w(j)) <= small) continue;  // go to 120
    kfirst = k;
    lrow = lrow + 1;
    a(lrow) = w(j);
    indr(lrow) = j;
  }

  lenw = lrow + 1 - locr(m);
  lenu = lenu + lenw;
  lenr(m) = lenw;

  // ------------------------------------------------------------------
  // Triangularize the new row.
  // ------------------------------------------------------------------
  if (lenw > 0) {
    // Swap the new row into position nrank1.
    ip(m) = ip(nrank1);
    ip(nrank1) = m;

    // Perform a forward sweep to eliminate subdiagonal elements.
    if (kfirst <= nrank1) {
      detail::lu7for(m, n, kfirst, nrank1, lena, luparm_, parmlu_, lenl, lenu, lrow, a_, indc_,
                     indr_, p_, q_, lenr_, locc_, locr_, inform, diag);
      if (inform == 7) goto L970;
    }

    // See if the rank increases.
    if (nrank < n) {
      nrank = nrank1;
      detail::lu7rnk(m, n, 0, lena, parmlu_, lenl, lenu, lrow, nrank, a_, indc_, indr_, p_, q_,
                     lenr_, locc_, locr_, inform, diag);
    }
  }

  // ------------------------------------------------------------------
  // Set inform for normal exit.
  // ------------------------------------------------------------------
  if (nrank != nrank1) {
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
  luparm(10) = inform;
  luparm(15) = luparm(15) + 1;
  luparm(16) = nrank;
  luparm(23) = lenl;
  luparm(24) = lenu;
  luparm(25) = lrow;
}

// Port of lusol8b.f: lu8dlc.
// lu8dlc  updates the LU factorization  A = L*U  when column  jdel
// is deleted.  The dimension of  A  decreases from  n  to  n-1.
// The column permutation  iq(*)  and the column indices in  U
// are altered accordingly.
//
// NOTE:  The calling program must change  n  to  n-1.
//
// In some cases it may be more efficient to use  lu8rpc  to
// replace column  jdel  by zero, leaving it in the current position.
//
// On entry, all elements of  locc  are assumed to be zero.
// On a successful exit (inform ne 7), this will again be true.
//
// On exit:
// inform = -1  if the rank of U decreased by 1.
// inform =  0  if the rank of U stayed the same.
// inform =  7  if the update was not completed (lack of storage).
// inform =  8  if jdel is not between 1 and n.
//
// -- Feb 1985: Last  F66 version.
// 17 May 1988: First F77 version.
void lu8dlc(Index m, Index n, Index jdel, Index lena, Index* __restrict luparm_,
            double* __restrict parmlu_, double* __restrict a_, Index* __restrict indc_,
            Index* __restrict indr_, Index* __restrict p_, Index* __restrict q_,
            Index* __restrict lenc_, Index* __restrict lenr_, Index* __restrict locc_,
            Index* __restrict locr_, Index& inform) {
  detail::check_update_args("lu8dlc", m, n, lena, luparm_, parmlu_, a_, indc_, indr_, p_, q_,
                            lenc_, lenr_, locc_, locr_);
  F1 luparm{luparm_};
  F1 indr{indr_};
  F1 ip{p_};
  F1 iq{q_};
  F1 lenr{lenr_};
  F1 locr{locr_};

  Index i = 0, j = 0, k = 0, kdel = 0, l = 0, lenl = 0, lenu = 0, lr1 = 0, lr2 = 0;
  Index lrow = 0, n1 = 0, nrank = 0;
  double diag = 0;

  nrank = luparm(16);
  lenl = luparm(23);
  lenu = luparm(24);
  lrow = luparm(25);
  n1 = n - 1;
  if (jdel < 1) goto L980;
  if (jdel > n) goto L980;

  // Remove column jdel from U, and set kdel so that iq(kdel) = jdel.
  detail::lu7zap(m, n, jdel, kdel, lena, lenu, lrow, nrank, a_, indr_, p_, q_, lenr_, locr_);

  // Renumber columns of  U  that are to the right of column  jdel.
  // In effect, those columns are shifted one place to the left.
  if (jdel < n) {
    for (k = 1; k <= nrank; ++k) {
      i = ip(k);
      lr1 = locr(i);
      lr2 = lr1 + lenr(i) - 1;

      for (l = lr1; l <= lr2; ++l) {
        j = indr(l);
        if (j > jdel) indr(l) = j - 1;
      }
    }

    for (k = 1; k <= n; ++k) {
      j = iq(k);
      if (j > jdel) iq(k) = j - 1;
    }
  }

  // Perform cyclic permutations to move column kdel to the end
  // and the corresponding row to position nrank.
  // Then eliminate the resulting row spike.
  detail::lu7cyc(kdel, nrank, p_);
  detail::lu7cyc(kdel, n, q_);

  // U has no rows: there is no spike to eliminate and the rank stays 0.
  // (lusol8b.f calls lu7for and lu7rnk here, which read ip(0) and set
  // nrank = -1.)
  if (nrank == 0) {
    inform = 0;
    goto L990;
  }

  detail::lu7for(m, n1, kdel, nrank, lena, luparm_, parmlu_, lenl, lenu, lrow, a_, indc_, indr_,
                 p_, q_, lenr_, locc_, locr_, inform, diag);
  if (inform == 7) goto L970;

  // See if the rank decreased.
  detail::lu7rnk(m, n1, 0, lena, parmlu_, lenl, lenu, lrow, nrank, a_, indc_, indr_, p_, q_,
                 lenr_, locc_, locr_, inform, diag);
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
  luparm(10) = inform;
  luparm(15) = luparm(15) + 1;
  luparm(16) = nrank;
  luparm(23) = lenl;
  luparm(24) = lenu;
  luparm(25) = lrow;
}

// Port of lusol8b.f: lu8dlr.
// lu8dlr  updates the LU factorization  A = L*U  when row  idel
// (the vector  w) is deleted from  A. The update is implemented as
// the rank-one modification
//
//       A(new)  =  A  -  e(idel) * w',
//
// followed by a renumbering that makes row  idel  the last row of  A
// and shifts rows  idel + 1,  idel + 2,  ...,  m  one place up.
// Thus, row  idel  is replaced by the zero vector (rather than being
// deleted), and is then cyclically permuted to the bottom of  A.
// The dimensions of  A  do not alter, but  A  and  U  may become
// singular.
//
// If  mode = 1,  the old row is assumed to be unknown.  It will be
//                computed from the LU factors of  A.
// If  mode = 2,  w(*)  must contain the old row.
//
// v(*)  is a work array of length  m.
//
// On entry, all elements of  locc  are assumed to be zero.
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
// inform =  8  if idel is not between 1 and m.
//
// -- Feb 1985: Last  F66 version.
// 18 May 1988: First F77 version.
void lu8dlr(Index mode, Index m, Index n, Index idel, double* __restrict v_,
            double* __restrict w_, Index lena, Index* __restrict luparm_,
            double* __restrict parmlu_, double* __restrict a_, Index* __restrict indc_,
            Index* __restrict indr_, Index* __restrict p_, Index* __restrict q_,
            Index* __restrict lenc_, Index* __restrict lenr_, Index* __restrict locc_,
            Index* __restrict locr_, Index& inform) {
  detail::check_update_args("lu8dlr", m, n, lena, luparm_, parmlu_, a_, indc_, indr_, p_, q_,
                            lenc_, lenr_, locc_, locr_);
  detail::check_mode("lu8dlr", "mode", mode, 1, 2);
  detail::check_vector("lu8dlr", "v", v_, true);
  detail::check_vector("lu8dlr", "w", w_, true);
  F1 v{v_};
  F1 luparm{luparm_};
  F1 indc{indc_};
  F1 indr{indr_};
  F1 ip{p_};

  Index i = 0, k = 0, l = 0, l1 = 0, lenl = 0, lprint = 0;
  double beta = 0;

  lprint = luparm(2);
  if (idel < 1) goto L980;
  if (idel > m) goto L980;

  if (mode == 1) {
    // Compute row idel as the vector w = A(transpose) * e(idel).
    for (i = 1; i <= m; ++i) {
      v(i) = kZero;
    }
    v(idel) = kOne;
    lu6mul(6, m, n, v_, w_, lena, luparm_, parmlu_, a_, indc_, indr_, p_, q_, lenc_, lenr_,
           locc_, locr_);
  }

  // Set up the required vectors and do the rank-one mod
  // (but don't let lu8mod print anything).
  for (i = 1; i <= m; ++i) {
    v(i) = kZero;
  }

  v(idel) = kOne;
  beta = -kOne;
  luparm(2) = -1;

  lu8mod(1, m, n, beta, v_, w_, lena, luparm_, parmlu_, a_, indc_, indr_, p_, q_, lenc_, lenr_,
         locc_, locr_, inform);
  if (inform == 7) goto L970;

  // ------------------------------------------------------------------
  // Permute the deleted row to the bottom.
  // ------------------------------------------------------------------
  if (idel < m) {
    detail::lu7cyc(idel, m, lenr_);
    detail::lu7cyc(idel, m, locr_);

    for (k = 1; k <= m; ++k) {
      i = ip(k);
      if (i < idel) continue;  // go to 320
      ip(k) = i - 1;
      if (i == idel) ip(k) = m;
    }

    lenl = luparm(23);
    l1 = lena + 1 - lenl;

    for (l = l1; l <= lena; ++l) {
      i = indc(l);
      if (i < idel) goto L350;
      indc(l) = i - 1;
      if (i == idel) indc(l) = m;

    L350:
      i = indr(l);
      if (i < idel) continue;  // go to 400
      indr(l) = i - 1;
      if (i == idel) indr(l) = m;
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
  luparm(2) = lprint;
  luparm(10) = inform;
}

// Port of lusol8b.f: lu8mod.
// lu8mod  updates the LU factorization  A = L*U  when the
// m by n matrix  A  is subjected to a rank-one modification
// to become
//                A  +  beta * v * w(transpose)
// for the given scalar  beta  and vectors  v, w.
//
// If mode = 1, v(*) must contain the vector  v.
//              On exit, v(*) will contain  y  satisfying  L*y = v.
//
// If MODE = 2, v(*) must already contain   y  satisfying  L*y = v.
//
// In both cases, w(*) is unaltered.
//
// On entry, the elements of  locc  are assumed to be zero.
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
void lu8mod(Index mode, Index m, Index n, double beta, double* __restrict v_,
            double* __restrict w_, Index lena, Index* __restrict luparm_,
            double* __restrict parmlu_, double* __restrict a_, Index* __restrict indc_,
            Index* __restrict indr_, Index* __restrict p_, Index* __restrict q_,
            Index* __restrict lenc_, Index* __restrict lenr_, Index* __restrict locc_,
            Index* __restrict locr_, Index& inform) {
  detail::check_update_args("lu8mod", m, n, lena, luparm_, parmlu_, a_, indc_, indr_, p_, q_,
                            lenc_, lenr_, locc_, locr_);
  detail::check_mode("lu8mod", "mode", mode, 1, 2);
  detail::check_vector("lu8mod", "v", v_, true);
  detail::check_vector("lu8mod", "w", w_, true);
  F1 v{v_};
  F1 w{w_};
  F1 luparm{luparm_};
  F1 parmlu{parmlu_};
  F1 a{a_};
  F1 indc{indc_};
  F1 indr{indr_};
  F1 ip{p_};
  F1 iq{q_};
  F1 lenr{lenr_};
  F1 locc{locc_};
  F1 locr{locr_};

  bool singlr = false;
  Index i = 0, ilast = 0, iv = 0, iw = 0, j = 0, j1 = 0, jelm = 0, jsing = 0, jw = 0, k = 0;
  Index kfirst = 0, klast = 0, l1 = 0, lenl = 0, lenu = 0, lenw = 0, lfree = 0, lrow = 0;
  Index lw = 0, lw1 = 0, lw2 = 0, marker = 0, minfre = 0, nfree = 0, nrank = 0, nrank0 = 0;
  // jrep is never assigned in lusol8b.f's lu8mod (it is read below in
  // the singularity test, copied from lu8rpc). Here it is 0, like every
  // local of the port.
  Index jrep = 0;
  double cv = 0, diag = 0, small = 0, utol1 = 0, wmult = 0;

  nrank = luparm(16);
  lenl = luparm(23);
  lenu = luparm(24);
  lrow = luparm(25);
  small = parmlu(3);
  utol1 = parmlu(4);
  nrank0 = nrank;

  // If necessary, solve  L*v(new) = v.
  // (lu6sol with mode 1 is lu6L.)
  if (mode == 1) {
    detail::lu6L(inform, m, n, v_, lena, luparm_, parmlu_, a_, indc_, indr_, lenc_);
  }

  // ------------------------------------------------------------------
  // Find the first nonzero in  w  (in pivotal column order).
  // ------------------------------------------------------------------
  for (k = 1; k <= n; ++k) {
    kfirst = k;
    j = iq(k);
    if (abs(w(j)) > small) goto L120;
  }
  goto L900;

  // ------------------------------------------------------------------
  // Eliminate any nonzeros in  v  below the trapezoid.
  // ------------------------------------------------------------------
L120:
  if (nrank < m) {
    jelm = 0;

    detail::lu7elm(m, n, jelm, v_, lena, luparm_, parmlu_, lenl, lenu, lrow, nrank, a_, indc_,
                   indr_, p_, q_, lenr_, locc_, locr_, inform, diag);
    if (inform == 7) goto L970;

    if (inform == 1) nrank = nrank + 1;
  }

  // ------------------------------------------------------------------
  // Find the last nonzero in  v  (in pivotal row order).
  // ------------------------------------------------------------------
  for (k = nrank; k >= 1; --k) {
    klast = k;
    i = ip(k);
    if (abs(v(i)) > small) goto L220;
  }
  goto L900;

  // ------------------------------------------------------------------
  // Perform a backward sweep of eliminations to reduce part of  v
  // to a multiple of the unit vector  e(iw),  where  iw = ip(klast).
  // Elements  ip(kfirst+1),  ip(kfirst+2),  ...,  ip(klast)  of  v
  // are involved.
  // L, U  and  ip  are updated accordingly.
  // U  will then be trapezoidal except for row  iw = ip(klast).
  // ------------------------------------------------------------------
L220:
  if (kfirst + 1 < klast) {
    detail::lu7bak(m, n, kfirst, klast, v_, lena, luparm_, parmlu_, lenl, lenu, lrow, a_, indc_,
                   indr_, p_, q_, lenr_, locc_, locr_, inform);
    if (inform != 0) goto L970;
  }

  // ------------------------------------------------------------------
  // Pack the nonzeros of  w  in pivotal order in front of  L.
  // (We will treat the packed  w  much like a normal row of  U.)
  // Set markers on  w  and initialize the corresponding
  // elements of  indc(*),  which are later used by  lu7asv.
  // ------------------------------------------------------------------
  lfree = lena - lenl;
  minfre = n + 1 - kfirst;
  nfree = lfree - lrow;
  if (nfree >= minfre) goto L310;
  // lusol8b.f calls lu1rec with the old 9-argument list (no ilast);
  // the call is made here with the current lu1rec argument list and
  // ilast is discarded.
  detail::lu1rec(m, true, luparm_, lrow, ilast, lena, a_, indr_, lenr_, locr_);
  nfree = lfree - lrow;
  if (nfree < minfre) goto L970;

L310:
  lw = lfree + 1;

  for (k = n; k >= kfirst; --k) {
    j = iq(k);
    if (abs(w(j)) <= small) continue;  // go to 320
    lw = lw - 1;
    a(lw) = w(j);
    indr(lw) = j;
    indc(lw) = 0;
    locc(j) = lw;
  }

  lw1 = lw;
  lw2 = lfree;
  lenw = lw2 + 1 - lw1;
  lfree = lfree - lenw;

  // ------------------------------------------------------------------
  // Add multiples of  w  to the first  kfirst  rows of  U.
  // (This does not alter the trapezoidal form of  U.)
  // ------------------------------------------------------------------
  for (k = 1; k <= std::min(kfirst, nrank); ++k) {
    iv = ip(k);
    cv = v(iv);
    if (abs(cv) <= small) continue;  // go to 450

    // ===============================================================
    // Compress storage if necessary, so there will be room if
    // row  iv  has to be moved to the end.
    // ===============================================================
    minfre = n;
    nfree = lfree - lrow;
    if (nfree >= minfre) goto L420;
    // (Old 9-argument lu1rec call in lusol8b.f; see above.)
    detail::lu1rec(m, true, luparm_, lrow, ilast, lena, a_, indr_, lenr_, locr_);
    nfree = lfree - lrow;
    if (nfree < minfre) goto L970;

    // ===============================================================
    // Set  v  =  v  +  wmult * w.
    // ===============================================================
  L420:
    wmult = beta * cv;
    detail::lu7asv(m, n, iv, lenw, lw1, lw2, k, wmult, lena, luparm_, parmlu_, lenu, lrow, a_,
                   indc_, indr_, lenr_, locc_, locr_);
  }

  // ------------------------------------------------------------------
  // Add a multiple of  w  to row  iw  of  U.
  // ------------------------------------------------------------------
  if (kfirst < klast) {
    minfre = n;
    nfree = lfree - lrow;
    if (nfree >= minfre) goto L500;
    // (Old 9-argument lu1rec call in lusol8b.f; see above.)
    detail::lu1rec(m, true, luparm_, lrow, ilast, lena, a_, indr_, lenr_, locr_);
    nfree = lfree - lrow;
    if (nfree < minfre) goto L970;

  L500:
    iw = ip(klast);
    marker = m + 1;
    wmult = beta * v(iw);
    detail::lu7asv(m, n, iw, lenw, lw1, lw2, marker, wmult, lena, luparm_, parmlu_, lenu, lrow,
                   a_, indc_, indr_, lenr_, locc_, locr_);
  }

  // ------------------------------------------------------------------
  // Cancel the markers on  w.
  // ------------------------------------------------------------------
  for (lw = lw1; lw <= lw2; ++lw) {
    jw = indr(lw);
    locc(jw) = 0;
  }

  // ------------------------------------------------------------------
  // Apply a forward sweep to eliminate the nonzeros in row  iw.
  // ------------------------------------------------------------------
  if (kfirst > klast) {
    if (klast < nrank) goto L900;
  } else {
    detail::lu7for(m, n, kfirst, klast, lena, luparm_, parmlu_, lenl, lenu, lrow, a_, indc_,
                   indr_, p_, q_, lenr_, locc_, locr_, inform, diag);
    if (inform == 7) goto L970;
  }

  // ------------------------------------------------------------------
  // Test for singularity in column klast (if klast .le. nrank).
  // The code is similar to part of lu8rpc with klast in place of krep.
  // ------------------------------------------------------------------
  if (klast <= nrank) {
    diag = kZero;
    iw = ip(klast);
    singlr = lenr(iw) == 0;

    if (!singlr) {
      l1 = locr(iw);
      j1 = indr(l1);
      singlr = j1 != jrep;

      if (!singlr) {
        diag = a(l1);
        singlr = abs(diag) <= utol1;
      }
    }

    if (singlr && klast < nrank) {
      // Perform cyclic permutations to move column klast
      // to the end and the corresponding row to position nrank.
      // Then eliminate the resulting row spike.
      detail::lu7cyc(klast, nrank, p_);
      detail::lu7cyc(klast, n, q_);

      detail::lu7for(m, n, klast, nrank, lena, luparm_, parmlu_, lenl, lenu, lrow, a_, indc_,
                     indr_, p_, q_, lenr_, locc_, locr_, inform, diag);
      if (inform == 7) goto L970;
    }

    // Find the best column to be in position nrank.
    // If nothing satisfactory exists, nrank will be decreased.
    jsing = 0;
    detail::lu7rnk(m, n, jsing, lena, parmlu_, lenl, lenu, lrow, nrank, a_, indc_, indr_, p_, q_,
                   lenr_, locc_, locr_, inform, diag);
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
  luparm(10) = inform;
  luparm(15) = luparm(15) + 1;
  luparm(16) = nrank;
  luparm(23) = lenl;
  luparm(24) = lenu;
  luparm(25) = lrow;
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
//         w(*)    need not be set on entry, but will be altered.
//
//   1     w(old)  is assumed to be unknown.  it will be computed
//                 from the LU factors of  A.
//         w(*)    need not be set on entry, but will be altered.
//
//   2     w(*)    must contain  w(old).
//                 On exit, it will contain  w(old) - w(new).
//
//   3     w(*)    must contain  w(old) - w(new).  It is not altered.
//                 wnew(*) is not used.
//
//   4     w(*)    must contain  w(new) - w(old).  It is not altered.
//                 wnew(*) is not used.
//
// If  mode1 = 3 or 4,  mode2  is not used.  It may be set to 0 or 1.
// Otherwise,  mode2  is used as follows.
//
// mode2
// -----
//   0     w(new)  is assumed to be zero.   wnew(*)  is not used.
//
//   1     wnew(*) must contain the new row.
//
// v(*)    is a work array of length  m.
// On entry, all elements of  locc  are assumed to be zero.
// On a successful exit (inform ne 7), this will again be true.
//
// On exit:
// inform = -1  if the rank of U decreased by 1.
// inform =  0  if the rank of U stayed the same.
// inform =  1  if the rank of U increased by 1.
// inform =  7  if the update was not completed (lack of storage).
// inform =  8  if irep is not between 1 and m.
//
// -- Mar 1985: Last  F66 version.
// 18 May 1988: First F77 version.
void lu8rpr(Index mode1, Index mode2, Index m, Index n, Index irep, double* __restrict v_,
            double* __restrict w_, double* __restrict wnew_, Index lena,
            Index* __restrict luparm_, double* __restrict parmlu_, double* __restrict a_,
            Index* __restrict indc_, Index* __restrict indr_, Index* __restrict p_,
            Index* __restrict q_, Index* __restrict lenc_, Index* __restrict lenr_,
            Index* __restrict locc_, Index* __restrict locr_, Index& inform) {
  detail::check_update_args("lu8rpr", m, n, lena, luparm_, parmlu_, a_, indc_, indr_, p_, q_,
                            lenc_, lenr_, locc_, locr_);
  detail::check_mode("lu8rpr", "mode1", mode1, 0, 4);
  if (mode1 <= 2) detail::check_mode("lu8rpr", "mode2", mode2, 0, 1);
  detail::check_vector("lu8rpr", "v", v_, true);
  detail::check_vector("lu8rpr", "w", w_, true);
  detail::check_vector("lu8rpr", "wnew", wnew_, mode1 <= 2 && mode2 > 0);
  F1 v{v_};
  F1 w{w_};
  F1 wnew{wnew_};
  F1 luparm{luparm_};

  Index i = 0, j = 0, lprint = 0;
  double beta = 0;

  lprint = luparm(2);
  if (irep < 1) goto L980;
  if (irep > m) goto L980;

  if (mode1 == 0) {
    // The old row  irep  is zero.
    for (j = 1; j <= n; ++j) {
      w(j) = kZero;
    }
  } else if (mode1 == 1) {
    // Compute row irep as the vector  w  =  A(transpose) * e(irep).
    for (i = 1; i <= m; ++i) {
      v(i) = kZero;
    }
    v(irep) = kOne;
    lu6mul(6, m, n, v_, w_, lena, luparm_, parmlu_, a_, indc_, indr_, p_, q_, lenc_, lenr_,
           locc_, locr_);
  }

  if (mode1 <= 2) {
    // Compute the difference except if  wnew = 0.
    if (mode2 > 0) {
      for (j = 1; j <= n; ++j) {
        w(j) = w(j) - wnew(j);
      }
    }
  }

  // ------------------------------------------------------------------
  // Set  v = a unit vector  and do the rank-one modification
  // (but don't let lu8mod print anything).
  // ------------------------------------------------------------------
  for (i = 1; i <= m; ++i) {
    v(i) = kZero;
  }

  v(irep) = kOne;
  beta = -kOne;
  if (mode1 == 4) beta = kOne;
  luparm(2) = -1;

  lu8mod(1, m, n, beta, v_, w_, lena, luparm_, parmlu_, a_, indc_, indr_, p_, q_, lenc_, lenr_,
         locc_, locr_, inform);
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
  luparm(2) = lprint;
  luparm(10) = inform;
}

}  // namespace lusol
