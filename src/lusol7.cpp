// SPDX-License-Identifier: MIT OR BSD-3-Clause
// Copyright (c) 2016 Systems Optimization Laboratory (LUSOL)
// Copyright (c) 2026 Grant Hecht (C++ port)
//
// Port of the update utilities of lusol.f90 ("lusol7a": lu7add, lu7cyc,
// lu7elm, lu7for, lu7rnk, lu7zap).
#include "lusol_internal.hpp"

#include <algorithm>
#include <cmath>

namespace lusol::detail {

using std::abs;
using std::max;
using std::min;

// Port of lusol.f90: lu7add.
// lu7add  inserts the first nrank elements of the vector v(*)
// as column jadd of U.  We know that U does not yet have any nonzeros
// in column jadd.
// inform = 0 if successful, = 7 if not enough storage.
// klast is the last position k such that v(p(k)) was nonzero; vnorm
// is the sum of |v(i)| over those entries.
void lu7add(Index m, Index n, Index jadd, double* __restrict v, Index lena,
            Index* __restrict luparm, double* __restrict parmlu, Index& lenL, Index& lenU,
            Index& lrow, Index nrank, double* __restrict a, Index* __restrict indr,
            const Index* __restrict p, Index* __restrict lenr, Index* __restrict locr,
            Index& inform, Index& klast, double& vnorm) {
  (void)n;

  Index i = 0, ilast = 0, j = 0, k = 0, leni = 0, l = 0, lr1 = 0, lr2 = 0, minfre = 0;
  Index nfree = 0;
  double small = 0;

  small = parmlu[2];
  vnorm = kZero;
  klast = 0;

  for (k = 1; k <= nrank; ++k) {
    i = p[k - 1];
    if (abs(v[i - 1]) <= small) continue;
    klast = k;
    vnorm = vnorm + abs(v[i - 1]);
    leni = lenr[i - 1];

    // Compress row file if necessary.
    minfre = leni + 1;
    nfree = lena - lenL - lrow;
    if (nfree < minfre) {
      lu1rec_1b(m, true, luparm, lrow, ilast, lena, a, indr, lenr, locr);
      nfree = lena - lenL - lrow;
      if (nfree < minfre) goto L970;
    }

    // Move row i to the end of the row file,
    // unless it is already there.
    // No need to move if there is a gap already.
    if (leni == 0) locr[i - 1] = lrow + 1;
    lr1 = locr[i - 1];
    lr2 = lr1 + leni - 1;
    if (lr2 == lrow) goto L150;
    if (indr[lr2] == 0) goto L180;
    locr[i - 1] = lrow + 1;

    for (l = lr1; l <= lr2; ++l) {
      lrow = lrow + 1;
      a[lrow - 1] = a[l - 1];
      j = indr[l - 1];
      indr[l - 1] = 0;
      indr[lrow - 1] = j;
    }

  L150:
    lr2 = lrow;
    lrow = lrow + 1;

    // Add the element of v.
  L180:
    lr2 = lr2 + 1;
    a[lr2 - 1] = v[i - 1];
    indr[lr2 - 1] = jadd;
    lenr[i - 1] = leni + 1;
    lenU = lenU + 1;
  }

  // Normal exit.
  inform = 0;
  return;

  // Not enough storage.
L970:
  inform = 7;
}

// Port of lusol.f90: lu7cyc.
// lu7cyc performs a cyclic permutation on the row or column ordering
// stored in p, moving entry kfirst down to klast.
// If kfirst .ge. klast, lu7cyc should not be called.
// Sometimes klast = 0 and nothing should happen.
void lu7cyc(Index kfirst, Index klast, Index* __restrict p) {
  Index ifirst = 0, k = 0;

  if (kfirst < klast) {
    ifirst = p[kfirst - 1];

    for (k = kfirst; k <= klast - 1; ++k) {
      p[k - 1] = p[k];
    }

    p[klast - 1] = ifirst;
  }
}

// Port of lusol.f90: lu7elm.
// lu7elm  eliminates the subdiagonal elements of a vector  v(*),  where
// L*v = y for some vector y.
// If  jelm > 0,  y  has just become column  jelm  of the matrix  A.
// lu7elm  should not be called unless  m  is greater than  nrank.
//
// inform = 0 if y contained no subdiagonal nonzeros to eliminate.
// inform = 1 if y contained at least one nontrivial subdiagonal,
//            so nrank + 1 must be the new rank.
// inform = 7 if there is insufficient storage.
void lu7elm(Index m, Index n, Index jelm, const double* __restrict v, Index lena,
            Index* __restrict luparm, double* __restrict parmlu, Index& lenL, Index lenU,
            Index& lrow, Index nrank, double* __restrict a, Index* __restrict indc,
            Index* __restrict indr, Index* __restrict p, const Index* __restrict q,
            Index* __restrict lenr, Index* __restrict locc, Index* __restrict locr,
            Index& inform, double& diag) {
  (void)n;
  (void)lenU;
  (void)q;
  (void)locc;

  Index i = 0, ilast = 0, imax = 0, k = 0, kmax = 0, l = 0, l1 = 0, l2 = 0, lmax = 0;
  Index minfre = 0, nfree = 0, nrank1 = 0;
  double small = 0, vi = 0, vmax = 0;

  small = parmlu[2];
  nrank1 = nrank + 1;
  diag = kZero;

  // Compress row file if necessary.
  minfre = m - nrank;
  nfree = lena - lenL - lrow;
  if (nfree < minfre) {
    lu1rec_1b(m, true, luparm, lrow, ilast, lena, a, indr, lenr, locr);
    nfree = lena - lenL - lrow;
    if (nfree < minfre) goto L970;
  }

  // Pack the subdiagonals of v into L, and find the largest.
  vmax = kZero;
  kmax = 0;
  l = lena - lenL + 1;

  for (k = nrank1; k <= m; ++k) {
    i = p[k - 1];
    vi = abs(v[i - 1]);
    if (vi <= small) continue;
    l = l - 1;
    a[l - 1] = v[i - 1];
    indc[l - 1] = i;
    if (vmax >= vi) continue;
    vmax = vi;
    kmax = k;
    lmax = l;
  }

  if (kmax == 0) goto L900;

  // ------------------------------------------------------------------
  // Remove  vmax  by overwriting it with the last packed  v(i).
  // Then set the multipliers in  L  for the other elements.
  // ------------------------------------------------------------------
  imax = p[kmax - 1];
  vmax = a[lmax - 1];
  a[lmax - 1] = a[l - 1];
  indc[lmax - 1] = indc[l - 1];
  l1 = l + 1;
  l2 = lena - lenL;
  lenL = lenL + (l2 - l);

  for (l = l1; l <= l2; ++l) {
    a[l - 1] = -a[l - 1] / vmax;
    indr[l - 1] = imax;
  }

  // Move the row containing vmax to pivotal position nrank + 1.
  p[kmax - 1] = p[nrank1 - 1];
  p[nrank1 - 1] = imax;
  diag = vmax;

  // ------------------------------------------------------------------
  // If jelm is positive, insert  vmax  into a new row of  U.
  // This is now the only subdiagonal element.
  // ------------------------------------------------------------------
  if (jelm > 0) {
    lrow = lrow + 1;
    locr[imax - 1] = lrow;
    lenr[imax - 1] = 1;
    a[lrow - 1] = vmax;
    indr[lrow - 1] = jelm;
  }

  inform = 1;
  return;

  // No elements to eliminate.
L900:
  inform = 0;
  return;

  // Not enough storage.
L970:
  inform = 7;
}

// Port of lusol.f90: lu7for.
// lu7for  (forward sweep) updates the LU factorization  A = L*U
// when row  iw = p(klast)  of  U  is eliminated by a forward
// sweep of stabilized row operations, leaving  p*U*q  upper triangular.
//
// The row permutation  p  is updated to preserve stability and/or
// sparsity.  The column permutation  q  is not altered.
//
// kfirst  is such that row p(kfirst) is the first row involved
// in eliminating row  iw.  (Hence,  kfirst  marks the first nonzero
// in row  iw  in pivotal order.)  If  kfirst  is unknown it may be
// input as  1.
//
// klast   is such that row p(klast) is the row being eliminated.
// klast   is not altered.
//
// lu7for  should be called only if  kfirst .le. klast.
// If  kfirst = klast,  there are no nonzeros to eliminate, but the
// diagonal element of row p(klast) may need to be moved to the
// front of the row.
//
// On exit,  diag  contains the new diagonal of row  iw  if  inform = 0,
// inform = 0  if successful.
//        = 1  if row  iw  is zero or there is no diagonal in it.
//        = 7  if there is not enough storage to finish the update.
//
// On a successful exit (inform le 1),  locc(*)  will be zero.
void lu7for(Index m, Index n, Index kfirst, Index klast, Index lena,
            Index* __restrict luparm, double* __restrict parmlu, Index& lenL, Index& lenU,
            Index& lrow, double* __restrict a, Index* __restrict indc,
            Index* __restrict indr, Index* __restrict p, const Index* __restrict q,
            Index* __restrict lenr, Index* __restrict locc, Index* __restrict locr,
            Index& inform, double& diag) {

  bool swappd = false;
  Index ilast = 0, iv = 0, iw = 0, j = 0, jfirst = 0, jlast = 0, jv = 0, k = 0, kbegin = 0;
  Index kstart = 0, kstop = 0, l = 0, ldiag = 0, lenv = 0, lenw = 0, lfirst = 0;
  Index limit = 0, lv = 0, lv1 = 0, lv2 = 0, lv3 = 0, lw = 0, lw1 = 0, lw2 = 0;
  Index minfre = 0, nfree = 0;
  double amult = 0, Ltol = 0, Uspace = 0, small = 0, vj = 0, wj = 0;

  Ltol = parmlu[1];
  small = parmlu[2];
  Uspace = parmlu[5];
  kbegin = kfirst;
  swappd = false;

  // We come back here from below if a row interchange is performed.
L100:
  iw = p[klast - 1];
  lenw = lenr[iw - 1];
  if (lenw == 0) goto L910;
  lw1 = locr[iw - 1];
  lw2 = lw1 + lenw - 1;
  jfirst = q[kbegin - 1];
  if (kbegin >= klast) goto L700;

  // Make sure there is room at the end of the row file
  // in case row  iw  is moved there and fills in completely.
  minfre = n + 1;
  nfree = lena - lenL - lrow;
  if (nfree < minfre) {
    lu1rec_1b(m, true, luparm, lrow, ilast, lena, a, indr, lenr, locr);
    lw1 = locr[iw - 1];
    lw2 = lw1 + lenw - 1;
    nfree = lena - lenL - lrow;
    if (nfree < minfre) goto L970;
  }

  // Set markers on row  iw.
  for (l = lw1; l <= lw2; ++l) {
    j = indr[l - 1];
    locc[j - 1] = l;
  }

  // ==================================================================
  // Main elimination loop.
  // ==================================================================
  kstart = kbegin;
  kstop = min(klast, n);

  for (k = kstart; k <= kstop; ++k) {
    jfirst = q[k - 1];
    lfirst = locc[jfirst - 1];
    if (lfirst == 0) goto L490;

    // Row  iw  has its first element in column  jfirst.
    wj = a[lfirst - 1];
    if (k == klast) goto L490;

    // ---------------------------------------------------------------
    // We are about to use the first element of row  iv
    //        to eliminate the first element of row  iw.
    // However, we may wish to interchange the rows instead,
    // to preserve stability and/or sparsity.
    // ---------------------------------------------------------------
    iv = p[k - 1];
    lenv = lenr[iv - 1];
    lv1 = locr[iv - 1];
    vj = kZero;
    if (lenv == 0) goto L150;
    if (indr[lv1 - 1] != jfirst) goto L150;
    vj = a[lv1 - 1];
    if (swappd) goto L200;
    if (Ltol * abs(wj) < abs(vj)) goto L200;
    if (Ltol * abs(vj) < abs(wj)) goto L150;
    if (lenv <= lenw) goto L200;

    // ---------------------------------------------------------------
    // Interchange rows  iv  and  iw.
    // ---------------------------------------------------------------
  L150:
    p[klast - 1] = iv;
    p[k - 1] = iw;
    kbegin = k;
    swappd = true;
    goto L600;

    // ---------------------------------------------------------------
    // Delete the eliminated element from row  iw
    // by overwriting it with the last element.
    // ---------------------------------------------------------------
  L200:
    a[lfirst - 1] = a[lw2 - 1];
    jlast = indr[lw2 - 1];
    indr[lfirst - 1] = jlast;
    indr[lw2 - 1] = 0;
    locc[jlast - 1] = lfirst;
    locc[jfirst - 1] = 0;
    lenw = lenw - 1;
    lenU = lenU - 1;
    if (lrow == lw2) lrow = lrow - 1;
    lw2 = lw2 - 1;

    // ---------------------------------------------------------------
    // Form the multiplier and store it in the  L  file.
    // ---------------------------------------------------------------
    if (abs(wj) <= small) goto L490;
    amult = -wj / vj;
    l = lena - lenL;
    a[l - 1] = amult;
    indr[l - 1] = iv;
    indc[l - 1] = iw;
    lenL = lenL + 1;

    // ---------------------------------------------------------------
    // Add the appropriate multiple of row  iv  to row  iw.
    // We use two different inner loops.  The first one is for the
    // case where row  iw  is not at the end of storage.
    // ---------------------------------------------------------------
    if (lenv == 1) goto L490;
    lv2 = lv1 + 1;
    lv3 = lv1 + lenv - 1;

    // If only free slots follow row iw, it is at the end of the row file:
    // trim lrow so fill-in cannot pass lrow unnoticed. (lusol.f90 tests
    // only indr(lw2+1) in the loop below, which can lie beyond lrow when
    // the file ends in free slots, e.g. those lu1rec leaves for empty rows.)
    while (lrow > lw2 && indr[lrow - 1] == 0) lrow = lrow - 1;
    if (lw2 == lrow) goto L400;

    // ...............................................................
    // This inner loop will be interrupted only if
    // fill-in occurs enough to bump into the next row.
    // ...............................................................
    for (lv = lv2; lv <= lv3; ++lv) {
      jv = indr[lv - 1];
      lw = locc[jv - 1];

      if (lw > 0) {  // No fill-in.
        a[lw - 1] = a[lw - 1] + amult * a[lv - 1];
        if (abs(a[lw - 1]) <= small) {  // Delete small computed element.
          a[lw - 1] = a[lw2 - 1];
          j = indr[lw2 - 1];
          indr[lw - 1] = j;
          indr[lw2 - 1] = 0;
          locc[j - 1] = lw;
          locc[jv - 1] = 0;
          lenU = lenU - 1;
          lenw = lenw - 1;
          lw2 = lw2 - 1;
        }
      } else {  // Row iw doesn't have an element in column jv yet
                // so there is a fill-in.
        if (indr[lw2] != 0) goto L360;
        lenU = lenU + 1;
        lenw = lenw + 1;
        lw2 = lw2 + 1;
        a[lw2 - 1] = amult * a[lv - 1];
        indr[lw2 - 1] = jv;
        locc[jv - 1] = lw2;
      }
    }

    goto L490;

    // Fill-in interrupted the previous loop.
    // Move row iw to the end of the row file.
  L360:
    lv2 = lv;
    locr[iw - 1] = lrow + 1;

    for (l = lw1; l <= lw2; ++l) {
      lrow = lrow + 1;
      a[lrow - 1] = a[l - 1];
      j = indr[l - 1];
      indr[l - 1] = 0;
      indr[lrow - 1] = j;
      locc[j - 1] = lrow;
    }

    lw1 = locr[iw - 1];
    lw2 = lrow;

    // ...............................................................
    // Inner loop with row iw at the end of storage.
    // ...............................................................
  L400:
    for (lv = lv2; lv <= lv3; ++lv) {
      jv = indr[lv - 1];
      lw = locc[jv - 1];

      if (lw > 0) {  // No fill-in
        a[lw - 1] = a[lw - 1] + amult * a[lv - 1];
        if (abs(a[lw - 1]) <= small) {  // Delete small computed element
          a[lw - 1] = a[lw2 - 1];
          j = indr[lw2 - 1];
          indr[lw - 1] = j;
          indr[lw2 - 1] = 0;
          locc[j - 1] = lw;
          locc[jv - 1] = 0;
          lenU = lenU - 1;
          lenw = lenw - 1;
          lw2 = lw2 - 1;
        }
      } else {  // Row iw doesn't have an element in column jv yet
                // so there is a fill-in.
        lenU = lenU + 1;
        lenw = lenw + 1;
        lw2 = lw2 + 1;
        a[lw2 - 1] = amult * a[lv - 1];
        indr[lw2 - 1] = jv;
        locc[jv - 1] = lw2;
      }
    }

    lrow = lw2;

    // The  k-th  element of row  iw  has been processed.
    // Reset  swappd  before looking at the next element.
  L490:
    swappd = false;
  }

  // ==================================================================
  // End of main elimination loop.
  // ==================================================================

  // Cancel markers on row  iw.
L600:
  lenr[iw - 1] = lenw;
  if (lenw == 0) goto L910;
  for (l = lw1; l <= lw2; ++l) {
    j = indr[l - 1];
    locc[j - 1] = 0;
  }

  // Move the diagonal element to the front of row  iw.
  // At this stage,  lenw gt 0  and  klast le n.
L700:
  for (l = lw1; l <= lw2; ++l) {
    ldiag = l;
    if (indr[l - 1] == jfirst) goto L730;  // not exit !!!
  }
  goto L910;

L730:
  diag = a[ldiag - 1];
  a[ldiag - 1] = a[lw1 - 1];
  a[lw1 - 1] = diag;
  indr[ldiag - 1] = indr[lw1 - 1];
  indr[lw1 - 1] = jfirst;

  // If an interchange is needed, repeat from the beginning with the
  // new row  iw,  knowing that the opposite interchange cannot occur.
  if (swappd) goto L100;
  inform = 0;
  goto L950;

  // Singular.
L910:
  diag = kZero;
  inform = 1;

  // Force a compression if the file for  U  is much longer than the
  // no. of nonzeros in  U  (i.e. if  lrow  is much bigger than  lenU).
  // This should prevent memory fragmentation when there is far more
  // memory than necessary  (i.e. when  lena  is huge).
  // Note: the original's real(lenU) has default (single) precision.
L950:
  limit = static_cast<Index>(Uspace * static_cast<double>(static_cast<float>(lenU))) + m + n +
          1000;
  if (lrow > limit) {
    lu1rec_1b(m, true, luparm, lrow, ilast, lena, a, indr, lenr, locr);
  }
  return;

  // Not enough storage.
L970:
  inform = 7;
}

// Port of lusol.f90: lu7rnk.
// lu7rnk (check rank) assumes U is currently nrank by n
// and determines if row nrank contains an acceptable pivot.
// If not, the row is deleted and nrank is decreased by 1.
//
// jsing is an input parameter (not altered).  If jsing is positive,
// column jsing has already been judged dependent.  A substitute
// (if any) must be some other column.
//
// inform = -1 if the rank of U decreased by 1.
//        =  0 if the rank of U did not change.
//        =  1 if a fatal error occurred (column jmax not found in q).
//
// The original f90 version prints a message and executes STOP on the
// fatal error; the f77 version (lusol_util.f) prints and returns with
// inform = 1. This port never stops the program: it returns inform = 1
// as the f77 version does.
void lu7rnk(Index m, Index n, Index jsing, Index lena, double* __restrict parmlu,
            Index& lenL, Index& lenU, Index& lrow, Index& nrank, double* __restrict a,
            Index* __restrict indc, Index* __restrict indr, const Index* __restrict p,
            Index* __restrict q, Index* __restrict lenr, Index* __restrict locc,
            Index* __restrict locr, Index& inform, double& diag) {
  (void)m;
  (void)lena;
  (void)lenL;
  (void)indc;
  (void)locc;

  Index iw = 0, jmax = 0, kmax = 0, l = 0, l1 = 0, l2 = 0, lenw = 0, lmax = 0;
  double Umax = 0, Utol1 = 0;

  Utol1 = parmlu[3];
  diag = kZero;

  // Find Umax, the largest element in row nrank.
  iw = p[nrank - 1];
  lenw = lenr[iw - 1];
  if (lenw == 0) goto L400;
  l1 = locr[iw - 1];
  l2 = l1 + lenw - 1;
  Umax = kZero;
  lmax = l1;

  for (l = l1; l <= l2; ++l) {
    if (Umax < abs(a[l - 1])) {
      Umax = abs(a[l - 1]);
      lmax = l;
    }
  }

  // Find which column that guy is in (in pivotal order).
  // Interchange him with column nrank, then move him to be
  // the new diagonal at the front of row nrank.
  diag = a[lmax - 1];
  jmax = indr[lmax - 1];

  l = 0;
  for (kmax = nrank; kmax <= n; ++kmax) {
    if (q[kmax - 1] == jmax) {
      l = kmax;  // l allows check below for fatal error
      break;
    }
  }

  if (l == 0) goto L800;  // Fatal error

  q[kmax - 1] = q[nrank - 1];
  q[nrank - 1] = jmax;
  a[lmax - 1] = a[l1 - 1];
  a[l1 - 1] = diag;
  indr[lmax - 1] = indr[l1 - 1];
  indr[l1 - 1] = jmax;

  // See if the new diagonal is big enough.
  if (Umax <= Utol1) goto L400;
  if (jmax == jsing) goto L400;

  // The rank stays the same.
  inform = 0;
  return;

  // The rank decreases by one.
L400:
  inform = -1;
  nrank = nrank - 1;
  if (lenw > 0) {  // Delete row nrank from U.
    lenU = lenU - lenw;
    lenr[iw - 1] = 0;
    for (l = l1; l <= l2; ++l) {
      indr[l - 1] = 0;
    }

    if (l2 == lrow) {
      // This row was at the end of the data structure.
      // We have to reset lrow.
      // Preceding rows might already have been deleted, so we
      // have to be prepared to go all the way back to 1.
      for (l = 1; l <= l2; ++l) {
        if (indr[lrow - 1] > 0) return;
        lrow = lrow - 1;
      }
    }
  }
  return;

  // Fatal error: jmax not found in q(nrank:n).
L800:
  inform = 1;
}

// Port of lusol.f90: lu7zap.
// lu7zap  eliminates all nonzeros in column  jzap  of  U.
// It also sets  kzap  to the position of  jzap  in pivotal order.
// Thus, on exit we have  q(kzap) = jzap.
void lu7zap(Index m, Index n, Index jzap, Index& kzap, Index lena, Index& lenU, Index& lrow,
            Index nrank, double* __restrict a, Index* __restrict indr,
            const Index* __restrict p, const Index* __restrict q, Index* __restrict lenr,
            const Index* __restrict locr) {
  (void)m;
  (void)lena;

  Index i = 0, k = 0, leni = 0, l = 0, lr1 = 0, lr2 = 0;

  for (k = 1; k <= nrank; ++k) {
    i = p[k - 1];
    leni = lenr[i - 1];
    if (leni == 0) goto L90;
    lr1 = locr[i - 1];
    lr2 = lr1 + leni - 1;
    for (l = lr1; l <= lr2; ++l) {
      if (indr[l - 1] == jzap) goto L60;
    }
    goto L90;

    // Delete the old element.
  L60:
    a[l - 1] = a[lr2 - 1];
    indr[l - 1] = indr[lr2 - 1];
    indr[lr2 - 1] = 0;
    lenr[i - 1] = leni - 1;
    lenU = lenU - 1;

    // Stop if we know there are no more rows containing  jzap.
  L90:
    kzap = k;
    if (q[k - 1] == jzap) goto L800;
  }

  // nrank must be smaller than n because we haven't found kzap yet.
  for (k = nrank + 1; k <= n; ++k) {
    kzap = k;
    if (q[k - 1] == jzap) break;
  }

  // See if we zapped the last element in the file.
L800:
  if (lrow > 0) {
    if (indr[lrow - 1] == 0) lrow = lrow - 1;
  }
}

}  // namespace lusol::detail
