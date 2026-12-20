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
// lu7add  inserts the elements v[p[k]], k = 0..nrank-1, of the vector v
// as column jadd of U.  We know that U does not yet have any nonzeros
// in column jadd.
// inform = 0 if successful, = 7 if not enough storage.
// klast is the last position k such that v[p[k]] was nonzero (-1 if
// there is none); vnorm
// is the sum of |v[i]| over those entries.
// nonfinite is set if one of them is NaN or Inf (not in the reference).
template <bool kGrow>
void lu7add(Index m, Index n, Index jadd, double* __restrict v, Index lena,
            Index* __restrict luparm, double* __restrict parmlu, Index& lenL, Index& lenU,
            Index& lrow, Index nrank, double* __restrict a, Index* __restrict indr,
            const Index* __restrict p, Index* __restrict lenr, Index* __restrict locr,
            Index& inform, Index& klast, double& vnorm, bool& nonfinite, Growth* g) {
  (void)n;

  Index i = 0, ilast = 0, j = 0, k = 0, leni = 0, l = 0, lr1 = 0, lr2 = 0, minfre = 0;
  Index nfree = 0;
  double small = 0;

  small = parmlu[2];
  vnorm = kZero;
  klast = -1;

  for (k = 0; k < nrank; ++k) {
    // Skip the negligible entries of v: usually nearly all of them. This scan
    // is a loop of its own so that its few values stay in registers (GCC
    // spilled them around the rest of the body, which has calls).
    while (k < nrank && abs(v[p[k]]) <= small) ++k;
    if (k == nrank) break;
    i = p[k];
    klast = k;
    vnorm = vnorm + abs(v[i]);
    if (!is_finite(v[i])) nonfinite = true;  // (a NaN is not skipped above either)
    leni = lenr[i];

    // Compress row file if necessary.
    minfre = leni + 1;
    nfree = lena - lenL - (lrow + 1);
    if (nfree < minfre) {
      Index* indc = nullptr;  // lu7add does not use indc
      if constexpr (kGrow) indc = g->indc;
      Index delta = 0;
      if (!grow_before_compression<kGrow>(g, kGrowLu7add, lena - lenL, minfre, m, lenr, a, indc,
                                           indr, lena, delta))
        goto L970;
      lu1rec(m, true, luparm, lrow, ilast, lena, a, indr, lenr, locr);
      nfree = lena - lenL - (lrow + 1);
      if (nfree < minfre) {
        if (!grow_storage<kGrow>(g, kGrowLu7add, lena - lenL, minfre - nfree, a, indc, indr,
                                 lena))
          goto L970;
        nfree = lena - lenL - (lrow + 1);
      }
    }

    // Move row i to the end of the row file,
    // unless it is already there.
    // No need to move if there is a gap already.
    if (leni == 0) locr[i] = lrow + 1;
    lr1 = locr[i];
    lr2 = lr1 + leni - 1;
    if (lr2 == lrow) goto L150;
    if (indr[lr2 + 1] == -1) goto L180;
    locr[i] = lrow + 1;

    for (l = lr1; l <= lr2; ++l) {
      lrow = lrow + 1;
      a[lrow] = a[l];
      j = indr[l];
      indr[l] = -1;
      indr[lrow] = j;
    }

  L150:
    lr2 = lrow;
    lrow = lrow + 1;

    // Add the element of v.
  L180:
    lr2 = lr2 + 1;
    a[lr2] = v[i];
    indr[lr2] = jadd;
    lenr[i] = leni + 1;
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
// If kfirst >= klast, lu7cyc should not be called.
// Sometimes klast = -1 and nothing should happen.
void lu7cyc(Index kfirst, Index klast, Index* __restrict p) {
  Index ifirst = 0, k = 0;

  if (kfirst < klast) {
    ifirst = p[kfirst];

    for (k = kfirst; k <= klast - 1; ++k) {
      p[k] = p[k + 1];
    }

    p[klast] = ifirst;
  }
}

// Port of lusol.f90: lu7elm.
// lu7elm  eliminates the subdiagonal elements of a vector  v[*],  where
// L*v = y for some vector y.
// If  jelm >= 0,  y  has just become column  jelm  of the matrix  A.
// lu7elm  should not be called unless  m  is greater than  nrank.
//
// inform = 0 if y contained no subdiagonal nonzeros to eliminate.
// inform = 1 if y contained at least one nontrivial subdiagonal,
//            so nrank + 1 must be the new rank (the new pivot is at
//            position nrank).
// inform = 7 if there is insufficient storage.
// nonfinite is set if a subdiagonal of v is NaN or Inf (not in the reference).
template <bool kGrow>
void lu7elm(Index m, Index n, Index jelm, const double* __restrict v, Index lena,
            Index* __restrict luparm, double* __restrict parmlu, Index& lenL, Index lenU,
            Index& lrow, Index nrank, double* __restrict a, Index* __restrict indc,
            Index* __restrict indr, Index* __restrict p, const Index* __restrict q,
            Index* __restrict lenr, Index* __restrict locc, Index* __restrict locr, Index& inform,
            double& diag, bool& nonfinite, Growth* g) {
  (void)n;
  (void)lenU;
  (void)q;
  (void)locc;

  Index i = 0, ilast = 0, imax = 0, k = 0, kmax = 0, l = 0, l1 = 0, l2 = 0, lmax = 0;
  Index minfre = 0, nfree = 0, nrank1 = 0;
  double small = 0, vi = 0, vmax = 0;

  small = parmlu[2];
  nrank1 = nrank;  // first position beyond the rank
  diag = kZero;

  // Compress row file if necessary.
  minfre = m - nrank;
  nfree = lena - lenL - (lrow + 1);
  if (nfree < minfre) {
    Index delta = 0;
    if (!grow_before_compression<kGrow>(g, kGrowLu7elm, lena - lenL, minfre, m, lenr, a, indc,
                                         indr, lena, delta))
      goto L970;
    lu1rec(m, true, luparm, lrow, ilast, lena, a, indr, lenr, locr);
    nfree = lena - lenL - (lrow + 1);
    if (nfree < minfre) {
      if (!grow_storage<kGrow>(g, kGrowLu7elm, lena - lenL, minfre - nfree, a, indc, indr,
                               lena))
        goto L970;
      nfree = lena - lenL - (lrow + 1);
    }
  }

  // Pack the subdiagonals of v into L, and find the largest.
  vmax = kZero;
  kmax = -1;
  l = lena - lenL;  // first position of the L file

  for (k = nrank1; k < m; ++k) {
    i = p[k];
    vi = abs(v[i]);
    if (vi <= small) continue;
    if (!is_finite(vi)) nonfinite = true;  // then the multipliers are finite
    l = l - 1;
    a[l] = v[i];
    indc[l] = i;
    if (vmax >= vi) continue;
    vmax = vi;
    kmax = k;
    lmax = l;
  }

  if (kmax == -1) goto L900;

  // ------------------------------------------------------------------
  // Remove  vmax  by overwriting it with the last packed  v[i].
  // Then set the multipliers in  L  for the other elements.
  // ------------------------------------------------------------------
  imax = p[kmax];
  vmax = a[lmax];
  a[lmax] = a[l];
  indc[lmax] = indc[l];
  l1 = l + 1;
  l2 = lena - lenL - 1;
  lenL = lenL + (l2 - l);

  for (l = l1; l <= l2; ++l) {
    a[l] = -a[l] / vmax;
    indr[l] = imax;
  }

  // Move the row containing vmax to pivotal position nrank.
  p[kmax] = p[nrank1];
  p[nrank1] = imax;
  diag = vmax;

  // ------------------------------------------------------------------
  // If jelm >= 0, insert  vmax  into a new row of  U.
  // This is now the only subdiagonal element.
  // ------------------------------------------------------------------
  if (jelm >= 0) {
    lrow = lrow + 1;
    locr[imax] = lrow;
    lenr[imax] = 1;
    a[lrow] = vmax;
    indr[lrow] = jelm;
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
// when row  iw = p[klast]  of  U  is eliminated by a forward
// sweep of stabilized row operations, leaving  p*U*q  upper triangular.
//
// The row permutation  p  is updated to preserve stability and/or
// sparsity.  The column permutation  q  is not altered.
//
// kfirst  is such that row p[kfirst] is the first row involved
// in eliminating row  iw.  (Hence,  kfirst  marks the first nonzero
// in row  iw  in pivotal order.)  If  kfirst  is unknown it may be
// input as  0.
//
// klast   is such that row p[klast] is the row being eliminated.
// klast   is not altered.
//
// lu7for  should be called only if  kfirst <= klast.
// If  kfirst = klast,  there are no nonzeros to eliminate, but the
// diagonal element of row p[klast] may need to be moved to the
// front of the row.
//
// On exit,  diag  contains the new diagonal of row  iw  if  inform = 0,
// inform = 0  if successful.
//        = 1  if row  iw  is zero or there is no diagonal in it.
//        = 7  if there is not enough storage to finish the update.
//
// On a successful exit (inform <= 1),  locc[*]  will be -1 (unmarked).
//
// nonfinite is set if a multiplier or an entry of a row that was eliminated
// (row iw, at L600) is NaN or Inf (not in the reference). Every value the
// sweep computes ends up in row iw (a NaN or Inf is never deleted as small),
// and row iw passes L600 before each interchange and at the end. Both are
// checked outside the elimination loops, which stay as in the reference: row
// iw at L600, the new multipliers (a contiguous range of the L file) at the
// exit.
template <bool kGrow>
void lu7for(Index m, Index n, Index kfirst, Index klast, Index lena, Index* __restrict luparm,
            double* __restrict parmlu, Index& lenL, Index& lenU, Index& lrow, double* __restrict a,
            Index* __restrict indc, Index* __restrict indr, Index* __restrict p,
            const Index* __restrict q, Index* __restrict lenr, Index* __restrict locc,
            Index* __restrict locr, Index& inform, double& diag, bool& nonfinite, Growth* g) {
  bool swappd = false;
  Index ilast = 0, iv = 0, iw = 0, j = 0, jfirst = 0, jlast = 0, jv = 0, k = 0, kbegin = 0;
  Index kstart = 0, kstop = 0, l = 0, ldiag = 0, lenv = 0, lenw = 0, lfirst = 0;
  Index limit = 0, lv = 0, lv1 = 0, lv2 = 0, lv3 = 0, lw = 0, lw1 = 0, lw2 = 0;
  Index minfre = 0, nfree = 0;
  double amult = 0, Ltol = 0, Uspace = 0, small = 0, vj = 0, wj = 0;

  Ltol = parmlu[1];
  small = parmlu[2];
  Uspace = parmlu[5];
  const Index lenL0 = lenL;  // the multipliers of this call: a[lena - lenL, lena - lenL0)
  kbegin = kfirst;
  swappd = false;

  // We come back here from below if a row interchange is performed.
L100:
  iw = p[klast];
  lenw = lenr[iw];
  if (lenw == 0) goto L910;
  lw1 = locr[iw];
  lw2 = lw1 + lenw - 1;
  jfirst = q[kbegin];
  if (kbegin >= klast) goto L700;

  // Make sure there is room at the end of the row file
  // in case row  iw  is moved there and fills in completely.
  minfre = n + 1;
  nfree = lena - lenL - (lrow + 1);
  if (nfree < minfre) {
    Index delta = 0;
    if (!grow_before_compression<kGrow>(g, kGrowLu7for, lena - lenL, minfre, m, lenr, a, indc,
                                         indr, lena, delta))
      goto L970;
    lu1rec(m, true, luparm, lrow, ilast, lena, a, indr, lenr, locr);
    lw1 = locr[iw];
    lw2 = lw1 + lenw - 1;
    nfree = lena - lenL - (lrow + 1);
    if (nfree < minfre) {
      if (!grow_storage<kGrow>(g, kGrowLu7for, lena - lenL, minfre - nfree, a, indc, indr,
                               lena))
        goto L970;
      nfree = lena - lenL - (lrow + 1);
    }
  }

  // Set markers on row  iw.
  for (l = lw1; l <= lw2; ++l) {
    j = indr[l];
    locc[j] = l;
  }

  // ==================================================================
  // Main elimination loop.
  // ==================================================================
  kstart = kbegin;
  kstop = min(klast, n - 1);

  for (k = kstart; k <= kstop; ++k) {
    jfirst = q[k];
    lfirst = locc[jfirst];
    if (lfirst == -1) goto L490;

    // Row  iw  has its first element in column  jfirst.
    wj = a[lfirst];
    if (k == klast) goto L490;

    // ---------------------------------------------------------------
    // We are about to use the first element of row  iv
    //        to eliminate the first element of row  iw.
    // However, we may wish to interchange the rows instead,
    // to preserve stability and/or sparsity.
    // ---------------------------------------------------------------
    iv = p[k];
    lenv = lenr[iv];
    lv1 = locr[iv];
    vj = kZero;
    if (lenv == 0) goto L150;
    if (indr[lv1] != jfirst) goto L150;
    vj = a[lv1];
    if (swappd) goto L200;
    if (Ltol * abs(wj) < abs(vj)) goto L200;
    if (Ltol * abs(vj) < abs(wj)) goto L150;
    if (lenv <= lenw) goto L200;

    // ---------------------------------------------------------------
    // Interchange rows  iv  and  iw.
    // ---------------------------------------------------------------
  L150:
    p[klast] = iv;
    p[k] = iw;
    kbegin = k;
    swappd = true;
    goto L600;

    // ---------------------------------------------------------------
    // Delete the eliminated element from row  iw
    // by overwriting it with the last element.
    // ---------------------------------------------------------------
  L200:
    a[lfirst] = a[lw2];
    jlast = indr[lw2];
    indr[lfirst] = jlast;
    indr[lw2] = -1;
    locc[jlast] = lfirst;
    locc[jfirst] = -1;
    lenw = lenw - 1;
    lenU = lenU - 1;
    if (lrow == lw2) lrow = lrow - 1;
    lw2 = lw2 - 1;

    // ---------------------------------------------------------------
    // Form the multiplier and store it in the  L  file.
    // ---------------------------------------------------------------
    if (abs(wj) <= small) goto L490;
    amult = -wj / vj;
    l = lena - lenL - 1;
    a[l] = amult;
    indr[l] = iv;
    indc[l] = iw;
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
    while (lrow > lw2 && indr[lrow] == -1) lrow = lrow - 1;
    if (lw2 == lrow) goto L400;

    // ...............................................................
    // This inner loop will be interrupted only if
    // fill-in occurs enough to bump into the next row.
    // ...............................................................
    for (lv = lv2; lv <= lv3; ++lv) {
      jv = indr[lv];
      lw = locc[jv];

      if (lw >= 0) {  // No fill-in.
        a[lw] = a[lw] + amult * a[lv];
        if (abs(a[lw]) <= small) {  // Delete small computed element.
          a[lw] = a[lw2];
          j = indr[lw2];
          indr[lw] = j;
          indr[lw2] = -1;
          locc[j] = lw;
          locc[jv] = -1;
          lenU = lenU - 1;
          lenw = lenw - 1;
          lw2 = lw2 - 1;
        }
      } else {  // Row iw doesn't have an element in column jv yet
                // so there is a fill-in.
        if (indr[lw2 + 1] != -1) goto L360;
        lenU = lenU + 1;
        lenw = lenw + 1;
        lw2 = lw2 + 1;
        a[lw2] = amult * a[lv];
        indr[lw2] = jv;
        locc[jv] = lw2;
      }
    }

    goto L490;

    // Fill-in interrupted the previous loop.
    // Move row iw to the end of the row file.
  L360:
    lv2 = lv;
    locr[iw] = lrow + 1;

    for (l = lw1; l <= lw2; ++l) {
      lrow = lrow + 1;
      a[lrow] = a[l];
      j = indr[l];
      indr[l] = -1;
      indr[lrow] = j;
      locc[j] = lrow;
    }

    lw1 = locr[iw];
    lw2 = lrow;

    // ...............................................................
    // Inner loop with row iw at the end of storage.
    // ...............................................................
  L400:
    for (lv = lv2; lv <= lv3; ++lv) {
      jv = indr[lv];
      lw = locc[jv];

      if (lw >= 0) {  // No fill-in
        a[lw] = a[lw] + amult * a[lv];
        if (abs(a[lw]) <= small) {  // Delete small computed element
          a[lw] = a[lw2];
          j = indr[lw2];
          indr[lw] = j;
          indr[lw2] = -1;
          locc[j] = lw;
          locc[jv] = -1;
          lenU = lenU - 1;
          lenw = lenw - 1;
          lw2 = lw2 - 1;
        }
      } else {  // Row iw doesn't have an element in column jv yet
                // so there is a fill-in.
        lenU = lenU + 1;
        lenw = lenw + 1;
        lw2 = lw2 + 1;
        a[lw2] = amult * a[lv];
        indr[lw2] = jv;
        locc[jv] = lw2;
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
  lenr[iw] = lenw;
  if (lenw == 0) goto L910;
  for (l = lw1; l <= lw2; ++l) {
    j = indr[l];
    locc[j] = -1;
  }
  if (!all_finite(&a[lw1], lenw)) nonfinite = true;

  // Move the diagonal element to the front of row  iw.
  // At this stage,  lenw > 0  and  klast < n.
L700:
  for (l = lw1; l <= lw2; ++l) {
    ldiag = l;
    if (indr[l] == jfirst) goto L730;  // not exit !!!
  }
  goto L910;

L730:
  diag = a[ldiag];
  a[ldiag] = a[lw1];
  a[lw1] = diag;
  indr[ldiag] = indr[lw1];
  indr[lw1] = jfirst;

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
  if (lrow + 1 > limit) {  // lrow + 1 = length of the row file
    lu1rec(m, true, luparm, lrow, ilast, lena, a, indr, lenr, locr);
  }
  if (!all_finite(&a[lena - lenL], lenL - lenL0)) nonfinite = true;
  return;

  // Not enough storage.
L970:
  inform = 7;
  if (!all_finite(&a[lena - lenL], lenL - lenL0)) nonfinite = true;
}

// Port of lusol.f90: lu7rnk.
// lu7rnk (check rank) assumes U is currently nrank by n
// and determines if row p[nrank-1] (the last pivotal row) contains an
// acceptable pivot.
// If not, the row is deleted and nrank is decreased by 1.
//
// jsing is an input parameter (not altered).  If jsing >= 0,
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

  // Find Umax, the largest element in row p[nrank-1].
  iw = p[nrank - 1];
  lenw = lenr[iw];
  if (lenw == 0) goto L400;
  l1 = locr[iw];
  l2 = l1 + lenw - 1;
  Umax = kZero;
  lmax = l1;

  for (l = l1; l <= l2; ++l) {
    if (Umax < abs(a[l])) {
      Umax = abs(a[l]);
      lmax = l;
    }
  }

  // Find which column that guy is in (in pivotal order).
  // Interchange him with the column in position nrank-1, then move him to
  // be the new diagonal at the front of row iw = p[nrank-1].
  diag = a[lmax];
  jmax = indr[lmax];

  l = -1;
  for (kmax = nrank - 1; kmax < n; ++kmax) {
    if (q[kmax] == jmax) {
      l = kmax;  // l allows check below for fatal error
      break;
    }
  }

  if (l == -1) goto L800;  // Fatal error

  q[kmax] = q[nrank - 1];
  q[nrank - 1] = jmax;
  a[lmax] = a[l1];
  a[l1] = diag;
  indr[lmax] = indr[l1];
  indr[l1] = jmax;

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
  if (lenw > 0) {  // Delete row iw (formerly in position nrank-1) from U.
    lenU = lenU - lenw;
    lenr[iw] = 0;
    for (l = l1; l <= l2; ++l) {
      indr[l] = -1;
    }

    if (l2 == lrow) {
      // This row was at the end of the data structure.
      // We have to reset lrow.
      // Preceding rows might already have been deleted, so we
      // have to be prepared to go all the way back to 0 (lrow = -1).
      for (l = 0; l <= l2; ++l) {
        if (indr[lrow] >= 0) return;
        lrow = lrow - 1;
      }
    }
  }
  return;

  // Fatal error: jmax not found in q[nrank-1 .. n-1].
L800:
  inform = 1;
}

// Port of lusol.f90: lu7zap.
// lu7zap  eliminates all nonzeros in column  jzap  of  U.
// It also sets  kzap  to the position of  jzap  in pivotal order.
// Thus, on exit we have  q[kzap] = jzap.
void lu7zap(Index m, Index n, Index jzap, Index& kzap, Index lena, Index& lenU, Index& lrow,
            Index nrank, double* __restrict a, Index* __restrict indr,
            const Index* __restrict p, const Index* __restrict q, Index* __restrict lenr,
            const Index* __restrict locr) {
  (void)m;
  (void)lena;

  Index i = 0, k = 0, leni = 0, l = 0, lr1 = 0, lr2 = 0;

  for (k = 0; k < nrank; ++k) {
    i = p[k];
    leni = lenr[i];
    if (leni == 0) goto L90;
    lr1 = locr[i];
    lr2 = lr1 + leni - 1;
    for (l = lr1; l <= lr2; ++l) {
      if (indr[l] == jzap) goto L60;
    }
    goto L90;

    // Delete the old element.
  L60:
    a[l] = a[lr2];
    indr[l] = indr[lr2];
    indr[lr2] = -1;
    lenr[i] = leni - 1;
    lenU = lenU - 1;

    // Stop if we know there are no more rows containing  jzap.
  L90:
    kzap = k;
    if (q[k] == jzap) goto L800;
  }

  // nrank must be smaller than n because we haven't found kzap yet.
  for (k = nrank; k < n; ++k) {
    kzap = k;
    if (q[k] == jzap) break;
  }

  // See if we zapped the last element in the file.
L800:
  if (lrow >= 0) {
    if (indr[lrow] == -1) lrow = lrow - 1;
  }
}

#define LUSOL_INSTANTIATE(G)                                                                  \
  template void lu7add<G>(Index, Index, Index, double* __restrict, Index, Index* __restrict,   \
                          double* __restrict, Index&, Index&, Index&, Index,                  \
                          double* __restrict, Index* __restrict, const Index* __restrict,      \
                          Index* __restrict, Index* __restrict, Index&, Index&, double&,       \
                          bool&, Growth*);                                                     \
  template void lu7elm<G>(Index, Index, Index, const double* __restrict, Index,               \
                          Index* __restrict, double* __restrict, Index&, Index, Index&, Index, \
                          double* __restrict, Index* __restrict, Index* __restrict,            \
                          Index* __restrict, const Index* __restrict, Index* __restrict,       \
                          Index* __restrict, Index* __restrict, Index&, double&, bool&,        \
                          Growth*);                                                            \
  template void lu7for<G>(Index, Index, Index, Index, Index, Index* __restrict,               \
                          double* __restrict, Index&, Index&, Index&, double* __restrict,      \
                          Index* __restrict, Index* __restrict, Index* __restrict,             \
                          const Index* __restrict, Index* __restrict, Index* __restrict,       \
                          Index* __restrict, Index&, double&, bool&, Growth*);
LUSOL_INSTANTIATE(false)
LUSOL_INSTANTIATE(true)
#undef LUSOL_INSTANTIATE

}  // namespace lusol::detail
