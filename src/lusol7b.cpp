// SPDX-License-Identifier: MIT OR BSD-3-Clause
// Copyright (c) 2016 Systems Optimization Laboratory (LUSOL)
// Copyright (c) 2026 Grant Hecht (C++ port)
//
// Port of lusol7b.f: lu7asv, lu7bak (used by the update routines of
// lusol8b.f).
#include "lusol_internal.hpp"

#include <cmath>

namespace lusol::detail {

using std::abs;

// Port of lusol7b.f: lu7asv.
// lu7asv (Add Sparse Vectors) sets  v  =  v  +  wmult * w,
// where  v  and  w  are sparse vectors and  wmult  is a scalar.
// v  is row  iv  of an  m by n  matrix  U  stored in  a[*], indr[*].
// w  is stored in locations  lw1  thru  lw2  of  a[*], indr[*].
//
// Assumptions...
//
// 1. There are at least  n  free locations of storage in  a[*], indr[*]
//    beyond the current point  lrow.  This means that  v  can be moved
//    to the end of storage if need be, and there is room for fill-in.
//
// 2. The nonzeros of  w  are marked by  locc[*]  in the usual way
//    (locc[j] = position of w's entry in column j, -1 if none).
//
// 3. The array  indc[*]  is parallel to  indr[*],  and has been
//    initialized in the locations corresponding to  w  to some value
//    other than the input parameter  marker.
//
// nonfinite is set if an entry it computes is NaN or Inf (not in the
// reference; such an entry is never deleted as small, so it is in row iv at
// the end, where the row is checked once).
//
// -- Feb 1985: Last  F66 version.
// 10 May 1988: First F77 version.
void lu7asv(Index m, Index n, Index iv, Index lenw, Index lw1, Index lw2, Index marker,
            double wmult, Index lena, Index* __restrict luparm, double* __restrict parmlu,
            Index& lenU, Index& lrow, double* __restrict a, Index* __restrict indc,
            Index* __restrict indr, Index* __restrict lenr, const Index* __restrict locc,
            Index* __restrict locr, bool& nonfinite) {
  (void)m;
  (void)n;
  (void)lena;
  (void)luparm;

  bool atend = false;
  Index jv = 0, l = 0, l1 = 0, l2 = 0, last = 0, lenv = 0, lv = 0, lv1 = 0, lv2 = 0, lw = 0;
  Index nw = 0;
  double small = 0;

  if (lenw == 0) return;
  small = parmlu[2];
  lenv = lenr[iv];
  if (lenv == 0) locr[iv] = lrow + 1;
  lv1 = locr[iv];
  lv2 = lv1 + lenv - 1;
  last = lv2;
  lenU = lenU - lenv;
  // If only free slots follow v, it is at the end of the row file: trim
  // lrow so the fill-in below cannot pass lrow unnoticed. (lusol7b.f scans
  // last+1.. for indr > 0 only, which can run beyond lrow when the file
  // ends in free slots, e.g. those lu1rec leaves for empty rows.)
  if (lenv > 0) {
    while (lrow > lv2 && indr[lrow] == -1) lrow = lrow - 1;
  }
  atend = last == lrow;

  // ------------------------------------------------------------------
  // First, modify existing elements  v[j]  if  w[j]  is nonzero,
  // and flag those elements of  w  by setting  indc[*] = marker.
  // To facilitate removal of computed zeros, we work backwards
  // through the elements of  v  and replace negligible new elements
  // by the current last element of  v  (which will always be in the
  // spot pointed to by the integer  last).
  // ------------------------------------------------------------------
  if (lenv == 0) goto L420;
  nw = 0;

  for (lv = lv2; lv >= lv1; --lv) {
    jv = indr[lv];
    lw = locc[jv];
    if (lw >= 0) {
      nw = nw + 1;
      indc[lw] = marker;
      a[lv] = a[lv] + wmult * a[lw];
      if (abs(a[lv]) <= small) {
        // Delete small element by moving the last element of  v.
        a[lv] = a[last];
        indr[lv] = indr[last];
        indr[last] = -1;
        last = last - 1;
      }
    }
  }

  // ------------------------------------------------------------------
  // If all elements of  w  have just been accessed, we are done.
  // Otherwise, see if there is enough room at the end of  v
  // to accommodate the fill-in.
  // ------------------------------------------------------------------
  if (nw == lenw) goto L500;
  if (atend) goto L420;
  l1 = last + 1;
  l2 = last + (lenw - nw);

  for (l = l1; l <= l2; ++l) {
    if (indr[l] >= 0) goto L400;
  }
  goto L420;

  // ------------------------------------------------------------------
  // We must move  v  to the end of storage.
  // ------------------------------------------------------------------
L400:
  atend = true;
  l1 = lv1;
  l2 = last;
  lenv = last - lv1 + 1;
  lv1 = lrow + 1;
  last = lrow + lenv;
  locr[iv] = lv1;

  for (l = l1; l <= l2; ++l) {
    lrow = lrow + 1;
    a[lrow] = a[l];
    indr[lrow] = indr[l];
    indr[l] = -1;
  }

  // ------------------------------------------------------------------
  // Now generate the fill-ins in  v
  // using the elements of  w  that were previously skipped.
  // ------------------------------------------------------------------
L420:
  for (lw = lw1; lw <= lw2; ++lw) {
    if (indc[lw] != marker) {
      last = last + 1;
      a[last] = wmult * a[lw];
      indr[last] = indr[lw];
    }
  }

  // ------------------------------------------------------------------
  // Reset the length of  v  and the total nonzeros in  U.
  // ------------------------------------------------------------------
L500:
  lenv = last - lv1 + 1;
  lenr[iv] = lenv;
  lenU = lenU + lenv;
  if (atend) lrow = last;
  if (!all_finite(&a[lv1], lenv)) nonfinite = true;
}

// Port of lusol7b.f: lu7bak.
// lu7bak  (Backward Sweep) updates the LU factorization  A = L*U
// when part of the column vector  c  is reduced to a multiple of
// a unit vector by a backward sweep of stabilized row operations
// of the form
//
//    LSWEEP * c  =  c[iw] * e(iw).
//
// Elements  ip[kfirst+1],  ip[kfirst+2],  ...,  ip[klast]  of  c
// are involved.  It is assumed that  (kfirst + 1) < klast.
// The matrices  L  and  U  are updated to become
//
//    L(new)  =  L * LSWEEP(inverse)    and    U(new)  =  LSWEEP * U
//
// where  ip * U(new) * iq  is upper triangular except for the
// row  iw = ip[klast].  The row permutation  ip  is updated
// accordingly.  The column permutation  iq  is not altered.
//
// Row  iw  is held in compact form like the other rows of  U.
//
// On entry, all elements of  locc  are assumed to be -1 (unmarked).
// On a successful exit (inform = 0) they will again be -1.
//
// -- Feb 1985: First version.
// 10 May 1988: First F77 version.
template <bool kGrow>
void lu7bak(Index m, Index n, Index kfirst, Index klast, const double* __restrict c, Index lena,
            Index* __restrict luparm, double* __restrict parmlu, Index& lenL, Index& lenU,
            Index& lrow, double* __restrict a, Index* __restrict indc, Index* __restrict indr,
            Index* __restrict ip, const Index* __restrict iq, Index* __restrict lenr,
            Index* __restrict locc, Index* __restrict locr, Index& inform, bool& nonfinite,
            Growth* g) {
  bool cmprss = false, first = false, swap = false;
  Index i = 0, ilast = 0, iv = 0, iw = 0, jdiag = 0, jw = 0, k = 0, l = 0, lenv = 0;
  Index lenw = 0, lfree = 0, lv1 = 0, lv2 = 0, lw = 0, lw1 = 0, lw2 = 0, minfre = 0;
  Index nfree = 0;
  double cv = 0, cw = 0, diag = 0, lmax = 0, small = 0, w = 0, wmult = 0;

  lmax = parmlu[1];
  small = parmlu[2];
  lfree = lena - lenL - 1;  // last free position before the L file
  iw = ip[klast];
  cw = c[iw];
  lenw = lenr[iw];

  // ==================================================================
  // Eliminate the nonzeros of  c  backwards.
  // ==================================================================
  first = true;

  for (k = klast - 1; k >= kfirst + 1; --k) {
    iv = ip[k];
    cv = c[iv];
    if (abs(cv) <= small) goto L500;

    // cv  has to be eliminated.

    cmprss = false;
    swap = false;

    // ---------------------------------------------------------------
    // Compress storage if necessary, so there will be room if
    // v  has to be moved to the end.  (If we waited until  v  is
    // actually moved, the markers on  w  would have to be reset.)
    // ---------------------------------------------------------------
    minfre = n + 1;
    nfree = lfree - lrow;
    if (nfree >= minfre) goto L200;
    // lusol7b.f calls lu1rec with the old 9-argument list (no ilast);
    // the call is made here with the current lu1rec argument list and
    // ilast is discarded.
    {
      Index delta = 0;
      if (!grow_before_compression<kGrow>(g, kGrowLu7bak, lfree + 1, minfre, m, lenr, a, indc,
                                           indr, lena, delta))
        goto L970;
      lfree += delta;
    }
    lu1rec(m, true, luparm, lrow, ilast, lena, a, indr, lenr, locr);
    cmprss = true;
    nfree = lfree - lrow;
    if (nfree < minfre) {
      // Grow: the L file, with the multipliers stored so far at lfree+1..,
      // moves to the end; the row file (and the markers on row iw) stays.
      const Index old_lena = lena;
      if (!grow_storage<kGrow>(g, kGrowLu7bak, lfree + 1, minfre - nfree, a, indc, indr, lena))
        goto L970;
      lfree += lena - old_lena;
      nfree = lfree - lrow;
    }

    // ---------------------------------------------------------------
    // We are about to set  v  =  v  +  ( - cv/cw ) * w.
    // See if rows  v  and  w  should be interchanged first.
    // ---------------------------------------------------------------
  L200:
    if (lmax * abs(cv) < abs(cw)) goto L210;
    if (lmax * abs(cw) < abs(cv)) goto L220;
    if (lenr[iv] < lenw) goto L220;

  L210:
    if (first || cmprss) goto L250;
    goto L300;

    // ---------------------------------------------------------------
    // Interchange rows  iv  and  iw.
    // ---------------------------------------------------------------
  L220:
    swap = true;
    i = iv;
    iv = iw;
    iw = i;
    w = cv;
    cv = cw;
    cw = w;
    ip[k] = iv;
    ip[klast] = iw;
    if (first || lenw == 0) goto L250;

    // Cancel the markers on the old row  iw (now iv). A compression
    // above has moved it: lusol7b.f uses the stale lw1..lw2 here.
    if (cmprss) {
      lw1 = locr[iv];
      lw2 = lw1 + lenw - 1;
    }
    for (l = lw1; l <= lw2; ++l) {
      jw = indr[l];
      locc[jw] = -1;
    }

    // ---------------------------------------------------------------
    // Set markers on the new row  iw.
    // This happens if  first,  cmprss,  or  swap.
    // ---------------------------------------------------------------
  L250:
    lenw = lenr[iw];
    if (lenw == 0) goto L300;
    lw1 = locr[iw];
    lw2 = lw1 + lenw - 1;

    for (lw = lw1; lw <= lw2; ++lw) {
      jw = indr[lw];
      locc[jw] = lw;
      indc[lw] = -1;  // not a marker (markers are positions k >= 0)
    }

    // ---------------------------------------------------------------
    // Form the multiplier and store it in the L file.
    // ---------------------------------------------------------------
  L300:
    first = false;
    wmult = -cv / cw;
    if (!is_finite(wmult)) nonfinite = true;  // (not in the reference)
    a[lfree] = wmult;
    indr[lfree] = iw;
    indc[lfree] = iv;
    lenL = lenL + 1;
    lfree = lfree - 1;

    // ---------------------------------------------------------------
    // Set  v  =  v  +  wmult * w.
    // ---------------------------------------------------------------
    if (lenw > 0) {
      lu7asv(m, n, iv, lenw, lw1, lw2, k, wmult, lena, luparm, parmlu, lenU, lrow, a, indc,
             indr, lenr, locc, locr, nonfinite);
    }

    // ---------------------------------------------------------------
    // If there was a swap, make sure the diagonal of  v  is first.
    // ---------------------------------------------------------------
    if (!swap) goto L500;
    lenv = lenr[iv];
    if (lenv == 0) goto L500;
    if (k >= n) goto L500;
    jdiag = iq[k];
    lv1 = locr[iv];
    lv2 = lv1 + lenv - 1;

    for (l = lv1; l <= lv2; ++l) {
      if (indr[l] == jdiag) goto L470;
    }
    goto L500;

  L470:
    indr[l] = indr[lv1];
    indr[lv1] = jdiag;
    diag = a[l];
    a[l] = a[lv1];
    a[lv1] = diag;
  L500:;
  }

  // ==================================================================
  // End of main elimination loop.
  // ==================================================================

  // Cancel the markers on  w,  unless they were never set.
  if (first || lenw == 0) goto L900;
  for (lw = lw1; lw <= lw2; ++lw) {
    jw = indr[lw];
    locc[jw] = -1;
  }

  // Successful update.
L900:
  inform = 0;
  goto L990;

  // Not enough storage.
L970:
  inform = 7;

  // Exit.
L990:
  return;
}

template void lu7bak<false>(Index, Index, Index, Index, const double* __restrict, Index,
                            Index* __restrict, double* __restrict, Index&, Index&, Index&,
                            double* __restrict, Index* __restrict, Index* __restrict,
                            Index* __restrict, const Index* __restrict, Index* __restrict,
                            Index* __restrict, Index* __restrict, Index&, bool&, Growth*);
template void lu7bak<true>(Index, Index, Index, Index, const double* __restrict, Index,
                           Index* __restrict, double* __restrict, Index&, Index&, Index&,
                           double* __restrict, Index* __restrict, Index* __restrict,
                           Index* __restrict, const Index* __restrict, Index* __restrict,
                           Index* __restrict, Index* __restrict, Index&, bool&, Growth*);

}  // namespace lusol::detail
