// SPDX-License-Identifier: MIT OR BSD-3-Clause
// Copyright (c) 2016 Systems Optimization Laboratory (LUSOL)
// Copyright (c) 2026 Grant Hecht (C++ port)
//
// Port of the factorization routines of lusol.f90 (lu1fac and its
// subsidiaries, "lusol1"). Printed output of the original is omitted.
#include "lusol_internal.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace lusol {

using detail::F1;
using namespace detail;  // the lu1* subsidiaries
using detail::kOne;
using detail::kZero;
using std::abs;
using std::max;
using std::min;

// Port of lusol.f90: lu1fac.
void lu1fac(Index m, Index n, Index nelem, Index lena, Index* __restrict luparm_,
            double* __restrict parmlu_, double* __restrict a_, Index* __restrict indc_,
            Index* __restrict indr_, Index* __restrict p_, Index* __restrict q_,
            Index* __restrict lenc_, Index* __restrict lenr_, Index* __restrict locc_,
            Index* __restrict locr_, Index* __restrict iploc_, Index* __restrict iqloc_,
            Index* __restrict ipinv_, Index* __restrict iqinv_, double* __restrict w_,
            Index& inform) {
  detail::check_lu1fac_args(m, n, nelem, lena, luparm_, parmlu_, a_, indc_, indr_, p_, q_,
                            lenc_, lenr_, locc_, locr_, iploc_, iqloc_, ipinv_, iqinv_, w_);
  F1 luparm{luparm_};
  F1 parmlu{parmlu_};
  F1 a{a_};
  F1 indc{indc_};
  F1 indr{indr_};
  F1 p{p_};
  F1 q{q_};
  F1 lenc{lenc_};
  F1 lenr{lenr_};
  F1 locc{locc_};
  F1 locr{locr_};
  F1 iqloc{iqloc_};

  Index i = 0, j = 0, jsing = 0, jumin = 0, k = 0, l = 0, l2 = 0, lena2 = 0, lenH = 0;
  Index lenL = 0, lenLk = 0, lenU = 0, lenUk = 0, lerr = 0, ll = 0, llsave = 0, lm = 0;
  Index lmaxr = 0, locH = 0, lPiv = 0, lrow = 0, ltopl = 0, lu = 0, mersum = 0;
  Index minlen = 0, ncp = 0, ndens1 = 0, ndens2 = 0, nLtri = 0, nmove = 0, nrank = 0;
  Index nsing = 0, numl0 = 0, numnz = 0, nslack = 0, nUtri = 0;
  bool keepLU = false, TCP = false, TPP = false, TRP = false, TSP = false;
  double Agrwth = 0, Akmax = 0, Amax = 0, DUmax = 0, DUmin = 0, growth = 0;
  double Lmax = 0, Ugrwth = 0, Umax = 0, small = 0;

  // Grab relevant input parameters.
  lPiv = luparm(6);
  keepLU = luparm(8) != 0;
  small = parmlu(3);  // Drop tolerance

  TPP = lPiv == 0;  // Threshold Partial   Pivoting (normal).
  TRP = lPiv == 1;  // Threshold Rook      Pivoting
  TCP = lPiv == 2;  // Threshold Complete  Pivoting.
  TSP = lPiv == 3;  // Threshold Symmetric Pivoting.

  // Initialize output parameters.
  inform = 0;
  minlen = nelem + 2 * (m + n);
  numl0 = 0;
  lenL = 0;
  lenU = 0;
  lrow = 0;
  mersum = 0;
  nUtri = m;
  nLtri = 0;
  ndens1 = 0;
  ndens2 = 0;
  nrank = 0;
  nsing = 0;
  jsing = 0;
  jumin = 0;
  nslack = 0;

  Amax = kZero;
  Lmax = kZero;
  Umax = kZero;
  DUmax = kZero;
  DUmin = kZero;
  Akmax = kZero;

  // Initialize workspace parameters.
  luparm(26) = 0;  // ncp

  // Not in the reference: a NaN or Inf among a(1:nelem) is rejected with
  // inform = 11 before the entries are touched. (In the reference such an
  // entry can reach the dense factorization, where jdamax then returns a
  // negative index that is used to subscript the matrix.) For finite
  // entries this test changes nothing.
  for (l = 1; l <= nelem; ++l) {
    if (!std::isfinite(a(l))) {
      inform = 11;
      goto L990;
    }
  }
  if (lena < minlen) goto L970;

  // Organize the aij's in a, indc, indr.
  // lu1or1 deletes small entries, tests for illegal i,j's,
  //        and counts the nonzeros in each row and column.
  // lu1or2 reorders the elements of A by columns.
  // lu1or3 uses the column list to test for duplicate entries
  //        (same indices i,j).
  // lu1or4 constructs a row list from the column list.
  lu1or1(m, n, nelem, lena, small, a_, indc_, indr_, lenc_, lenr_, Amax, numnz, lerr, inform);
  if (inform != 0) goto L930;

  lu1or2(n, numnz, lena, a_, indc_, indr_, lenc_, locc_);
  lu1or3(m, n, lena, indc_, lenc_, locc_, p_, lerr, inform);
  if (inform != 0) goto L940;

  lu1or4(m, n, numnz, lena, indc_, indr_, lenc_, lenr_, locc_, locr_);

  // Set up lists of rows and columns with equal numbers of nonzeros,
  // using indc(*) as workspace.
  lu1pq1(m, n, lenr_, p_, iploc_, ipinv_, &indc(numnz + 1));
  lu1pq1(n, m, lenc_, q_, iqloc_, iqinv_, &indc(numnz + 1));

  // For TCP, allocate Ha, Hj, Hk at the end of a, indc, indr.
  // Then compute the factorization  A = L*U.
  // 12 Dec 2015: lu1slk sets nslack.
  lu1slk(m, n, lena, q_, iqloc_, a_, indc_, locc_, nslack, w_);
  luparm(30) = nslack;

  lenH = 0;
  lena2 = 0;
  locH = 0;
  lmaxr = 0;

  if (TPP || TSP) {
    lenH = 1;
    lena2 = lena;
    locH = lena;
    lmaxr = 1;
  } else if (TRP) {
    lenH = 1;            // Dummy
    lena2 = lena - m;    // Reduced length of      a
    locH = lena;         // Dummy
    lmaxr = lena2 + 1;   // Start of Amaxr      in a
  } else if (TCP) {
    lenH = n;            // Length of heap
    lena2 = lena - lenH; // Reduced length of      a, indc, indr
    locH = lena2 + 1;    // Start of Ha, Hj, Hk in a, indc, indr
    lmaxr = 1;           // Dummy
  }

  detail::lu1fad(m, n, numnz, lena2, luparm_, parmlu_, a_, indc_, indr_, p_, q_, lenc_, lenr_,
                 locc_, locr_, iploc_, iqloc_, ipinv_, iqinv_, w_, lenH, &a(locH), &indc(locH),
                 &indr(locH), &a(lmaxr), inform, lenL, lenU, minlen, mersum, nUtri, nLtri,
                 ndens1, ndens2, nrank, nslack, Lmax, Umax, DUmax, DUmin, Akmax);

  luparm(16) = nrank;
  luparm(23) = lenL;
  if (inform == 7) goto L970;
  if (inform == 9) goto L985;
  if (inform == 10) goto L981;
  if (inform > 0) goto L980;

  if (keepLU) {
    // -----------------------------------------------------------------
    // The LU factors are at the top of a, indc, indr,
    // with the columns of L and the rows of U in the order
    //
    // ( free )   ... ( u3 ) ( l3 ) ( u2 ) ( l2 ) ( u1 ) ( l1 ).
    //
    // Starting with ( l1 ), we now pack the columns of L and the rows
    // of U into the order
    //
    // ( u1 ) ( u2 ) ( u3 ) ... ( free ) ... ( l3 ) ( l2 ) ( l1 ).
    //
    // As the columns of L are moved down, their lengths are stored in
    // the free array iqloc(*) (used as workspace).
    // -----------------------------------------------------------------
    lu = 0;
    ll = lena + 1;
    lm = lena2 + 1;
    // The factors end at lena2 (TRP and TCP keep workspace above it), so
    // the blocks not yet moved start at lm - lenL - lenU. lusol.f90 uses
    // ll - lenL - lenU, which is too high by lena - lena2.
    ltopl = lm - lenL - lenU;
    lrow = lenU;

    for (k = 1; k <= nrank; ++k) {
      i = p(k);
      lenUk = -lenr(i);
      lenr(i) = lenUk;
      j = q(k);
      lenLk = -lenc(j) - 1;
      if (lenLk > 0) {
        numl0 = numl0 + 1;
        iqloc(numl0) = lenLk;
      }

      if (lu + lenUk < ltopl) {
        // There is room to move ( uk ).  Just right-shift ( lk ).
        for (Index idummy = 1; idummy <= lenLk; ++idummy) {
          ll = ll - 1;
          lm = lm - 1;
          a(ll) = a(lm);
          indc(ll) = indc(lm);
          indr(ll) = indr(lm);
        }
      } else {
        // There is no room for ( uk ) yet.  We have to
        // right-shift the whole of the remaining LU file.
        // Note that ( uk ) ends up in the correct place.
        llsave = ll - lenLk;
        nmove = lm - ltopl;

        for (Index idummy = 1; idummy <= nmove; ++idummy) {
          ll = ll - 1;
          lm = lm - 1;
          a(ll) = a(lm);
          indc(ll) = indc(lm);
          indr(ll) = indr(lm);
        }
        ltopl = ll;
        ll = llsave;
        lm = ll;
      }

      // Left-shift ( uk ).
      locr(i) = lu + 1;
      l2 = lm - 1;
      lm = lm - lenUk;

      for (l = lm; l <= l2; ++l) {
        lu = lu + 1;
        a(lu) = a(l);
        indr(lu) = indr(l);
      }
    }

    // Save the lengths of the nontrivial columns of L,
    // and initialize locc(j) for the LU update routines.
    for (k = 1; k <= numl0; ++k) lenc(k) = iqloc(k);
    for (k = 1; k <= n; ++k) locc(k) = 0;

    // Rows in pivotal positions nrank+1..m hold no part of U. Their lenr
    // may still be negative (pivot rows of the dense LU, counted in lenU
    // but not moved above) or positive (rows never pivoted on); make them
    // empty. The row file ends at lu: a(lu+1..lrow) holds stale entries
    // that lu1rec would attach to the next row moved to the end of the
    // file. (Not in lusol.f90; see README, Differences from LUSOL.)
    for (k = nrank + 1; k <= m; ++k) {
      i = p(k);
      if (lenr(i) < 0) lenU = lenU + lenr(i);
      lenr(i) = 0;
    }
    lrow = lu;

    // Test for singularity.
    // lu6chk  sets  nsing, jsing, jumin, Lmax, Umax, DUmax, DUmin
    // (including entries from the dense LU).
    // inform = 1  if there are singularities (nsing gt 0).
    // 12 Dec 2015: nslack is now an input.
    detail::lu6chk(1, m, n, nslack, w_, lena, luparm_, parmlu_, a_, indc_, indr_, p_, q_,
                   lenc_, lenr_, locc_, locr_, inform);
    nsing = luparm(11);
    jsing = luparm(12);
    jumin = luparm(19);
    Lmax = parmlu(11);
    Umax = parmlu(12);
    DUmax = parmlu(13);
    DUmin = parmlu(14);
  } else {
    // keepLU = 0.  L and U were not kept, just the diagonals of U.
    // lu1fac will probably be called again soon with keepLU = .true.
    // 11 Mar 2001: lu6chk revised.  We can call it with keepLU = 0,
    //              but we want to keep Lmax, Umax from lu1fad.
    // 05 May 2002: Allow for TCP with new lu1DCP.  Diag(U) starts
    //              below lena2, not lena.  Need lena2 in next line.
    // 12 Dec 2015: nslack is now an input.
    detail::lu6chk(1, m, n, nslack, w_, lena2, luparm_, parmlu_, a_, indc_, indr_, p_, q_,
                   lenc_, lenr_, locc_, locr_, inform);
    nsing = luparm(11);
    jsing = luparm(12);
    jumin = luparm(19);
    DUmax = parmlu(13);
    DUmin = parmlu(14);
  }
  goto L990;

  // Error exits.
L930:
  inform = 3;
  goto L990;

L940:
  inform = 4;
  goto L990;

L970:
  inform = 7;
  goto L990;

L980:
  inform = 8;
  goto L990;

L981:
  inform = 10;
  goto L990;

L985:
  inform = 9;

  // Store output parameters.
L990:
  luparm(10) = inform;
  luparm(11) = nsing;
  luparm(12) = jsing;
  luparm(13) = minlen;
  luparm(15) = 0;
  luparm(16) = nrank;
  luparm(17) = ndens1;
  luparm(18) = ndens2;
  luparm(19) = jumin;
  luparm(20) = numl0;
  luparm(21) = lenL;
  luparm(22) = lenU;
  luparm(23) = lenL;
  luparm(24) = lenU;
  luparm(25) = lrow;
  luparm(27) = mersum;
  luparm(28) = nUtri;
  luparm(29) = nLtri;

  parmlu(10) = Amax;
  parmlu(11) = Lmax;
  parmlu(12) = Umax;
  parmlu(13) = DUmax;
  parmlu(14) = DUmin;
  parmlu(15) = Akmax;

  Agrwth = Akmax / (Amax + 1.0e-20);
  Ugrwth = Umax / (Amax + 1.0e-20);
  if (TPP) {
    growth = Ugrwth;
  } else {  // TRP or TCP or TSP
    growth = Agrwth;
  }
  parmlu(16) = growth;

  // The remaining statistics of the original (ncp, condU, dincr, avgmer,
  // nbump) are only printed there; they are not stored.
  (void)ncp;
  (void)l;
  (void)lerr;
}

namespace detail {

// Port of lusol.f90: lu1fad.
void lu1fad(Index m, Index n, Index nelem, Index lena, Index* __restrict luparm_,
            double* __restrict parmlu_, double* __restrict a_, Index* __restrict indc_,
            Index* __restrict indr_, Index* __restrict p_, Index* __restrict q_,
            Index* __restrict lenc_, Index* __restrict lenr_, Index* __restrict locc_,
            Index* __restrict locr_, Index* __restrict iploc_, Index* __restrict iqloc_,
            Index* __restrict ipinv_, Index* __restrict iqinv_, double* __restrict w_,
            Index lenH, double* Ha_, Index* Hj_, Index* Hk_, double* Amaxr_, Index& inform,
            Index& lenL, Index& lenU, Index& minlen, Index& mersum, Index& nUtri,
            Index& nLtri, Index& ndens1, Index& ndens2, Index& nrank, Index nslack,
            double& Lmax, double& Umax, double& DUmax, double& DUmin, double& Akmax) {
  (void)lenH;
  F1 luparm{luparm_};
  F1 parmlu{parmlu_};
  F1 a{a_};
  F1 indc{indc_};
  F1 indr{indr_};
  F1 q{q_};
  F1 lenc{lenc_};
  F1 lenr{lenr_};
  F1 locc{locc_};
  F1 locr{locr_};
  F1 iploc{iploc_};
  F1 iqloc{iqloc_};
  F1 w{w_};
  F1 Ha{Ha_};
  F1 Hj{Hj_};
  F1 Hk{Hk_};
  F1 Amaxr{Amaxr_};

  bool Utri = false, Ltri = false, spars1 = false, spars2 = false, dense = false;
  bool densLU = false, keepLU = false, TCP = false, TPP = false, TRP = false, TSP = false;
  double abest = 0, aijmax = 0, aijtol = 0, amax = 0, dens1 = 0, dens2 = 0, diag = 0;
  double Lij = 0, Ltol = 0, small = 0, Uspace = 0;
  Index Hlen = 0, Hlenin = 0, hops = 0, h = 0, i = 0, ibest = 0, ilast = 0, j = 0;
  Index jbest = 0, jlast = 0, lPiv = 0, k = 0, kbest = 0, kk = 0, kslack = 0, l = 0;
  Index last = 0, lc = 0, lc1 = 0, lcol = 0, lD = 0, ldiagU = 0, lenD = 0, leni = 0;
  Index lenj = 0, lfile = 0, lfirst = 0, lfree = 0, limit = 0, ll = 0, ll1 = 0, lpivc = 0;
  Index lpivc1 = 0, lpivc2 = 0, lpivr = 0, lpivr1 = 0, lpivr2 = 0, lq = 0, lq1 = 0;
  Index lq2 = 0, lr = 0, lr1 = 0, lrow = 0, ls = 0, lsave = 0, lu = 0, lu1 = 0, mark = 0;
  Index maxcol = 0, maxmn = 0, maxrow = 0, mbest = 0, melim = 0, minfre = 0, minmn = 0;
  Index mleft = 0, mrank = 0, ncold = 0, nelim = 0, nfill = 0, nfree = 0, nleft = 0;
  Index nrowd = 0, nrowu = 0, nsing = 0, nspare = 0, nzchng = 0, nzleft = 0;
  double v = 0;

  // Local work arrays: markc(n), markr(m) are automatic arrays of lu1fad
  // in the original and cols(n) one of lu1mxr. Only TRP uses them, so
  // they are allocated only then, once per factorization.
  std::vector<Index> markc_, markr_, cols_;

  maxcol = luparm(3);
  lPiv = luparm(6);
  keepLU = luparm(8) != 0;

  TPP = lPiv == 0;  // Threshold Partial   Pivoting (normal).
  TRP = lPiv == 1;  // Threshold Rook      Pivoting
  TCP = lPiv == 2;  // Threshold Complete  Pivoting.
  TSP = lPiv == 3;  // Threshold Symmetric Pivoting.

  densLU = false;
  maxrow = maxcol - 1;
  ilast = m;  // Assume row m is last in the row file.
  jlast = n;  // Assume col n is last in the col file.
  lfile = nelem;
  lrow = nelem;
  lcol = nelem;
  minmn = min(m, n);
  maxmn = max(m, n);
  nzleft = nelem;
  nspare = 1;

  ldiagU = 0;
  if (keepLU) {
    lu1 = lena + 1;
  } else {  // Store only the diagonals of U in the top of memory.
    ldiagU = lena - n;
    lu1 = ldiagU + 1;
  }

  Ltol = parmlu(1);
  small = parmlu(3);
  Uspace = parmlu(6);
  dens1 = parmlu(7);
  dens2 = parmlu(8);
  Utri = true;
  Ltri = false;
  spars1 = false;
  spars2 = false;
  dense = false;
  kslack = 0;  // 12 Dec 2015: Count slacks accepted during Utri.

  // Check parameters.
  Ltol = max(Ltol, 1.0001);
  dens1 = min(dens1, dens2);

  // Initialize output parameters.
  // lenL, lenU, minlen, mersum, nUtri, nLtri, ndens1, ndens2, nrank
  // are already initialized by lu1fac.
  lenL = 0;
  lenU = 0;
  minlen = 0;
  mersum = 0;
  nLtri = 0;
  nUtri = 0;
  ndens1 = 0;
  ndens2 = 0;
  nrank = 0;
  Lmax = kZero;
  Umax = kZero;
  DUmax = kZero;
  DUmin = 1.0e+20;
  if (nelem == 0) DUmin = kZero;
  Akmax = kZero;
  hops = 0;

  // More initialization.
  if (TPP || TSP) {  // Don't worry yet about lu1mxc.
    aijmax = kZero;
    aijtol = kZero;
    Hlen = 1;
  } else {  // TRP or TCP
    // Move biggest element to top of each column.
    // Set w(*) to mark slack columns (unit vectors).
    lu1mxc(1, n, q_, a_, indc_, lenc_, locc_);
  }

  if (TRP) {  // Find biggest element in each row.
    markc_.resize(static_cast<std::size_t>(n));
    markr_.resize(static_cast<std::size_t>(m));
    cols_.resize(static_cast<std::size_t>(n));
    mark = 0;
    lu1mxr(mark, 1, m, m, n, lena, inform, a_, indc_, lenc_, locc_, indr_, lenr_, locr_, p_,
           markc_.data(), markr_.data(), Amaxr_, cols_.data());
    if (inform > 0) goto L981;
  }

  if (TCP) {  // Set Ha(1:Hlen) = biggest element in each column,
              // Hj(1:Hlen) = corresponding column indices.
    Hlen = 0;
    for (kk = 1; kk <= n; ++kk) {
      Hlen = Hlen + 1;
      j = q(kk);
      if (lenc(j) > 0) {
        lc = locc(j);
        amax = abs(a(lc));
      } else {
        amax = kZero;
      }
      Ha(Hlen) = amax;
      Hj(Hlen) = j;
      Hk(j) = Hlen;
    }

    // Build the heap, creating new Ha, Hj and setting Hk(1:Hlen).
    Hbuild(Ha_, Hj_, Hk_, Hlen, Hlen, hops);
  }

  // ------------------------------------------------------------------
  // Start of main loop.
  // ------------------------------------------------------------------
  mleft = m + 1;
  nleft = n + 1;

  for (nrowu = 1; nrowu <= minmn; ++nrowu) {
    // mktime = (nrowu / ntime) + 4
    // eltime = (nrowu / ntime) + 9
    mleft = mleft - 1;
    nleft = nleft - 1;

    // Bail out if there are no nonzero rows left.
    if (iploc(1) > m) goto L900;

    // For TCP, the largest Aij is at the top of the heap.
    if (TCP) {
      aijmax = Ha(1);  // Marvelously easy !
      Akmax = max(Akmax, aijmax);
      aijtol = aijmax / Ltol;
    }

    // ===============================================================
    // Find a suitable pivot element.
    // ===============================================================
    if (Utri) {
      // ------------------------------------------------------------
      // So far all columns have had length 1.
      // We are still looking for the (backward) triangular part of A
      // that forms the first rows and columns of U.
      // ------------------------------------------------------------
      lq1 = iqloc(1);
      lq2 = n;
      if (m > 1) lq2 = iqloc(2) - 1;

      // 12 Dec 2015: Grab cols of length 1 that are slacks.
      if (kslack < nslack) {
        for (lq = lq1; lq <= lq2; ++lq) {
          j = q(lq);
          if (w(j) > kZero) {  // Accept a slack
            kslack = kslack + 1;
            jbest = j;
            lc = locc(jbest);
            ibest = indc(lc);
            abest = a(lc);
            mbest = 0;
            goto L300;
          }
        }
      } else if (kslack == nslack) {  // Maybe print msg
        kslack = nslack + 1;          // So print happens once
      }

      // All slacks have been grabbed.
      if (lq1 <= lq2) {  // There are more cols of length 1.
        if (TPP || TSP) {
          jbest = q(lq1);  // Grab the first one.
        } else {           // TRP or TCP    // Scan all columns of length 1.
          jbest = 0;

          for (lq = lq1; lq <= lq2; ++lq) {
            j = q(lq);
            lc = locc(j);
            amax = abs(a(lc));
            if (TRP) {
              i = indc(lc);
              aijtol = Amaxr(i) / Ltol;
            }

            if (amax >= aijtol) {
              jbest = j;
              goto L250;
            }
          }
        }

      L250:
        if (jbest > 0) {
          lc = locc(jbest);
          ibest = indc(lc);
          mbest = 0;
          goto L300;
        }
      }

      // This is the end of the U triangle.
      // We will not return to this part of the code.
      // TPP and TSP call lu1mxc for the first time
      // (to move biggest element to top of each column).
      Utri = false;
      Ltri = true;
      spars1 = true;
      nUtri = nrowu - 1;
      if (TPP || TSP) {
        lu1mxc(lq1, n, q_, a_, indc_, lenc_, locc_);
      }
    }

    if (spars1) {
      // ------------------------------------------------------------
      // Perform a Markowitz search.
      // Search cols of length 1, then rows of length 1,
      // then   cols of length 2, then rows of length 2, etc.
      // ------------------------------------------------------------
      if (TPP || TCP) {
        lu1mar(m, n, lena, maxmn, TCP, aijtol, Ltol, maxcol, maxrow, ibest, jbest, mbest, a_,
               indc_, indr_, p_, q_, lenc_, lenr_, locc_, locr_, iploc_, iqloc_);
      } else if (TRP) {
        lu1mRP(m, n, lena, maxmn, Ltol, maxcol, maxrow, ibest, jbest, mbest, a_, indc_, indr_,
               p_, q_, lenc_, lenr_, locc_, locr_, iploc_, iqloc_, Amaxr_);
      } else if (TSP) {
        lu1mSP(m, n, lena, maxmn, Ltol, maxcol, ibest, jbest, mbest, a_, indc_, q_, locc_,
               iqloc_);
        // No acceptable diagonal pivot: inform = 9, as documented and as in
        // the spars2 branch below. (lusol.f90 exits normally here and
        // lu1fac then reports success or rank deficiency with factors that
        // do not reproduce A.)
        if (ibest == 0) goto L985;
      }

      if (Ltri) {
        // So far all rows have had length 1.
        // We are still looking for the (forward) triangle of A
        // that forms the first rows and columns of L.
        if (mbest > 0) {
          Ltri = false;
          nLtri = nrowu - 1 - nUtri;
        }
      } else {  // See if what's left is as dense as dens1.
        if (static_cast<double>(nzleft) >=
            (dens1 * static_cast<double>(mleft)) * static_cast<double>(nleft)) {
          spars1 = false;
          spars2 = true;
          ndens1 = nleft;
          maxrow = 0;
        }
      }
    } else if (spars2 || dense) {
      // ------------------------------------------------------------
      // Perform a restricted Markowitz search,
      // looking at only the first maxcol columns.  (maxrow = 0.)
      // ------------------------------------------------------------
      if (TPP || TCP) {
        lu1mar(m, n, lena, maxmn, TCP, aijtol, Ltol, maxcol, maxrow, ibest, jbest, mbest, a_,
               indc_, indr_, p_, q_, lenc_, lenr_, locc_, locr_, iploc_, iqloc_);
      } else if (TRP) {
        lu1mRP(m, n, lena, maxmn, Ltol, maxcol, maxrow, ibest, jbest, mbest, a_, indc_, indr_,
               p_, q_, lenc_, lenr_, locc_, locr_, iploc_, iqloc_, Amaxr_);
      } else if (TSP) {
        lu1mSP(m, n, lena, maxmn, Ltol, maxcol, ibest, jbest, mbest, a_, indc_, q_, locc_,
               iqloc_);
        if (ibest == 0) goto L985;
      }

      // See if what's left is as dense as dens2.
      if (spars2) {
        if (static_cast<double>(nzleft) >=
            (dens2 * static_cast<double>(mleft)) * static_cast<double>(nleft)) {
          spars2 = false;
          dense = true;
          ndens2 = nleft;
          maxcol = 1;
        }
      }
    }

    // ---------------------------------------------------------------
    // See if we can finish quickly.
    // ---------------------------------------------------------------
    if (dense) {
      lenD = mleft * nleft;
      nfree = lu1 - 1;

      if (nfree >= 3 * lenD) {
        // There is room to treat the remaining matrix as
        // a dense matrix D.
        // We may have to compress the column file first.
        // 12 Nov 1999: D used to be put at the
        //              beginning of free storage (lD = lcol + 1).
        //              Now put it at the end     (lD = lu1 - lenD)
        //              so the left-shift in lu1ful will not
        //              involve overlapping storage
        //              (fatal with parallel dcopy).
        // 28 Sep 2015: Changed 2 * lenD to 3 * lenD to allow
        //              for the reduction in lu1ful.
        densLU = true;
        ndens2 = nleft;
        lD = lu1 - lenD;
        if (lcol >= lD) {
          lu1rec(n, true, luparm_, lcol, jlast, lena, a_, indc_, lenc_, locc_);
          lfile = lcol;
        }

        goto L900;
      }
    }

    // ===============================================================
    // The best  aij  has been found.
    // The pivot row  ibest  and the pivot column  jbest
    // Define a dense matrix  D  of size  nrowd  by  ncold.
    // ===============================================================
  L300:
    ncold = lenr(ibest);
    nrowd = lenc(jbest);
    melim = nrowd - 1;
    nelim = ncold - 1;
    mersum = mersum + mbest;
    lenL = lenL + melim;
    lenU = lenU + ncold;

    // ===============================================================
    // Allocate storage for the next column of  L  and next row of  U.
    // Initially the top of a, indc, indr are used as follows:
    //
    //            ncold       melim       ncold        melim
    //
    // a      |...........|...........|ujbest..ujn|li1......lim|
    //
    // indc   |...........|  lenr(i)  |  lenc(j)  |  markl(i)  |
    //
    // indr   |...........| iqloc(i)  |  jfill(j) |  ifill(i)  |
    //
    //       ^           ^             ^           ^            ^
    //       lfree   lsave             lu1         ll1          oldlu1
    //
    // Later the correct indices are inserted:
    //
    // indc   |           |           |           |i1........im|
    //
    // indr   |           |           |jbest....jn|ibest..ibest|
    //
    // ===============================================================
    if (keepLU) {
      // relax
    } else {
      // Always point to the top spot.
      // Only the current column of L and row of U will
      // take up space, overwriting the previous ones.
      lu1 = ldiagU + 1;
    }

    ll1 = lu1 - melim;
    lu1 = ll1 - ncold;
    lsave = lu1 - nrowd;
    lfree = lsave - ncold;

    // Make sure the column file has room.
    // Also force a compression if its length exceeds a certain limit.
    // Note: the original's real(lfile) has default (single) precision.
    limit = static_cast<Index>(Uspace * static_cast<double>(static_cast<float>(lfile))) + m + n +
            1000;
    minfre = ncold + melim;
    nfree = lfree - lcol;

    if (nfree < minfre || lcol > limit) {
      lu1rec(n, true, luparm_, lcol, jlast, lena, a_, indc_, lenc_, locc_);
      lfile = lcol;
      nfree = lfree - lcol;
      if (nfree < minfre) goto L970;
    }

    // Make sure the row file has room.
    minfre = melim + ncold;
    nfree = lfree - lrow;

    if (nfree < minfre || lrow > limit) {
      lu1rec(m, false, luparm_, lrow, ilast, lena, a_, indr_, lenr_, locr_);
      lfile = lrow;
      nfree = lfree - lrow;
      if (nfree < minfre) goto L970;
    }

    // ===============================================================
    // Move the pivot element to the front of its row
    // and to the top of its column.
    // ===============================================================
    lpivr = locr(ibest);
    lpivr1 = lpivr + 1;
    lpivr2 = lpivr + nelim;

    for (l = lpivr; l <= lpivr2; ++l) {
      if (indr(l) == jbest) break;
    }

    indr(l) = indr(lpivr);
    indr(lpivr) = jbest;

    lpivc = locc(jbest);
    lpivc1 = lpivc + 1;
    lpivc2 = lpivc + melim;

    for (l = lpivc; l <= lpivc2; ++l) {
      if (indc(l) == ibest) break;
    }

    indc(l) = indc(lpivc);
    indc(lpivc) = ibest;
    abest = a(l);
    a(l) = a(lpivc);
    a(lpivc) = abest;

    if (keepLU) {
      // relax
    } else {
      // Store just the diagonal of U, in natural order.
      // a(ldiagU + nrowu) = abest ! This was in pivot order.
      a(ldiagU + jbest) = abest;
    }

    // ==============================================================
    // Delete pivot col from heap.
    // Hk tells us where it is in the heap.
    // ==============================================================
    if (TCP) {
      kbest = Hk(jbest);
      Hlenin = Hlen;
      Hdelete(Ha_, Hj_, Hk_, Hlenin, Hlen, n, kbest, h);
      hops = hops + h;
    }

    // ===============================================================
    // Delete the pivot row from the column file
    // and store it as the next row of  U.
    // set  indr(lu) = 0     to initialize jfill ptrs on columns of D,
    //      indc(lu) = lenj  to save the original column lengths.
    // ===============================================================
    a(lu1) = abest;
    indr(lu1) = jbest;
    indc(lu1) = nrowd;
    lu = lu1;

    diag = abs(abest);
    Umax = max(Umax, diag);
    DUmax = max(DUmax, diag);
    DUmin = min(DUmin, diag);

    for (lr = lpivr1; lr <= lpivr2; ++lr) {
      lu = lu + 1;
      j = indr(lr);
      lenj = lenc(j);
      lenc(j) = lenj - 1;
      lc1 = locc(j);
      last = lc1 + lenc(j);

      for (l = lc1; l <= last; ++l) {
        if (indc(l) == ibest) break;
      }

      a(lu) = a(l);
      indr(lu) = 0;
      indc(lu) = lenj;
      Umax = max(Umax, abs(a(lu)));
      a(l) = a(last);
      indc(l) = indc(last);
      indc(last) = 0;  // Free entry
      if (j == jlast) lcol = lcol - 1;
    }

    // ===============================================================
    // Delete the pivot column from the row file
    // and store the nonzeros of the pivot column as the next column of L.
    // Set  indc(ll) = 0     to initialize markl(*) markers,
    //      indr(ll) = 0     to initialize ifill(*) row fill-in cntrs,
    //      indc(ls) = leni  to save the original row lengths,
    //      indr(ls) = iqloc(i)    to save parts of  iqloc(*),
    //      iqloc(i) = lsave - ls  to mark the row of D.
    // ===============================================================
    indc(lsave) = ncold;
    if (melim == 0) goto L700;

    ll = ll1 - 1;
    ls = lsave;
    abest = kOne / abest;

    for (lc = lpivc1; lc <= lpivc2; ++lc) {
      ll = ll + 1;
      ls = ls + 1;
      i = indc(lc);
      leni = lenr(i);
      lenr(i) = leni - 1;
      lr1 = locr(i);
      last = lr1 + lenr(i);

      for (l = lr1; l <= last; ++l) {
        if (indr(l) == jbest) break;
      }

      indr(l) = indr(last);
      indr(last) = 0;  // Free entry
      if (i == ilast) lrow = lrow - 1;

      a(ll) = -a(lc) * abest;
      Lij = abs(a(ll));
      Lmax = max(Lmax, Lij);

      indc(ll) = 0;
      indr(ll) = 0;
      indc(ls) = leni;
      indr(ls) = iqloc(i);
      iqloc(i) = lsave - ls;
    }

    // ===============================================================
    // Do the Gaussian elimination.
    // This involves adding a multiple of the pivot column
    // to all other columns in the pivot row.
    //
    // Sometimes more than one call to lu1gau is needed to allow
    // compression of the column file.
    // lfirst  says which column the elimination should start with.
    // minfre  is a bound on the storage needed for any one column.
    // lu      points to off-diagonals of u.
    // nfill   keeps track of pending fill-in in the row file.
    // ===============================================================
    if (nelim == 0) goto L700;
    lfirst = lpivr1;
    minfre = mleft + nspare;
    lu = 1;
    nfill = 0;

  L400:
    lu1gau(m, melim, ncold, nspare, small, lpivc1, lpivc2, lfirst, lpivr2, lfree, minfre, ilast,
           jlast, lrow, lcol, lu, nfill, a_, indc_, indr_, lenc_, lenr_, locc_, locr_, iqloc_,
           &a(ll1), &indc(ll1), &a(lu1), &indr(ll1), &indr(lu1));

    if (lfirst > 0) {
      // The elimination was interrupted.
      // Compress the column file and try again.
      // lfirst, lu and nfill have appropriate new values.
      lu1rec(n, true, luparm_, lcol, jlast, lena, a_, indc_, lenc_, locc_);
      lfile = lcol;
      lpivc = locc(jbest);
      lpivc1 = lpivc + 1;
      lpivc2 = lpivc + melim;
      nfree = lfree - lcol;
      if (nfree < minfre) goto L970;
      goto L400;
    }

    // ===============================================================
    // The column file has been fully updated.
    // Deal with any pending fill-in in the row file.
    // ===============================================================
    if (nfill > 0) {
      // Compress the row file if necessary.
      // lu1gau has set nfill to be the number of pending fill-ins
      // plus the current length of any rows that need to be moved.
      minfre = nfill;
      nfree = lfree - lrow;

      if (nfree < minfre) {
        lu1rec(m, false, luparm_, lrow, ilast, lena, a_, indr_, lenr_, locr_);
        lfile = lrow;
        lpivr = locr(ibest);
        lpivr1 = lpivr + 1;
        lpivr2 = lpivr + nelim;
        nfree = lfree - lrow;
        if (nfree < minfre) goto L970;
      }

      // Move rows that have pending fill-in to end of the row file.
      // Then insert the fill-in.
      lu1pen(m, melim, ncold, nspare, ilast, lpivc1, lpivc2, lpivr1, lpivr2, lrow, lenc_, lenr_,
             locc_, locr_, indc_, indr_, &indr(ll1), &indr(lu1));
    }

    // ===============================================================
    // Restore the saved values of  iqloc.
    // Insert the correct indices for the col of L and the row of U.
    // ===============================================================
  L700:
    lenr(ibest) = 0;
    lenc(jbest) = 0;

    ll = ll1 - 1;
    ls = lsave;

    for (lc = lpivc1; lc <= lpivc2; ++lc) {
      ll = ll + 1;
      ls = ls + 1;
      i = indc(lc);
      iqloc(i) = indr(ls);
      indc(ll) = i;
      indr(ll) = ibest;
    }

    lu = lu1 - 1;

    for (lr = lpivr; lr <= lpivr2; ++lr) {
      lu = lu + 1;
      indr(lu) = indr(lr);
    }

    // ===============================================================
    // Free the space occupied by the pivot row
    // and update the column permutation.
    // Then free the space occupied by the pivot column
    // and update the row permutation.
    //
    // nzchng is found in both calls to lu1pq2, but we use it only
    // after the second.
    // ===============================================================
    lu1pq2(ncold, nzchng, &indr(lpivr), &indc(lu1), lenc_, iqloc_, q_, iqinv_);
    lu1pq2(nrowd, nzchng, &indc(lpivc), &indc(lsave), lenr_, iploc_, p_, ipinv_);
    nzleft = nzleft + nzchng;

    // ===============================================================
    // lu1mxr resets Amaxr(i) in each modified row i.
    // lu1mxc moves the largest aij to the top of each modified col j.
    // 28 Jun 2002: Note that cols of L have an implicit diag of 1.0,
    //              so lu1mxr is called with ll1, not ll1+1, whereas
    //              lu1mxc is called with             lu1+1.
    // ===============================================================
    if (Utri && TPP) {
      // Relax -- we're not keeping big elements at the top yet.
    } else {
      if (TRP && melim > 0) {
        // 20 Dec 2015: Better not to use mark(:) = 0 here.
        mark = mark + 1;
        lu1mxr(mark, ll1, ll, m, n, lena, inform, a_, indc_, lenc_, locc_, indr_, lenr_, locr_,
               indc_, markc_.data(), markr_.data(), Amaxr_, cols_.data());
        if (inform > 0) goto L981;
      }

      if (nelim > 0) {
        lu1mxc(lu1 + 1, lu, indr_, a_, indc_, lenc_, locc_);

        if (TCP) {  // Update modified columns in heap
          for (kk = lu1 + 1; kk <= lu; ++kk) {
            j = indr(kk);
            k = Hk(j);
            if (lenc(j) > 0) {
              v = abs(a(locc(j)));  // Biggest aij in column j
            } else {
              v = kZero;
            }
            Hchange(Ha_, Hj_, Hk_, Hlen, n, k, v, j, h);
            hops = hops + h;
          }
        }
      }
    }

    // ===============================================================
    // Negate lengths of pivot row and column so they will be
    // eliminated during compressions.
    // ===============================================================
    lenr(ibest) = -ncold;
    lenc(jbest) = -nrowd;

    // Test for fatal bug: row or column lists overwriting L and U.
    if (lrow > lsave) goto L980;
    if (lcol > lsave) goto L980;

    // Reset the file lengths if pivot row or col was at the end.
    if (ibest == ilast) {
      lrow = locr(ibest);
    }

    if (jbest == jlast) {
      lcol = locc(jbest);
    }
  }
  // ------------------------------------------------------------------
  // End of main loop.
  // ------------------------------------------------------------------

  // ------------------------------------------------------------------
  // Normal exit.
  // Move empty rows and cols to the end of p, q.
  // Then finish with a dense LU if necessary.
  // ------------------------------------------------------------------
L900:
  inform = 0;
  lu1pq3(m, lenr_, p_, ipinv_, mrank);
  lu1pq3(n, lenc_, q_, iqinv_, nrank);
  nrank = min(mrank, nrank);

  if (densLU) {
    lu1ful(m, n, lena, lenD, lu1, TPP, mleft, nleft, nrank, nrowu, lenL, lenU, nsing, keepLU,
           small, a_, &a(lD), indc_, indr_, p_, q_, lenc_, lenr_, locc_, ipinv_, locr_);
    // 22 Nov 2000: ipinv, locr are workspace
  }

  minlen = lenL + lenU + 2 * (m + n);
  goto L990;

  // Not enough space free after a compression.
  // Set  minlen = an estimate of the necessary value of  lena.
L970:
  inform = 7;
  minlen = lena + lfile + 2 * (m + n);
  goto L990;

  // Fatal error.  This will never happen!
  // (Famous last words.)
L980:
  inform = 8;
  goto L990;

  // Fatal error from lu1mxr.
L981:
  inform = 10;
  goto L990;

  // Fatal error with TSP.  Diagonal pivot not found.
L985:
  inform = 9;

  // Exit.
L990:
  (void)hops;
  (void)nsing;
  (void)lsave;
  return;
}

// Port of lusol.f90: lu1gau.
// lu1gau does most of the work for each step of Gaussian elimination.
// A multiple of the pivot column is added to each other column j in the
// pivot row. The column list is fully updated. The row list is updated
// if there is room, but some fill-ins may remain, as indicated by
// ifill and jfill.
void lu1gau(Index m, Index melim, Index ncold, Index nspare, double small, Index lpivc1,
            Index lpivc2, Index& lfirst, Index lpivr2, Index lfree, Index minfre,
            Index& ilast, Index& jlast, Index& lrow, Index& lcol, Index& lu, Index& nfill,
            double* __restrict a_, Index* __restrict indc_, Index* __restrict indr_,
            Index* __restrict lenc_, Index* __restrict lenr_, Index* __restrict locc_,
            const Index* __restrict locr_, const Index* __restrict mark_,
            const double* __restrict al_, Index* __restrict markl_,
            const double* __restrict au_, Index* __restrict ifill_,
            Index* __restrict jfill_) {
  (void)ncold;
  F1 a{a_};
  F1 indc{indc_};
  F1 indr{indr_};
  F1 lenc{lenc_};
  F1 lenr{lenr_};
  F1 locc{locc_};
  F1 locr{locr_};
  F1 mark{mark_};
  F1 al{al_};
  F1 markl{markl_};
  F1 au{au_};
  F1 ifill{ifill_};
  F1 jfill{jfill_};

  bool atend = false;
  Index i = 0, j = 0, k = 0, l = 0, l1 = 0, l2 = 0, last = 0, lc = 0, lc1 = 0, lc2 = 0;
  Index leni = 0, lenj = 0, ll = 0, lr = 0, lr1 = 0, lrep = 0, ndone = 0, ndrop = 0;
  Index nfree = 0;
  double aij = 0, uj = 0;

  for (lr = lfirst; lr <= lpivr2; ++lr) {
    j = indr(lr);
    lenj = lenc(j);
    nfree = lfree - lcol;
    if (nfree < minfre) goto L900;

    // Inner loop to modify existing nonzeros in column j.
    // The 'do 440' loop includes code for TRP and TCP.
    // (All columns in the pivot row are updated.)
    lu = lu + 1;
    uj = au(lu);
    lc1 = locc(j);
    lc2 = lc1 + lenj - 1;
    atend = j == jlast;
    ndone = 0;
    if (lenj == 0) goto L500;

    ndrop = 0;

    for (l = lc1; l <= lc2; ++l) {
      i = indc(l);
      ll = -mark(i);
      if (ll > 0) {
        ndone = ndone + 1;
        markl(ll) = j;
        a(l) = a(l) + al(ll) * uj;
        if (abs(a(l)) <= small) {
          ndrop = ndrop + 1;
        }
      }
    }

    // ---------------------------------------------------------------
    // Remove any negligible modified nonzeros from both
    // the column file and the row file.
    // ---------------------------------------------------------------
    if (ndrop == 0) goto L500;
    k = lc1;

    for (l = lc1; l <= lc2; ++l) {
      i = indc(l);
      if (abs(a(l)) > small) {
        a(k) = a(l);
        indc(k) = i;
        k = k + 1;
        continue;
      }

      // Delete the nonzero from the row file.
      lenj = lenj - 1;
      lenr(i) = lenr(i) - 1;
      lr1 = locr(i);
      last = lr1 + lenr(i);

      for (lrep = lr1; lrep <= last; ++lrep) {
        if (indr(lrep) == j) break;
      }

      indr(lrep) = indr(last);
      indr(last) = 0;
      if (i == ilast) lrow = lrow - 1;
    }

    // Free the deleted elements from the column file.
    for (l = k; l <= lc2; ++l) {
      indc(l) = 0;
    }
    if (atend) lcol = k - 1;

    // ---------------------------------------------------------------
    // Deal with the fill-in in column j.
    // ---------------------------------------------------------------
  L500:
    if (ndone == melim) goto L590;

    // See if column j already has room for the fill-in.
    if (atend) goto L540;
    last = lc1 + lenj - 1;
    l1 = last + 1;
    l2 = last + (melim - ndone);
    // 27 May 1993: The following line is needed because l2 might
    //              exceed the right end of the column file.
    if (l2 >= lcol) goto L520;

    for (l = l1; l <= l2; ++l) {
      if (indc(l) != 0) goto L520;
    }
    goto L540;

    // We must move column j to the end of the column file.
    // First, leave some spare room at the end of the
    // current last column.
  L520:
    l1 = lcol + 1;
    l2 = lcol + nspare;

    for (l = l1; l <= l2; ++l) {
      indc(l) = 0;  // Spare space is free.
    }

    lcol = l2;
    atend = true;
    jlast = j;
    l1 = lc1;
    lc1 = lcol + 1;
    locc(j) = lc1;

    for (l = l1; l <= last; ++l) {
      lcol = lcol + 1;
      a(lcol) = a(l);
      indc(lcol) = indc(l);
      indc(l) = 0;  // Free space.
    }

    // ---------------------------------------------------------------
    // Inner loop for the fill-in in column j.
    // This is usually not very expensive.
    // ---------------------------------------------------------------
  L540:
    last = lc1 + lenj - 1;
    ll = 0;

    for (lc = lpivc1; lc <= lpivc2; ++lc) {
      ll = ll + 1;
      if (markl(ll) == j) continue;
      aij = al(ll) * uj;
      if (abs(aij) <= small) continue;
      lenj = lenj + 1;
      last = last + 1;
      a(last) = aij;
      i = indc(lc);
      indc(last) = i;
      leni = lenr(i);

      // Add 1 fill-in to row i if there is already room.
      // 98 Sep 25: In the following if/then we used to test
      //            lenr(i) > 0, but this doesn't work.
      l = locr(i) + leni;
      if (l < lrow && indr(l) <= 0) {
        indr(l) = j;
        lenr(i) = leni + 1;
      } else {
        // Row i does not have room for the fill-in.
        // Increment ifill(ll) to count how often this has
        // happened to row i.  Also, add m to the row index
        // indc(last) in column j to mark it as a fill-in that is
        // still pending.
        //
        // If this is the first pending fill-in for row i,
        // nfill includes the current length of row i
        // (since the whole row has to be moved later).
        //
        // If this is the first pending fill-in for column j,
        // jfill(lu) records the current length of column j
        // (to shorten the search for pending fill-ins later).
        if (ifill(ll) == 0) nfill = nfill + leni + nspare;
        if (jfill(lu) == 0) jfill(lu) = lenj;
        nfill = nfill + 1;
        ifill(ll) = ifill(ll) + 1;
        indc(last) = m + i;
      }
    }

    if (atend) lcol = last;

    // End loop for column j.  Store its final length.
  L590:
    lenc(j) = lenj;
  }

  // Successful completion.
  lfirst = 0;
  return;

  // Interruption.  We have to compress the column file.
L900:
  lfirst = lr;
}

// Port of lusol.f90: lu1mar.
// lu1mar uses a Markowitz criterion to select a pivot element for the
// next stage of a sparse LU factorization, subject to a Threshold
// Partial Pivoting stability criterion (TPP) that bounds the elements
// of L, or (TCP) Threshold Complete Pivoting.
void lu1mar(Index m, Index n, Index lena, Index maxmn, bool TCP, double aijtol, double Ltol,
            Index maxcol, Index maxrow, Index& ibest, Index& jbest, Index& mbest,
            const double* __restrict a_, const Index* __restrict indc_,
            const Index* __restrict indr_, const Index* __restrict p_,
            const Index* __restrict q_, const Index* __restrict lenc_,
            const Index* __restrict lenr_, const Index* __restrict locc_,
            const Index* __restrict locr_, const Index* __restrict iploc_,
            const Index* __restrict iqloc_) {
  (void)lena;
  F1 a{a_};
  F1 indc{indc_};
  F1 indr{indr_};
  F1 p{p_};
  F1 q{q_};
  F1 lenc{lenc_};
  F1 lenr{lenr_};
  F1 locc{locc_};
  F1 locr{locr_};
  F1 iploc{iploc_};
  F1 iqloc{iqloc_};

  Index i = 0, j = 0, kbest = 0, lc = 0, lc1 = 0, lc2 = 0, len1 = 0, lp = 0, lp1 = 0;
  Index lp2 = 0, lq = 0, lq1 = 0, lq2 = 0, lr = 0, lr1 = 0, lr2 = 0, merit = 0, ncol = 0;
  Index nrow = 0, nz = 0, nz1 = 0;
  double abest = 0, aij = 0, amax = 0, cmax = 0, lbest = 0;
  constexpr double gamma = 2.0;

  // gamma is "the" tolerance for 'large' elements: see the original.
  abest = kZero;
  lbest = kZero;
  ibest = 0;
  kbest = maxmn + 1;
  mbest = -1;
  ncol = 0;
  nrow = 0;
  nz1 = 0;

  for (nz = 1; nz <= maxmn; ++nz) {  // NZS
    // nz1    = nz - 1
    // if (mbest .le. nz1**2) go to 900
    if (kbest <= nz1) goto L_NZS_end;
    if (ibest > 0) {
      if (ncol >= maxcol) goto L200;
    }
    if (nz > m) goto L200;

    // ---------------------------------------------------------------
    // Search the set of columns of length  nz.
    // ---------------------------------------------------------------
    lq1 = iqloc(nz);
    lq2 = n;
    if (nz < m) lq2 = iqloc(nz + 1) - 1;

    for (lq = lq1; lq <= lq2; ++lq) {  // Cols
      ncol = ncol + 1;
      j = q(lq);
      lc1 = locc(j);
      lc2 = lc1 + nz1;
      amax = abs(a(lc1));

      // Test all aijs in this column.
      // amax is the largest element (the first in the column).
      // cmax is the largest multiplier if aij becomes pivot.
      if (TCP) {
        if (amax < aijtol) continue;  // Nothing in whole column
      }

      for (lc = lc1; lc <= lc2; ++lc) {  // Colj
        i = indc(lc);
        len1 = lenr(i) - 1;
        // merit  = nz1 * len1
        // if (merit > mbest) cycle Colj
        if (len1 > kbest) continue;

        // aij  has a promising merit.
        // Apply the stability test.
        // We require  aij  to be sufficiently large compared to
        // all other nonzeros in column  j.  This is equivalent
        // to requiring cmax to be bounded by Ltol.
        if (lc == lc1) {
          // This is the maximum element, amax.
          // Find the biggest element in the rest of the column
          // and hence get cmax.  We know cmax .le. 1, but
          // we still want it exactly in order to break ties.
          // 27 Apr 2002: Settle for cmax = 1.
          aij = amax;
          cmax = kOne;
        } else {
          // aij is not the biggest element, so cmax .ge. 1.
          // Bail out if cmax will be too big.
          aij = abs(a(lc));
          if (TCP) {  // Absolute test for Complete Pivoting
            if (aij < aijtol) continue;
          } else {  // TPP
            if (aij * Ltol < amax) continue;
          }
          cmax = amax / aij;
        }

        // aij  is big enough.  Its maximum multiplier is cmax.
        merit = nz1 * len1;
        if (merit == mbest) {
          // Break ties.
          // (Initializing mbest < 0 prevents getting here if
          // nothing has been found yet.)
          // In this version we minimize cmax
          // but if it is already small we maximize the pivot.
          if (lbest <= gamma && cmax <= gamma) {
            if (abest >= aij) continue;
          } else {
            if (lbest <= cmax) continue;
          }
        }

        // aij  is the best pivot so far.
        ibest = i;
        jbest = j;
        kbest = len1;
        mbest = merit;
        abest = aij;
        lbest = cmax;
        if (nz == 1) goto L_NZS_end;
      }  // Colj

      // Finished with that column.
      if (ibest > 0) {
        if (ncol >= maxcol) break;
      }
    }  // Cols

    // ---------------------------------------------------------------
    // Search the set of rows of length  nz.
    // ---------------------------------------------------------------
  L200:
    // if (mbest .le. nz*nz1) go to 900
    if (kbest <= nz) goto L_NZS_end;
    if (ibest > 0) {
      if (nrow >= maxrow) goto L290;
    }
    if (nz > n) goto L290;

    lp1 = iploc(nz);
    lp2 = m;
    if (nz < n) lp2 = iploc(nz + 1) - 1;

    for (lp = lp1; lp <= lp2; ++lp) {  // Rows
      nrow = nrow + 1;
      i = p(lp);
      lr1 = locr(i);
      lr2 = lr1 + nz1;

      for (lr = lr1; lr <= lr2; ++lr) {  // Rowi
        j = indr(lr);
        len1 = lenc(j) - 1;
        // merit  = nz1 * len1
        // if (merit > mbest) cycle Rowi
        if (len1 > kbest) continue;

        // aij  has a promising merit.
        // Find where  aij  is in column  j.
        lc1 = locc(j);
        lc2 = lc1 + len1;
        amax = abs(a(lc1));
        for (lc = lc1; lc <= lc2; ++lc) {
          if (indc(lc) == i) break;
        }

        // Apply the same stability test as above.
        aij = abs(a(lc));
        if (TCP) {  // Absolute test for Complete Pivoting
          if (aij < aijtol) continue;
        }

        if (lc == lc1) {
          // This is the maximum element, amax.
          // Find the biggest element in the rest of the column
          // and hence get cmax.  We know cmax .le. 1, but
          // we still want it exactly in order to break ties.
          // 27 Apr 2002: Settle for cmax = 1.
          cmax = kOne;
        } else {
          // aij is not the biggest element, so cmax .ge. 1.
          // Bail out if cmax will be too big.
          if (TCP) {
            // relax
          } else {
            if (aij * Ltol < amax) continue;
          }
          cmax = amax / aij;
        }

        // aij  is big enough.  Its maximum multiplier is cmax.
        merit = nz1 * len1;
        if (merit == mbest) {
          // Break ties as before.
          // (Initializing mbest < 0 prevents getting here if
          // nothing has been found yet.)
          if (lbest <= gamma && cmax <= gamma) {
            if (abest >= aij) continue;
          } else {
            if (lbest <= cmax) continue;
          }
        }

        // aij  is the best pivot so far.
        ibest = i;
        jbest = j;
        kbest = len1;
        mbest = merit;
        abest = aij;
        lbest = cmax;
        if (nz == 1) goto L_NZS_end;
      }  // Rowi

      // Finished with that row.
      if (ibest > 0) {
        if (nrow >= maxrow) break;
      }
    }  // Rows

    // See if it's time to quit.
  L290:
    if (ibest > 0) {
      if (nrow >= maxrow && ncol >= maxcol) goto L_NZS_end;
    }

    // Press on with next nz.
    nz1 = nz;
    if (ibest > 0) kbest = mbest / nz1;
  }  // NZS
L_NZS_end:;
}

// Port of lusol.f90: lu1mRP.
// lu1mRP uses a Markowitz criterion to select a pivot element for the
// next stage of a sparse LU factorization, subject to a Threshold Rook
// Pivoting stability criterion (TRP) that bounds the elements of L and U.
void lu1mRP(Index m, Index n, Index lena, Index maxmn, double Ltol, Index maxcol,
            Index maxrow, Index& ibest, Index& jbest, Index& mbest,
            const double* __restrict a_, const Index* __restrict indc_,
            const Index* __restrict indr_, const Index* __restrict p_,
            const Index* __restrict q_, const Index* __restrict lenc_,
            const Index* __restrict lenr_, const Index* __restrict locc_,
            const Index* __restrict locr_, const Index* __restrict iploc_,
            const Index* __restrict iqloc_, const double* __restrict Amaxr_) {
  (void)lena;
  F1 a{a_};
  F1 indc{indc_};
  F1 indr{indr_};
  F1 p{p_};
  F1 q{q_};
  F1 lenc{lenc_};
  F1 lenr{lenr_};
  F1 locc{locc_};
  F1 locr{locr_};
  F1 iploc{iploc_};
  F1 iqloc{iqloc_};
  F1 Amaxr{Amaxr_};

  Index i = 0, j = 0, kbest = 0, lc = 0, lc1 = 0, lc2 = 0, len1 = 0, lp = 0, lp1 = 0;
  Index lp2 = 0, lq = 0, lq1 = 0, lq2 = 0, lr = 0, lr1 = 0, lr2 = 0, merit = 0, ncol = 0;
  Index nrow = 0, nz = 0, nz1 = 0;
  double abest = 0, aij = 0, amax = 0, atoli = 0, atolj = 0;

  abest = kZero;
  ibest = 0;
  kbest = maxmn + 1;
  mbest = -1;
  ncol = 0;
  nrow = 0;
  nz1 = 0;

  for (nz = 1; nz <= maxmn; ++nz) {  // NZS
    if (kbest <= nz1) goto L_NZS_end;
    if (ibest > 0) {
      if (ncol >= maxcol) goto L200;
    }
    if (nz > m) goto L200;

    // ---------------------------------------------------------------
    // Search the set of columns of length  nz.
    // ---------------------------------------------------------------
    lq1 = iqloc(nz);
    lq2 = n;
    if (nz < m) lq2 = iqloc(nz + 1) - 1;

    for (lq = lq1; lq <= lq2; ++lq) {  // Cols
      ncol = ncol + 1;
      j = q(lq);
      lc1 = locc(j);
      lc2 = lc1 + nz1;
      amax = abs(a(lc1));
      atolj = amax / Ltol;  // Min size of pivots in col j

      // Test all aijs in this column.
      for (lc = lc1; lc <= lc2; ++lc) {  // Colj
        i = indc(lc);
        len1 = lenr(i) - 1;
        if (len1 > kbest) continue;

        // aij  has a promising merit.
        // Apply the Threshold Rook Pivoting stability test.
        // First we require aij to be sufficiently large
        // compared to other nonzeros in column j.
        // Then  we require aij to be sufficiently large
        // compared to other nonzeros in row    i.
        aij = abs(a(lc));
        if (aij < atolj) continue;
        if (aij * Ltol < Amaxr(i)) continue;

        // aij  is big enough.
        merit = nz1 * len1;
        if (merit == mbest) {
          // Break ties.
          // (Initializing mbest < 0 prevents getting here if
          // nothing has been found yet.)
          if (abest >= aij) continue;
        }

        // aij  is the best pivot so far.
        ibest = i;
        jbest = j;
        kbest = len1;
        mbest = merit;
        abest = aij;
        if (nz == 1) goto L_NZS_end;
      }  // Colj

      // Finished with that column.
      if (ibest > 0) {
        if (ncol >= maxcol) break;
      }
    }  // Cols

    // ---------------------------------------------------------------
    // Search the set of rows of length  nz.
    // ---------------------------------------------------------------
  L200:
    if (kbest <= nz) goto L_NZS_end;
    if (ibest > 0) {
      if (nrow >= maxrow) goto L290;
    }
    if (nz > n) goto L290;

    lp1 = iploc(nz);
    lp2 = m;
    if (nz < n) lp2 = iploc(nz + 1) - 1;

    for (lp = lp1; lp <= lp2; ++lp) {  // Rows
      nrow = nrow + 1;
      i = p(lp);
      lr1 = locr(i);
      lr2 = lr1 + nz1;
      atoli = Amaxr(i) / Ltol;  // Min size of pivots in row i

      for (lr = lr1; lr <= lr2; ++lr) {  // Rowi
        j = indr(lr);
        len1 = lenc(j) - 1;
        if (len1 > kbest) continue;

        // aij  has a promising merit.
        // Find where  aij  is in column j.
        lc1 = locc(j);
        lc2 = lc1 + len1;
        amax = abs(a(lc1));
        for (lc = lc1; lc <= lc2; ++lc) {
          if (indc(lc) == i) break;
        }

        // Apply the Threshold Rook Pivoting stability test.
        // First we require aij to be sufficiently large
        // compared to other nonzeros in row    i.
        // Then  we require aij to be sufficiently large
        // compared to other nonzeros in column j.
        aij = abs(a(lc));
        if (aij < atoli) continue;
        if (aij * Ltol < amax) continue;

        // aij  is big enough.
        merit = nz1 * len1;
        if (merit == mbest) {
          // Break ties as before.
          if (abest >= aij) continue;
        }

        // aij  is the best pivot so far.
        ibest = i;
        jbest = j;
        kbest = len1;
        mbest = merit;
        abest = aij;
        if (nz == 1) goto L_NZS_end;
      }  // Rowi

      // Finished with that row.
      if (ibest > 0) {
        if (nrow >= maxrow) break;
      }
    }  // Rows

    // See if it's time to quit.
  L290:
    if (ibest > 0) {
      if (nrow >= maxrow && ncol >= maxcol) goto L_NZS_end;
    }

    // Press on with next nz.
    nz1 = nz;
    if (ibest > 0) kbest = mbest / nz1;
  }  // NZS
L_NZS_end:;
}

// Port of lusol.f90: lu1mCP.
// Markowitz search with Threshold Complete Pivoting, with the columns
// searched in heap order. As in the reference, lu1fad does not call it
// (TCP uses lu1mar); it is kept for completeness.
void lu1mCP(Index m, Index n, Index lena, double aijtol, Index& ibest, Index& jbest,
            Index& mbest, const double* __restrict a_, const Index* __restrict indc_,
            const Index* __restrict indr_, const Index* __restrict lenc_,
            const Index* __restrict lenr_, const Index* __restrict locc_, Index Hlen,
            const double* __restrict Ha_, const Index* __restrict Hj_) {
  (void)m;
  (void)n;
  (void)lena;
  (void)indr_;
  F1 a{a_};
  F1 indc{indc_};
  F1 lenc{lenc_};
  F1 lenr{lenr_};
  F1 locc{locc_};
  F1 Ha{Ha_};
  F1 Hj{Hj_};

  Index i = 0, j = 0, kheap = 0, lc = 0, lc1 = 0, lc2 = 0, len1 = 0, lenj = 0, maxcol = 0;
  Index merit = 0, ncol = 0, nz1 = 0;
  double abest = 0, aij = 0, amax = 0, cmax = 0, lbest = 0;
  constexpr double gamma = 2.0;

  abest = kZero;
  lbest = kZero;
  ibest = 0;
  jbest = Hj(1);         // Column at the top of the heap
  lenj = lenc(jbest);
  mbest = lenj * Hlen;   // Bigger than any possible merit
  maxcol = 40;           // ??? Big question
  ncol = 0;              // No. of columns searched

  for (kheap = 1; kheap <= Hlen; ++kheap) {  // Cols
    amax = Ha(kheap);
    if (amax < aijtol) continue;

    ncol = ncol + 1;
    j = Hj(kheap);

    // Test all aijs in this column.
    // amax is the largest element (the first in the column).
    // cmax is the largest multiplier if aij becomes pivot.
    lenj = lenc(j);
    nz1 = lenj - 1;
    lc1 = locc(j);
    lc2 = lc1 + nz1;

    for (lc = lc1; lc <= lc2; ++lc) {  // Colj
      i = indc(lc);
      len1 = lenr(i) - 1;
      merit = nz1 * len1;
      if (merit > mbest) continue;

      // aij  has a promising merit.
      if (lc == lc1) {
        // This is the maximum element, amax.
        // Find the biggest element in the rest of the column
        // and hence get cmax.  We know cmax .le. 1, but
        // we still want it exactly in order to break ties.
        // 27 Apr 2002: Settle for cmax = 1.
        aij = amax;
        cmax = kOne;
      } else {
        // aij is not the biggest element, so cmax .ge. 1.
        // Bail out if cmax will be too big.
        aij = abs(a(lc));
        if (aij < aijtol) continue;
        cmax = amax / aij;
      }

      // aij  is big enough.  Its maximum multiplier is cmax.
      if (merit == mbest) {
        // Break ties.
        // (Initializing mbest "too big" prevents getting here if
        // nothing has been found yet.)
        // In this version we minimize cmax
        // but if it is already small we maximize the pivot.
        if (lbest <= gamma && cmax <= gamma) {
          if (abest >= aij) continue;
        } else {
          if (lbest <= cmax) continue;
        }
      }

      // aij  is the best pivot so far.
      ibest = i;
      jbest = j;
      mbest = merit;
      abest = aij;
      lbest = cmax;
      if (merit == 0) goto L_Cols_end;  // Col or row of length 1
    }  // Colj

    if (ncol >= maxcol) break;
  }  // Cols
L_Cols_end:;
}

// Port of lusol.f90: lu1mSP.
// Markowitz search for a diagonal pivot subject to a Threshold Symmetric
// Pivoting stability criterion (TSP) that restricts the search to
// diagonal elements and bounds the elements of L and U.
void lu1mSP(Index m, Index n, Index lena, Index maxmn, double Ltol, Index maxcol,
            Index& ibest, Index& jbest, Index& mbest, const double* __restrict a_,
            const Index* __restrict indc_, const Index* __restrict q_,
            const Index* __restrict locc_, const Index* __restrict iqloc_) {
  (void)lena;
  F1 a{a_};
  F1 indc{indc_};
  F1 q{q_};
  F1 locc{locc_};
  F1 iqloc{iqloc_};

  Index i = 0, j = 0, kbest = 0, lc = 0, lc1 = 0, lc2 = 0, lq = 0, lq1 = 0, lq2 = 0;
  Index merit = 0, ncol = 0, nz = 0, nz1 = 0;
  double abest = 0, aij = 0, amax = 0, atolj = 0;

  abest = kZero;
  ibest = 0;
  kbest = maxmn + 1;
  mbest = -1;
  ncol = 0;
  nz1 = 0;

  for (nz = 1; nz <= maxmn; ++nz) {  // NZS
    // nz1    = nz - 1
    // if (mbest <= nz1**2) exit NZS
    if (kbest <= nz1) goto L_NZS_end;
    if (ibest > 0) {
      if (ncol >= maxcol) goto L200;
    }
    if (nz > m) goto L200;

    // ---------------------------------------------------------------
    // Search the set of columns of length  nz.
    // ---------------------------------------------------------------
    lq1 = iqloc(nz);
    lq2 = n;
    if (nz < m) lq2 = iqloc(nz + 1) - 1;

    for (lq = lq1; lq <= lq2; ++lq) {  // Cols
      ncol = ncol + 1;
      j = q(lq);
      lc1 = locc(j);
      lc2 = lc1 + nz1;
      amax = abs(a(lc1));
      atolj = amax / Ltol;  // Min size of pivots in col j

      // Test all aijs in this column.
      // Ignore everything except the diagonal.
      for (lc = lc1; lc <= lc2; ++lc) {  // Colj
        i = indc(lc);
        if (i != j) continue;  // Skip off-diagonals.
        // merit  = nz1 * nz1
        // if (merit > mbest) cycle Colj
        if (nz1 > kbest) continue;

        // aij  has a promising merit.
        // Apply the Threshold Partial Pivoting stability test
        // (which is equivalent to Threshold Rook Pivoting for
        // symmetric matrices).
        // We require aij to be sufficiently large
        // compared to other nonzeros in column j.
        aij = abs(a(lc));
        if (aij < atolj) continue;

        // aij  is big enough.
        merit = nz1 * nz1;
        if (merit == mbest) {
          // Break ties.
          // (Initializing mbest < 0 prevents getting here if
          // nothing has been found yet.)
          if (abest >= aij) continue;
        }

        // aij  is the best pivot so far.
        ibest = i;
        jbest = j;
        kbest = nz1;
        mbest = merit;
        abest = aij;
        if (nz == 1) goto L_NZS_end;
      }  // Colj

      // Finished with that column.
      if (ibest > 0) {
        if (ncol >= maxcol) break;
      }
    }  // Cols

    // See if it's time to quit.
  L200:
    if (ibest > 0) {
      if (ncol >= maxcol) goto L_NZS_end;
    }

    // Press on with next nz.
    nz1 = nz;
    if (ibest > 0) kbest = mbest / nz1;
  }  // NZS
L_NZS_end:;
}

// Port of lusol.f90: lu1pen.
// lu1pen deals with pending fill-in in the row file.
void lu1pen(Index m, Index melim, Index ncold, Index nspare, Index& ilast, Index lpivc1,
            Index lpivc2, Index lpivr1, Index lpivr2, Index& lrow, Index* __restrict lenc_,
            Index* __restrict lenr_, const Index* __restrict locc_, Index* __restrict locr_,
            Index* __restrict indc_, Index* __restrict indr_, const Index* __restrict ifill_,
            const Index* __restrict jfill_) {
  (void)melim;
  (void)ncold;
  F1 lenc{lenc_};
  F1 lenr{lenr_};
  F1 locc{locc_};
  F1 locr{locr_};
  F1 indc{indc_};
  F1 indr{indr_};
  F1 ifill{ifill_};
  F1 jfill{jfill_};

  Index i = 0, j = 0, l = 0, l1 = 0, l2 = 0, last = 0, lc = 0, lc1 = 0, lc2 = 0, ll = 0;
  Index lr = 0, lr1 = 0, lr2 = 0, lu = 0;

  // Move the rows that have pending fill-in
  // to the end of the row file.
  // Leave spare room at the end of each moved row.
  ll = 0;

  for (lc = lpivc1; lc <= lpivc2; ++lc) {
    ll = ll + 1;
    if (ifill(ll) == 0) continue;

    // Another row has pending fill.
    // First, add some spare space at the end
    // of the current last row.
    l1 = lrow + 1;
    l2 = lrow + nspare;
    for (l = l1; l <= l2; ++l) {
      indr(l) = 0;
    }
    lrow = l2;

    // Now move row i to the end of the row file.
    i = indc(lc);
    ilast = i;
    lr1 = locr(i);
    lr2 = lr1 + lenr(i) - 1;
    locr(i) = lrow + 1;

    for (lr = lr1; lr <= lr2; ++lr) {
      lrow = lrow + 1;
      indr(lrow) = indr(lr);
      indr(lr) = 0;
    }

    lrow = lrow + ifill(ll);
  }

  // Scan all columns of  D  and insert the pending fill-in
  // into the row file.
  lu = 1;

  for (lr = lpivr1; lr <= lpivr2; ++lr) {
    lu = lu + 1;
    if (jfill(lu) == 0) continue;
    j = indr(lr);
    lc1 = locc(j) + jfill(lu) - 1;
    lc2 = locc(j) + lenc(j) - 1;

    for (lc = lc1; lc <= lc2; ++lc) {
      i = indc(lc) - m;
      if (i > 0) {
        indc(lc) = i;
        last = locr(i) + lenr(i);
        indr(last) = j;
        lenr(i) = lenr(i) + 1;
      }
    }
  }
}

// Port of lusol.f90: lu1mxc.
// lu1mxc  moves the largest element in each of columns q(k1:k2)
// to the top of its column.
// If k1 > k2, nothing happens.
// 13 Dec 2015: The original's handling of empty columns is kept:
//              nothing is moved and a(lc1) is not touched.
void lu1mxc(Index k1, Index k2, const Index* __restrict q_, double* __restrict a_,
            Index* __restrict indc_, const Index* __restrict lenc_,
            const Index* __restrict locc_) {
  F1 q{q_};
  F1 a{a_};
  F1 indc{indc_};
  F1 lenc{lenc_};
  F1 locc{locc_};

  Index i = 0, j = 0, k = 0, l = 0, lc = 0, lc1 = 0, lc2 = 0;
  double amax = 0;

  for (k = k1; k <= k2; ++k) {
    j = q(k);
    lc1 = locc(j);
    lc2 = lc1 + lenc(j) - 1;  // 13 Dec 2015: Allow for empty columns.
    amax = kZero;
    l = lc1;
    for (lc = lc1; lc <= lc2; ++lc) {
      if (amax < abs(a(lc))) {
        amax = abs(a(lc));
        l = lc;
      }
    }

    if (l > lc1) {
      amax = a(l);
      a(l) = a(lc1);
      a(lc1) = amax;
      i = indc(l);
      indc(l) = indc(lc1);
      indc(lc1) = i;
    }
  }
}

// Port of lusol.f90: lu1mxr.
// lu1mxr  finds the largest element in each of rows i = p(k1:k2)
// and stores it in each Amaxr(i).
// The nonzeros are stored column-wise in (a,indc,lenc,locc)
// and their structure is     row-wise    in (  indr,lenr,locr).
// If k1 > k2, nothing happens.
//
// The original declares cols(n) as a local automatic array; here the
// caller (lu1fad) passes it in as workspace so that no allocation
// happens per call.
void lu1mxr(Index mark, Index k1, Index k2, Index m, Index n, Index lena, Index& inform,
            const double* __restrict a_, const Index* __restrict indc_,
            const Index* __restrict lenc_, const Index* __restrict locc_,
            const Index* __restrict indr_, const Index* __restrict lenr_,
            const Index* __restrict locr_, const Index* __restrict p_,
            Index* __restrict markc_, Index* __restrict markr_, double* __restrict Amaxr_,
            Index* __restrict cols_) {
  (void)lena;
  F1 a{a_};
  F1 indc{indc_};
  F1 lenc{lenc_};
  F1 locc{locc_};
  F1 indr{indr_};
  F1 lenr{lenr_};
  F1 locr{locr_};
  F1 p{p_};
  F1 markc{markc_};
  F1 markr{markr_};
  F1 Amaxr{Amaxr_};
  F1 cols{cols_};

  Index i = 0, j = 0, k = 0, lc = 0, lc1 = 0, lc2 = 0, lr = 0, lr1 = 0, lr2 = 0, ncol = 0;

  inform = 0;
  if (mark == 0) {  // First call: Find Amaxr(1:m) for original A.
    for (k = 1; k <= m; ++k) markr(k) = 0;
    for (k = 1; k <= n; ++k) markc(k) = 0;
    for (k = 1; k <= m; ++k) Amaxr(k) = kZero;
    for (j = 1; j <= n; ++j) {
      lc1 = locc(j);
      lc2 = lc1 + lenc(j) - 1;
      for (lc = lc1; lc <= lc2; ++lc) {
        i = indc(lc);
        Amaxr(i) = max(Amaxr(i), abs(a(lc)));
      }
    }
  } else {  // Later calls: Find Amaxr(i) for rows i = p(k1:k2).
    ncol = 0;
    for (k = k1; k <= k2; ++k) {  // Search rows to find which cols are involved.
      i = p(k);
      markr(i) = mark;  // Mark this row
      Amaxr(i) = kZero;
      lr1 = locr(i);
      lr2 = lr1 + lenr(i) - 1;
      for (lr = lr1; lr <= lr2; ++lr) {  // Mark all unmarked cols in this row.
        j = indr(lr);                     // Build up a list of which ones they are.
        if (markc(j) != mark) {
          markc(j) = mark;
          ncol = ncol + 1;
          cols(ncol) = j;
        }
      }
    }

    for (k = 1; k <= ncol; ++k) {  // Search involved columns.
      j = cols(k);
      lc1 = locc(j);
      lc2 = lc1 + lenc(j) - 1;
      for (lc = lc1; lc <= lc2; ++lc) {
        i = indc(lc);
        if (markr(i) == mark) {
          Amaxr(i) = max(Amaxr(i), abs(a(lc)));
        }
      }
    }
  }
}

// Port of lusol.f90: lu1or1.
// lu1or1  organizes the elements of an  m by n  matrix  A  as
// follows.  On entry, the parallel arrays   a, indc, indr,
// contain  nelem  entries of the form     aij,    i,    j,
// in any order.  nelem  must be positive.
//
// Entries not larger than the input parameter  small  are treated as
// zero and removed from   a, indc, indr.  The remaining entries are
// defined to be nonzero.  numnz  returns the number of such nonzeros
// and  Amax  returns the magnitude of the largest nonzero.
// The arrays  lenc, lenr  return the number of nonzeros in each
// column and row of  A.
//
// inform = 0  on exit, except  inform = 1  if any of the indices in
// indc, indr  imply that the element  aij  lies outside the  m by n
// dimensions of  A.
void lu1or1(Index m, Index n, Index nelem, Index lena, double small, double* __restrict a_,
            Index* __restrict indc_, Index* __restrict indr_, Index* __restrict lenc_,
            Index* __restrict lenr_, double& Amax, Index& numnz, Index& lerr,
            Index& inform) {
  (void)lena;
  F1 a{a_};
  F1 indc{indc_};
  F1 indr{indr_};
  F1 lenc{lenc_};
  F1 lenr{lenr_};

  Index i = 0, j = 0, l = 0;

  for (i = 1; i <= m; ++i) lenr(i) = 0;
  for (j = 1; j <= n; ++j) lenc(j) = 0;

  lerr = 0;
  Amax = kZero;
  numnz = nelem;

  for (l = nelem; l >= 1; --l) {
    if (abs(a(l)) > small) {
      i = indc(l);
      j = indr(l);
      Amax = max(Amax, abs(a(l)));
      if (i < 1 || i > m) goto L910;
      if (j < 1 || j > n) goto L910;
      lenr(i) = lenr(i) + 1;
      lenc(j) = lenc(j) + 1;
    } else {
      // Replace a negligible element by last element.  Since
      // we are going backwards, we know the last element is ok.
      a(l) = a(numnz);
      indc(l) = indc(numnz);
      indr(l) = indr(numnz);
      numnz = numnz - 1;
    }
  }

  inform = 0;
  return;

L910:
  lerr = l;
  inform = 1;
}

// Port of lusol.f90: lu1or2.
// lu1or2  sorts a list of matrix elements  a(i,j)  into column
// order, given  numa  entries  a(i,j),  i,  j  in the parallel
// arrays  a, inum, jnum  respectively.  The matrix is assumed
// to have  n  columns and an arbitrary number of rows.
//
// On entry,  lenc(*)  must contain the length of each column.
//
// On exit,  a(*) and inum(*)  are sorted,  jnum(*) = 0,  and
// locc(j)  points to the start of column j.
//
// lu1or2  is derived from  mc20ad,  a routine in the Harwell
// Subroutine Library, author J. K. Reid.
void lu1or2(Index n, Index numa, Index lena, double* __restrict a_, Index* __restrict inum_,
            Index* __restrict jnum_, const Index* __restrict lenc_, Index* __restrict locc_) {
  (void)lena;
  F1 a{a_};
  F1 inum{inum_};
  F1 jnum{jnum_};
  F1 lenc{lenc_};
  F1 locc{locc_};

  Index i = 0, ice = 0, icep = 0, j = 0, ja = 0, jb = 0, jce = 0, jcep = 0, l = 0;
  double ace = 0, acep = 0;

  // Set  loc(j)  to point to the beginning of block  j.
  l = 1;
  for (j = 1; j <= n; ++j) {
    locc(j) = l;
    l = l + lenc(j);
  }

  // Sort the elements into column order.
  // The algorithm is an in-place sort and is of order  numa.
  for (i = 1; i <= numa; ++i) {
    // Establish the current entry.
    jce = jnum(i);
    if (jce == 0) continue;
    ace = a(i);
    ice = inum(i);
    jnum(i) = 0;

    // Chain from current entry.
    for (j = 1; j <= numa; ++j) {
      // The current entry is not in the correct position.
      // Determine where to store it.
      l = locc(jce);
      locc(jce) = locc(jce) + 1;

      // Save the contents of that location.
      acep = a(l);
      icep = inum(l);
      jcep = jnum(l);

      // Store current entry.
      a(l) = ace;
      inum(l) = ice;
      jnum(l) = 0;

      // If next current entry needs to be processed,
      // copy it into current entry.
      if (jcep == 0) break;
      ace = acep;
      ice = icep;
      jce = jcep;
    }
  }

  // Reset loc(j) to point to the start of column j.
  ja = 1;
  for (j = 1; j <= n; ++j) {
    jb = locc(j);
    locc(j) = ja;
    ja = jb;
  }
}

// Port of lusol.f90: lu1or3.
// lu1or3  looks for duplicate elements in an  m by n  matrix  A
// defined by the column list  indc, lenc, locc.
// iw  is used as a work vector of length  m.
void lu1or3(Index m, Index n, Index lena, const Index* __restrict indc_,
            const Index* __restrict lenc_, const Index* __restrict locc_,
            Index* __restrict iw_, Index& lerr, Index& inform) {
  (void)lena;
  F1 indc{indc_};
  F1 lenc{lenc_};
  F1 locc{locc_};
  F1 iw{iw_};

  Index i = 0, j = 0, l = 0, l1 = 0, l2 = 0;

  for (i = 1; i <= m; ++i) iw(i) = 0;
  lerr = 0;

  for (j = 1; j <= n; ++j) {
    if (lenc(j) > 0) {
      l1 = locc(j);
      l2 = l1 + lenc(j) - 1;

      for (l = l1; l <= l2; ++l) {
        i = indc(l);
        if (iw(i) == j) goto L910;
        iw(i) = j;
      }
    }
  }

  inform = 0;
  return;

L910:
  lerr = l;
  inform = 1;
}

// Port of lusol.f90: lu1or4.
// lu1or4     constructs a row list  indr, locr
// from a corresponding column list  indc, locc,
// given the lengths of both columns and rows in  lenc, lenr.
void lu1or4(Index m, Index n, Index nelem, Index lena, const Index* __restrict indc_,
            Index* __restrict indr_, const Index* __restrict lenc_,
            const Index* __restrict lenr_, const Index* __restrict locc_,
            Index* __restrict locr_) {
  (void)lena;
  F1 indc{indc_};
  F1 indr{indr_};
  F1 lenc{lenc_};
  F1 lenr{lenr_};
  F1 locc{locc_};
  F1 locr{locr_};

  Index i = 0, j = 0, l = 0, l1 = 0, l2 = 0, lr = 0;

  // Initialize  locr(i)  to point just beyond where the
  // last component of row  i  will be stored.
  l = 1;
  for (i = 1; i <= m; ++i) {
    l = l + lenr(i);
    locr(i) = l;
  }

  // By processing the columns backwards and decreasing  locr(i)
  // each time it is accessed, it will end up pointing to the
  // beginning of row  i  as required.
  l2 = nelem;
  j = n + 1;

  for (Index jdummy = 1; jdummy <= n; ++jdummy) {
    j = j - 1;
    if (lenc(j) > 0) {
      l1 = locc(j);
      for (l = l1; l <= l2; ++l) {
        i = indc(l);
        lr = locr(i) - 1;
        locr(i) = lr;
        indr(lr) = j;
      }
      l2 = l1 - 1;
    }
  }
}

// Port of lusol.f90: lu1pq1.
// lu1pq1  constructs a permutation  iperm  from the array  len.
//
// On entry:
// len(i)  holds the number of nonzeros in the i-th row (say)
//         of an m by n matrix.
// num(*)  can be anything (workspace).
//
// On exit:
// iperm   contains a list of row numbers in the order
//         rows of length 0,  rows of length 1,..., rows of length n.
// loc(nz) points to the first row containing  nz  nonzeros,
//         nz = 1, n.
// inv(i)  points to the position of row i within iperm(*).
void lu1pq1(Index m, Index n, const Index* __restrict len_, Index* __restrict iperm_,
            Index* __restrict loc_, Index* __restrict inv_, Index* __restrict num_) {
  F1 len{len_};
  F1 iperm{iperm_};
  F1 loc{loc_};
  F1 inv{inv_};
  F1 num{num_};

  Index i = 0, l = 0, nz = 0, nzero = 0;

  // Count the number of rows of each length.
  nzero = 0;
  for (nz = 1; nz <= n; ++nz) num(nz) = 0;
  for (nz = 1; nz <= n; ++nz) loc(nz) = 0;

  for (i = 1; i <= m; ++i) {
    nz = len(i);
    if (nz == 0) {
      nzero = nzero + 1;
    } else {
      num(nz) = num(nz) + 1;
    }
  }

  // Set starting locations for each length.
  l = nzero + 1;
  for (nz = 1; nz <= n; ++nz) {
    loc(nz) = l;
    l = l + num(nz);
    num(nz) = 0;
  }

  // Form the list.
  nzero = 0;
  for (i = 1; i <= m; ++i) {
    nz = len(i);
    if (nz == 0) {
      nzero = nzero + 1;
      iperm(nzero) = i;
    } else {
      l = loc(nz) + num(nz);
      iperm(l) = i;
      num(nz) = num(nz) + 1;
    }
  }

  // Define the inverse of iperm.
  for (l = 1; l <= m; ++l) {
    i = iperm(l);
    inv(i) = l;
  }
}

// Port of lusol.f90: lu1pq2.
// lu1pq2 frees the space occupied by the pivot row, and updates the
// column permutation q.
//
// Also used to free the pivot column and update the row perm p.
//
// nzpiv   (input)    is the length of the pivot row (or column).
// nzchng  (output)   is the net change in total nonzeros.
void lu1pq2(Index nzpiv, Index& nzchng, Index* __restrict indr_,
            const Index* __restrict lenold_, const Index* __restrict lennew_,
            Index* __restrict iqloc_, Index* __restrict q_, Index* __restrict iqinv_) {
  F1 indr{indr_};
  F1 lenold{lenold_};
  F1 lennew{lennew_};
  F1 iqloc{iqloc_};
  F1 q{q_};
  F1 iqinv{iqinv_};

  Index j = 0, jnew = 0, l = 0, lnew = 0, lr = 0, next = 0, nz = 0, nznew = 0;

  nzchng = 0;

  for (lr = 1; lr <= nzpiv; ++lr) {
    j = indr(lr);
    indr(lr) = 0;
    nz = lenold(lr);
    nznew = lennew(j);

    if (nz != nznew) {
      l = iqinv(j);
      nzchng = nzchng + (nznew - nz);

      // l above is the position of column j in q  (so j = q(l)).
      if (nz < nznew) {  // Column j has to move toward the end of q.
        do {
          next = nz + 1;
          lnew = iqloc(next) - 1;
          if (lnew != l) {
            jnew = q(lnew);
            q(l) = jnew;
            iqinv(jnew) = l;
          }
          l = lnew;
          iqloc(next) = lnew;
          nz = next;
        } while (nz < nznew);
      } else {  // Column j has to move toward the front of q.
        do {
          lnew = iqloc(nz);
          if (lnew != l) {
            jnew = q(lnew);
            q(l) = jnew;
            iqinv(jnew) = l;
          }
          l = lnew;
          iqloc(nz) = lnew + 1;
          nz = nz - 1;
        } while (nz > nznew);
      }

      q(lnew) = j;
      iqinv(j) = lnew;
    }
  }
}

// Port of lusol.f90: lu1pq3.
// lu1pq3  looks at the permutation  iperm(*)  and moves any entries
// to the end whose corresponding length  len(*)  is zero.
void lu1pq3(Index n, const Index* __restrict len_, Index* __restrict iperm_,
            Index* __restrict iw_, Index& nrank) {
  F1 len{len_};
  F1 iperm{iperm_};
  F1 iw{iw_};

  Index i = 0, k = 0, nzero = 0;

  nrank = 0;
  nzero = 0;

  for (k = 1; k <= n; ++k) {
    i = iperm(k);

    if (len(i) == 0) {
      nzero = nzero + 1;
      iw(nzero) = i;
    } else {
      nrank = nrank + 1;
      iperm(nrank) = i;
    }
  }

  for (k = 1; k <= nzero; ++k) {
    iperm(nrank + k) = iw(k);
  }
}

// Port of lusol.f90: lu1rec.
// lu1rec  recovers available space in the row file or column file
// (when reals is false or true respectively). On exit, ltop is the new
// length of the file and ilast is the last row (or column) moved.
// luparm(26) (ncp) is incremented.
void lu1rec(Index n, bool reals, Index* __restrict luparm_, Index& ltop, Index& ilast,
            Index lena, double* __restrict a_, Index* __restrict ind_,
            Index* __restrict lenc_, Index* __restrict locc_) {
  (void)lena;
  F1 luparm{luparm_};
  F1 a{a_};
  F1 ind{ind_};
  F1 lenc{lenc_};
  F1 locc{locc_};

  Index i = 0, k = 0, klast = 0, l = 0, leni = 0, nempty = 0;

  nempty = 0;

  for (i = 1; i <= n; ++i) {
    leni = lenc(i);
    if (leni > 0) {
      l = locc(i) + leni - 1;
      lenc(i) = ind(l);
      ind(l) = -(n + i);
    } else if (leni == 0) {
      nempty = nempty + 1;
    }
  }

  k = 0;
  klast = 0;  // Previous k
  ilast = 0;  // Last entry moved.

  for (l = 1; l <= ltop; ++l) {
    i = ind(l);
    if (i > 0) {
      k = k + 1;
      ind(k) = i;
      if (reals) a(k) = a(l);
    } else if (i < -n) {  // This is the end of entry  i.
      i = -(i + n);
      ilast = i;
      k = k + 1;
      ind(k) = lenc(i);
      if (reals) a(k) = a(l);
      locc(i) = klast + 1;
      lenc(i) = k - klast;
      klast = k;
    }
  }

  // Move any empty items to the end, adding 1 free entry for each.
  if (nempty > 0) {
    for (i = 1; i <= n; ++i) {
      if (lenc(i) == 0) {
        k = k + 1;
        locc(i) = k;
        ind(k) = 0;
        ilast = i;
      }
    }
  }

  luparm(26) = luparm(26) + 1;  // ncp

  // Return ilast in ltop.
  ltop = k;
}

// Port of lusol.f90: lu1slk.
// lu1slk  sets w(j) > 0 if column j is a unit vector.
// 21 Nov 2000: First version.  lu1fad needs it for TCP.
//              Note that w(*) is nominally an output parameter,
//              but for efficiency we use it as workspace.
// 12 Dec 2015: Only one slack per row is marked (markr(i) = i).
void lu1slk(Index m, Index n, Index lena, const Index* __restrict q_,
            const Index* __restrict iqloc_, const double* __restrict a_,
            const Index* __restrict indc_, const Index* __restrict locc_, Index& nslack,
            double* __restrict w_) {
  (void)lena;
  F1 q{q_};
  F1 iqloc{iqloc_};
  F1 a{a_};
  F1 indc{indc_};
  F1 locc{locc_};
  F1 w{w_};

  Index i = 0, j = 0, lc1 = 0, lq = 0, lq1 = 0, lq2 = 0;
  std::vector<Index> markr_(static_cast<std::size_t>(m), 0);
  F1 markr{markr_.data()};

  nslack = 0;
  for (j = 1; j <= n; ++j) w(j) = kZero;

  lq1 = iqloc(1);
  lq2 = n;
  if (m > 1) lq2 = iqloc(2) - 1;

  for (lq = lq1; lq <= lq2; ++lq) {
    j = q(lq);
    lc1 = locc(j);
    if (abs(a(lc1)) == kOne) {
      i = indc(lc1);
      if (markr(i) == 0) {
        nslack = nslack + 1;
        markr(i) = i;
        w(j) = kOne;
      }
    }
  }
}

// Column-major 1-based view of a Fortran array a(lda,*).
struct F2 {
  double* p;
  Index lda;
  double& operator()(Index i, Index j) const noexcept { return p[(i - 1) + (j - 1) * lda]; }
};

// x(1:len) = t*x(1:len)    (array statement of the original)
static inline void dense_scal(Index len, double t, double* __restrict x) {
  for (Index i = 0; i < len; ++i) x[i] = t * x[i];
}

// y(1:len) = t*x(1:len) + y(1:len)    (array statement of the original;
// x and y are distinct columns, which Fortran's array semantics guarantee)
static inline void dense_axpy(Index len, double t, const double* __restrict x,
                              double* __restrict y) {
  for (Index i = 0; i < len; ++i) y[i] = t * x[i] + y[i];
}

// Port of lusol.f90: lu1ful.
// lu1ful computes a dense (full) LU factorization of the
// mleft by nleft matrix that remains to be factored at the
// beginning of the nrowu-th pass through the main loop of lu1fad.
// d_ points into a_ (d = a(lD), lD = lu1 - lenD): after D is copied to
// a(1:lenD), the packed L and U can overwrite a(lD:lu1-1), read through d_, so
// a_ and d_ are not __restrict.
void lu1ful(Index m, Index n, Index lena, Index lenD, Index lu1, bool TPP, Index mleft,
            Index nleft, Index nrank, Index nrowu, Index& lenL, Index& lenU, Index& nsing,
            bool keepLU, double small, double* a_, double* d_,
            Index* __restrict indc_, Index* __restrict indr_, Index* __restrict p_,
            Index* __restrict q_, Index* __restrict lenc_, Index* __restrict lenr_,
            Index* __restrict locc_, Index* __restrict ipinv_, Index* __restrict ipvt_) {
  F1 a{a_};
  F1 d{d_};
  F1 indc{indc_};
  F1 indr{indr_};
  F1 p{p_};
  F1 q{q_};
  F1 lenc{lenc_};
  F1 lenr{lenr_};
  F1 locc{locc_};
  F1 ipinv{ipinv_};
  F1 ipvt{ipvt_};

  Index i = 0, ibest = 0, ipbase = 0, j = 0, jbest = 0, k = 0, l = 0, l1 = 0, l2 = 0;
  Index la = 0, lc = 0, lc1 = 0, lc2 = 0, ld = 0, ldbase = 0, ldiagU = 0, lkk = 0;
  Index lkn = 0, ll = 0, lq = 0, lu = 0, nrowd = 0, ncold = 0;
  double ai = 0, aj = 0;

  // If lu1pq3 moved any empty rows, reset ipinv = inverse of p.
  if (nrank < m) {
    for (l = 1; l <= m; ++l) {
      i = p(l);
      ipinv(i) = l;
    }
  }

  // ------------------------------------------------------------------
  // Copy the remaining matrix into the dense matrix D.
  // ------------------------------------------------------------------
  for (l = 1; l <= lenD; ++l) d(l) = kZero;
  ipbase = nrowu - 1;
  ldbase = 1 - nrowu;

  for (lq = nrowu; lq <= n; ++lq) {
    j = q(lq);
    lc1 = locc(j);
    lc2 = lc1 + lenc(j) - 1;

    for (lc = lc1; lc <= lc2; ++lc) {
      i = indc(lc);
      ld = ldbase + ipinv(i);
      d(ld) = a(lc);
    }

    ldbase = ldbase + mleft;
  }

  // ------------------------------------------------------------------
  // Call our favorite dense LU factorizer.
  // ------------------------------------------------------------------
  if (TPP) {
    lu1DPP(d_, mleft, mleft, nleft, small, nsing, ipvt_, &q(nrowu));
  } else {
    lu1DCP(d_, mleft, mleft, nleft, small, nsing, ipvt_, &q(nrowu));
  }

  // ------------------------------------------------------------------
  // Move D to the beginning of A,
  // and pack L and U at the top of a, indc, indr.
  // In the process, apply the row permutation to p.
  // lkk points to the diagonal of U.
  // ------------------------------------------------------------------
  for (l = 1; l <= lenD; ++l) a(l) = d(l);

  ldiagU = lena - n;
  lkk = 1;
  lkn = lenD - mleft + 1;
  lu = lu1;

  for (k = 1; k <= min(mleft, nleft); ++k) {
    l1 = ipbase + k;
    l2 = ipbase + ipvt(k);
    if (l1 != l2) {
      i = p(l1);
      p(l1) = p(l2);
      p(l2) = i;
    }
    ibest = p(l1);
    jbest = q(l1);

    if (keepLU) {
      // ===========================================================
      // Pack the next column of L.
      // ===========================================================
      la = lkk;
      ll = lu;
      nrowd = 1;

      for (i = k + 1; i <= mleft; ++i) {
        la = la + 1;
        ai = a(la);
        if (abs(ai) > small) {
          nrowd = nrowd + 1;
          ll = ll - 1;
          a(ll) = ai;
          indc(ll) = p(ipbase + i);
          indr(ll) = ibest;
        }
      }

      // ===========================================================
      // Pack the next row of U.
      // We go backwards through the row of D
      // so the diagonal ends up at the front of the row of U.
      // Beware -- the diagonal may be zero.
      // ===========================================================
      la = lkn + mleft;
      lu = ll;
      ncold = 0;

      for (j = nleft; j >= k; --j) {
        la = la - mleft;
        aj = a(la);
        if (abs(aj) > small || j == k) {
          ncold = ncold + 1;
          lu = lu - 1;
          a(lu) = aj;
          indr(lu) = q(ipbase + j);
        }
      }

      lenr(ibest) = -ncold;
      lenc(jbest) = -nrowd;
      lenL = lenL + nrowd - 1;
      lenU = lenU + ncold;
      lkn = lkn + 1;
    } else {
      // ===========================================================
      // Store just the diagonal of U, in natural order.
      // ===========================================================
      a(ldiagU + jbest) = a(lkk);
    }

    lkk = lkk + mleft + 1;
  }
}

// Port of lusol.f90: lu1DPP.
// lu1DPP factors a dense m x n matrix A by Gaussian elimination,
// using row interchanges for stability, as in dgefa from LINPACK.
// This version also uses column interchanges if all elements in a
// pivot column are smaller than (or equal to) "small".  Such columns
// are changed to zero and permuted to the right-hand end.
//
// As in LINPACK, ipvt(*) keeps track of pivot rows.
// Rows of U are interchanged, but we don't have to physically
// permute rows of L.  In contrast, column interchanges are applied
// directly to the columns of both L and U, and to the column
// permutation vector q(*).
void lu1DPP(double* __restrict a_, Index lda, Index m, Index n, double small, Index& nsing,
            Index* __restrict ipvt_, Index* __restrict q_) {
  F2 a{a_, lda};
  F1 ipvt{ipvt_};
  F1 q{q_};

  Index i = 0, j = 0, k = 0, kp1 = 0, l = 0, last = 0, lencol = 0, rankU = 0;
  double t = 0;

  rankU = 0;
  k = 1;
  last = n;

  // ------------------------------------------------------------------
  // Start of elimination loop.
  // ------------------------------------------------------------------
L10:
  kp1 = k + 1;
  lencol = m - k + 1;

  // Find l, the pivot row.
  l = jdamax(lencol, &a(k, k), 1) + k - 1;
  ipvt(k) = l;

  if (abs(a(l, k)) <= small) {
    // ===============================================================
    // Do column interchange, changing old pivot column to zero.
    // Reduce "last" and try again with same k.
    // ===============================================================
    j = q(last);
    q(last) = q(k);
    q(k) = j;

    for (i = 1; i <= k - 1; ++i) {
      t = a(i, last);
      a(i, last) = a(i, k);
      a(i, k) = t;
    }

    for (i = k; i <= m; ++i) {
      t = a(i, last);
      a(i, last) = kZero;
      a(i, k) = t;
    }

    last = last - 1;
    if (k <= last) goto L10;
  } else {
    rankU = rankU + 1;
    if (k < m) {
      // ============================================================
      // Do row interchange if necessary.
      // ============================================================
      if (l != k) {
        t = a(l, k);
        a(l, k) = a(k, k);
        a(k, k) = t;
      }

      // ============================================================
      // Compute multipliers.
      // Do row elimination with column indexing.
      // ============================================================
      t = -kOne / a(k, k);
      dense_scal(m - kp1 + 1, t, &a(kp1, k));

      for (j = kp1; j <= last; ++j) {
        t = a(l, j);
        if (l != k) {
          a(l, j) = a(k, j);
          a(k, j) = t;
        }
        dense_axpy(m - kp1 + 1, t, &a(kp1, k), &a(kp1, j));
      }

      k = k + 1;
      if (k <= last) goto L10;
    }
  }

  // Set ipvt(*) for singular rows.
  for (k = last + 1; k <= m; ++k) {
    ipvt(k) = k;
  }

  nsing = n - rankU;
}

// Port of lusol.f90: lu1DCP.
// lu1DCP factors a dense m x n matrix A by Gaussian elimination,
// using Complete Pivoting (row and column interchanges) for stability.
// This version also uses column interchanges if all elements in a
// pivot column are smaller than (or equal to) "small".  Such columns
// are changed to zero and permuted to the right-hand end.
//
// As in LINPACK's dgefa, ipvt(*) keeps track of pivot rows.
// Rows of U are interchanged, but we don't have to physically
// permute rows of L.  In contrast, column interchanges are applied
// directly to the columns of both L and U, and to the column
// permutation vector q(*).
void lu1DCP(double* __restrict a_, Index lda, Index m, Index n, double small, Index& nsing,
            Index* __restrict ipvt_, Index* __restrict q_) {
  F2 a{a_, lda};
  F1 ipvt{ipvt_};
  F1 q{q_};

  double aijmax = 0, ajmax = 0, t = 0;
  Index i = 0, imax = 0, j = 0, jlast = 0, jmax = 0, jnew = 0, k = 0, kp1 = 0, l = 0;
  Index last = 0, lencol = 0, rankU = 0;

  rankU = 0;
  lencol = m + 1;
  last = n;

  // -----------------------------------------------------------------
  // Start of elimination loop.
  // -----------------------------------------------------------------
  for (k = 1; k <= n; ++k) {
    kp1 = k + 1;
    lencol = lencol - 1;

    // Find the biggest aij in row imax and column jmax.
    aijmax = kZero;
    imax = k;
    jmax = k;
    jlast = last;

    for (j = k; j <= jlast; ++j) {
    L10:
      l = jdamax(lencol, &a(k, j), 1) + k - 1;
      ajmax = abs(a(l, j));

      if (ajmax <= small) {
        // ========================================================
        // Do column interchange, changing old column to zero.
        // Reduce  "last"  and try again with same j.
        // ========================================================
        jnew = q(last);
        q(last) = q(j);
        q(j) = jnew;

        for (i = 1; i <= k - 1; ++i) {
          t = a(i, last);
          a(i, last) = a(i, j);
          a(i, j) = t;
        }

        for (i = k; i <= m; ++i) {
          t = a(i, last);
          a(i, last) = kZero;
          a(i, j) = t;
        }

        last = last - 1;
        if (j <= last) goto L10;  // repeat
        goto L200;                // break
      }

      // Check if this column has biggest aij so far.
      if (aijmax < ajmax) {
        aijmax = ajmax;
        imax = l;
        jmax = j;
      }

      if (j >= last) goto L200;  // break
    }

  L200:
    ipvt(k) = imax;

    // 21 Dec 2015: Exit if aijmax is essentially zero.
    if (aijmax <= small) goto L500;
    rankU = rankU + 1;

    if (jmax != k) {  // Do column interchange (k and jmax).
      jnew = q(jmax);
      q(jmax) = q(k);
      q(k) = jnew;

      for (i = 1; i <= m; ++i) {
        t = a(i, jmax);
        a(i, jmax) = a(i, k);
        a(i, k) = t;
      }
    }

    if (k < m) {  // Do row interchange if necessary.
      t = a(imax, k);
      if (imax != k) {
        a(imax, k) = a(k, k);
        a(k, k) = t;
      }

      // ===========================================================
      // Compute multipliers.
      // Do row elimination with column indexing.
      // ===========================================================
      t = -kOne / t;
      dense_scal(m - kp1 + 1, t, &a(kp1, k));

      for (j = kp1; j <= last; ++j) {
        t = a(imax, j);
        if (imax != k) {
          a(imax, j) = a(k, j);
          a(k, j) = t;
        }
        dense_axpy(m - kp1 + 1, t, &a(kp1, k), &a(kp1, j));
      }
    } else {
      goto L500;  // break
    }

    if (k >= last) goto L500;  // break
  }

  // Set ipvt(*) for singular rows.
L500:
  for (k = last + 1; k <= m; ++k) {
    ipvt(k) = k;
  }

  nsing = n - rankU;
}

// Port of lusol.f90: jdamax (a private function of the module).
// Like the BLAS idamax, but returns -ix if a NaN or Inf is met.
Index jdamax(Index n, const double* __restrict x_, Index incx) {
  F1 x{x_};
  Index i = 0, ix = 0, kmax = 0;
  double dmax = 0, xi = 0;
  constexpr double realmax = std::numeric_limits<double>::max();

  if (n < 1) {
    return 0;
  }

  dmax = kZero;
  ix = 1;
  kmax = 1;

  for (i = 1; i <= n; ++i) {
    xi = abs(x(ix));
    if (xi <= realmax) {  // false if xi = Nan or Inf
      if (dmax < xi) {
        dmax = xi;
        kmax = ix;
      }
    } else {
      return -ix;
    }
    ix = ix + incx;
  }

  return kmax;
}

// ---------------------------------------------------------------------
// Heap routines (lusol2 in the f77 distribution; part of lusol.f90).
// A heap is defined by (Ha, Hj, Hk): Ha(k) is the value of node k,
// Hj(k) its key and Hk(j) the node holding key j. Ha(1) is the largest.
// ---------------------------------------------------------------------

// Port of lusol.f90: Hbuild.
// Hbuild initializes the heap by inserting each element of Ha.
void Hbuild(double* __restrict Ha_, Index* __restrict Hj_, Index* __restrict Hk_, Index N,
            Index Nk, Index& hops) {
  F1 Ha{Ha_};
  F1 Hj{Hj_};
  Index h = 0, jv = 0, k = 0, kk = 0, Nkk = 0;
  double v = 0;

  Nkk = Nk;
  hops = 0;
  for (k = 1; k <= N; ++k) {
    kk = k;
    v = Ha(k);
    jv = Hj(k);
    Hinsert(Ha_, Hj_, Hk_, kk, Nkk, v, jv, h);
    hops = hops + h;
  }
}

// Port of lusol.f90: Hchange.
// Hchange changes Ha(k) to v in heap of length N.
void Hchange(double* __restrict Ha_, Index* __restrict Hj_, Index* __restrict Hk_, Index N,
             Index Nk, Index k, double v, Index jv, Index& hops) {
  F1 Ha{Ha_};
  F1 Hj{Hj_};
  F1 Hk{Hk_};
  Index kx = 0, Nx = 0, Nkx = 0;
  double v1 = 0;

  Nx = N;
  Nkx = Nk;
  kx = k;
  v1 = Ha(k);
  Ha(k) = v;
  Hj(k) = jv;
  Hk(jv) = k;
  if (v1 < v) {
    Hup(Ha_, Hj_, Hk_, Nx, Nkx, kx, hops);
  } else {
    Hdown(Ha_, Hj_, Hk_, Nx, Nkx, kx, hops);
  }
}

// Port of lusol.f90: Hdelete.
// Hdelete deletes Ha(k) from heap of length N.
void Hdelete(double* __restrict Ha_, Index* __restrict Hj_, Index* __restrict Hk_, Index Nin,
             Index& N, Index Nk, Index k, Index& hops) {
  (void)Nin;
  F1 Ha{Ha_};
  F1 Hj{Hj_};
  Index jv = 0, kx = 0, Nkx = 0, Nx = 0;
  double v = 0;

  kx = k;
  Nkx = Nk;
  Nx = N;
  v = Ha(N);
  jv = Hj(N);
  N = N - 1;
  hops = 0;
  if (k <= N) {
    Hchange(Ha_, Hj_, Hk_, Nx, Nkx, kx, v, jv, hops);
  }
}

// Port of lusol.f90: Hdown.
// Hdown  updates heap by moving down tree from node k.
void Hdown(double* __restrict Ha_, Index* __restrict Hj_, Index* __restrict Hk_, Index N,
           Index Nk, Index kk, Index& hops) {
  (void)Nk;
  F1 Ha{Ha_};
  F1 Hj{Hj_};
  F1 Hk{Hk_};
  Index j = 0, jj = 0, jv = 0, k = 0, N2 = 0;
  double v = 0;

  k = kk;
  hops = 0;
  v = Ha(k);
  jv = Hj(k);
  N2 = N / 2;

  for (;;) {
    if (k > N2) break;
    hops = hops + 1;
    j = k + k;
    if (j < N) {
      if (Ha(j) < Ha(j + 1)) j = j + 1;
    }
    if (v >= Ha(j)) break;
    Ha(k) = Ha(j);
    jj = Hj(j);
    Hj(k) = jj;
    Hk(jj) = k;
    k = j;
  }

  Ha(k) = v;
  Hj(k) = jv;
  Hk(jv) = k;
}

// Port of lusol.f90: Hinsert.
// Hinsert inserts (v,jv) into heap of length N-1
// to make heap of length N.
void Hinsert(double* __restrict Ha_, Index* __restrict Hj_, Index* __restrict Hk_, Index& N,
             Index Nk, double v, Index jv, Index& hops) {
  F1 Ha{Ha_};
  F1 Hj{Hj_};
  F1 Hk{Hk_};
  Index kk = 0, Nkk = 0, Nnew = 0;

  Nnew = N;
  Nkk = Nk;
  kk = Nnew;
  Ha(Nnew) = v;
  Hj(Nnew) = jv;
  Hk(jv) = Nnew;
  Hup(Ha_, Hj_, Hk_, Nnew, Nkk, kk, hops);
}

// Port of lusol.f90: Hup.
// Hup updates heap by moving up tree from node k.
void Hup(double* __restrict Ha_, Index* __restrict Hj_, Index* __restrict Hk_, Index N,
         Index Nk, Index kk, Index& hops) {
  (void)N;
  (void)Nk;
  F1 Ha{Ha_};
  F1 Hj{Hj_};
  F1 Hk{Hk_};
  Index j = 0, jv = 0, k = 0, k2 = 0;
  double v = 0;

  k = kk;
  hops = 0;
  v = Ha(k);
  jv = Hj(k);

  for (;;) {
    if (k < 2) break;
    k2 = k / 2;
    if (v < Ha(k2)) break;
    hops = hops + 1;
    Ha(k) = Ha(k2);
    j = Hj(k2);
    Hj(k) = j;
    Hk(j) = k;
    k = k2;
  }

  Ha(k) = v;
  Hj(k) = jv;
  Hk(jv) = k;
}

}  // namespace detail
}  // namespace lusol
