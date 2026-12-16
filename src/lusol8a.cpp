// SPDX-License-Identifier: MIT OR BSD-3-Clause
// Copyright (c) 2016 Systems Optimization Laboratory (LUSOL)
// Copyright (c) 2026 Grant Hecht (C++ port)
//
// Port of lusol.f90: lu8rpc (replace a column; "lusol8a").
#include "lusol_internal.hpp"

#include <algorithm>
#include <cmath>

namespace lusol {

using detail::F1;
using detail::kZero;
using std::abs;

// Port of lusol.f90: lu8rpc.
// lu8rpc  updates the LU factorization  A = L*U  when column  jrep
// is replaced by some vector  a(new).
//
// lu8rpc  is an implementation of the Bartels-Golub update,
// designed for the case where A is rectangular and/or singular.
// L is a product of stabilized eliminations (m x m, nonsingular).
// P U Q is upper trapezoidal (m x n, rank nrank).
//
// If  mode1 = 0,  the old column is taken to be zero
//                 (so it does not have to be removed from  U).
// If  mode1 = 1,  the old column need not have been zero.
//
// If  mode2 = 0,  the new column is taken to be zero.
//                 v(*)  is not used or altered.
// If  mode2 = 1,  v(*)  must contain the new column  a(new).
//                 On exit,  v(*)  will satisfy  L*v = a(new).
// If  mode2 = 2,  v(*)  must satisfy  L*v = a(new).
//
// The array  w(*)  is not used or altered.
//
// On entry, all elements of  locc  are assumed to be zero.
// On a successful exit (inform != 7), this will again be true.
//
// On exit:
// inform = -1  if the rank of U decreased by 1.
//        =  0  if the rank of U stayed the same.
//        =  1  if the rank of U increased by 1.
//        =  2  if the update seemed to be unstable
//              (diag much bigger than vnorm).
//        =  7  if the update was not completed (lack of storage).
//        =  8  if jrep is not between 1 and n.
void lu8rpc(Index mode1, Index mode2, Index m, Index n, Index jrep, double* __restrict v_,
            double* __restrict w_, Index lena, Index* __restrict luparm_,
            double* __restrict parmlu_, double* __restrict a_, Index* __restrict indc_,
            Index* __restrict indr_, Index* __restrict p_, Index* __restrict q_,
            Index* __restrict lenc_, Index* __restrict lenr_, Index* __restrict locc_,
            Index* __restrict locr_, Index& inform, double& diag, double& vnorm) {
  detail::check_update_args("lu8rpc", m, n, lena, luparm_, parmlu_, a_, indc_, indr_, p_, q_,
                            lenc_, lenr_, locc_, locr_);
  detail::check_mode("lu8rpc", "mode1", mode1, 0, 1);
  detail::check_mode("lu8rpc", "mode2", mode2, 0, 2);
  detail::check_vector("lu8rpc", "v", v_, mode2 != 0);
  F1 luparm{luparm_};
  F1 parmlu{parmlu_};
  F1 a{a_};
  F1 indr{indr_};
  F1 p{p_};
  F1 q{q_};
  F1 lenr{lenr_};
  F1 locr{locr_};

  bool singlr = false;
  Index iw = 0, j1 = 0, jsing = 0, klast = 0, krep = 0, l1 = 0, lenL = 0, lenU = 0;
  Index lrow = 0, nrank = 0, nrank0 = 0;
  double Utol1 = 0, Utol2 = 0;

  nrank = luparm(16);
  lenL = luparm(23);
  lenU = luparm(24);
  lrow = luparm(25);
  Utol1 = parmlu(4);
  Utol2 = parmlu(5);
  nrank0 = nrank;
  diag = kZero;
  vnorm = kZero;
  if (jrep < 1) goto L980;
  if (jrep > n) goto L980;

  // ------------------------------------------------------------------
  // If mode1 = 0, there are no elements to be removed from  U
  // but we still have to set  krep  (using a backward loop).
  // Otherwise, use lu7zap to remove column  jrep  from  U
  // and set  krep  at the same time.
  // ------------------------------------------------------------------
  if (mode1 == 0) {
    krep = n + 1;
    do {
      krep = krep - 1;
    } while (q(krep) != jrep);
  } else {
    detail::lu7zap(m, n, jrep, krep, lena, lenU, lrow, nrank, a_, indr_, p_, q_, lenr_, locr_);
  }

  // ------------------------------------------------------------------
  // Insert a new column of u and find klast.
  // ------------------------------------------------------------------
  if (mode2 == 0) {
    klast = 0;
  } else {
    if (mode2 == 1) {
      // Transform v = a(new) to satisfy  L*v = a(new).
      detail::lu6L(inform, m, n, v_, lena, luparm_, parmlu_, a_, indc_, indr_, lenc_);
    }

    // Insert into  U  any nonzeros in the top of  v.
    // row  p(klast)  will contain the last nonzero in pivotal order.
    // Note that  klast  will be in the range  ( 0, nrank ).
    detail::lu7add(m, n, jrep, v_, lena, luparm_, parmlu_, lenL, lenU, lrow, nrank, a_, indr_,
                   p_, lenr_, locr_, inform, klast, vnorm);
    if (inform == 7) goto L970;
  }

  // ------------------------------------------------------------------
  // In general, the new column causes U to look like this:
  //
  //             krep        n                 krep  n
  //
  //            ....a.........          ..........a...
  //             .  a        .           .        a  .
  //              . a        .            .       a  .
  //               .a        .             .      a  .
  //    P U Q =     a        .    or        .     a  .
  //                b.       .               .    a  .
  //                b .      .                .   a  .
  //                b  .     .                 .  a  .
  //                b   ......                  ..a...  nrank
  //                c                             c
  //                c                             c
  //                c                             c     m
  //
  //    klast points to the last nonzero "a" or "b".
  //    klast = 0 means all "a" and "b" entries are zero.
  // ------------------------------------------------------------------
  if (mode2 == 0) {
    if (krep > nrank) goto L900;
  } else if (nrank < m) {
    // Eliminate any "c"s (in either case).
    // Row nrank + 1 may end up containing one nonzero.
    detail::lu7elm(m, n, jrep, v_, lena, luparm_, parmlu_, lenL, lenU, lrow, nrank, a_, indc_,
                   indr_, p_, q_, lenr_, locc_, locr_, inform, diag);
    if (inform == 7) goto L970;

    if (inform == 1) {
      // The nonzero is apparently significant.
      // Increase nrank by 1 and make klast point to the bottom.
      nrank = nrank + 1;
      klast = nrank;
    }
  }

  // U has no rows and the new column had no entry larger than small
  // (lu7add and lu7elm found none): the rank stays 0 and U stays empty.
  // lusol.f90 goes on to swap q(krep) with q(nrank) = q(0) and reads p(0).
  if (nrank == 0) goto L900;

  if (nrank < n) {
    // The column rank is low.
    //
    // In the first case, we want the new column to end up in
    // position nrank, so the trapezoidal columns will have a chance
    // later on (in lu7rnk) to pivot in that position.
    //
    // Otherwise the new column is not part of the triangle.  We
    // swap it into position nrank so we can judge it for singularity.
    // lu7rnk might choose some other trapezoidal column later.
    if (krep < nrank) {
      klast = nrank;
    } else {
      q(krep) = q(nrank);
      q(nrank) = jrep;
      krep = nrank;
    }
  }

  // ------------------------------------------------------------------
  // If krep .lt. klast, there are some "b"s to eliminate:
  //
  //             krep
  //
  //            ....a.........
  //             .  a        .
  //              . a        .
  //               .a        .
  //    P U Q =     a        .  krep
  //                b.       .
  //                b .      .
  //                b  .     .
  //                b   ......  nrank
  //
  // If krep .eq. klast, there are no "b"s, but the last "a" still
  // has to be moved to the front of row krep (by lu7for).
  // ------------------------------------------------------------------
  if (krep <= klast) {
    // Perform a cyclic permutation on the current pivotal order,
    // and eliminate the resulting row spike.  krep becomes klast.
    // The final diagonal (if any) will be correctly positioned at
    // the front of the new krep-th row.
    //
    // nrank stays the same.
    detail::lu7cyc(krep, klast, p_);
    // klast = nrank + 1 = n + 1 is possible after lu7elm above (m > n).
    // q has n entries: column jrep goes to position n. lusol.f90 cycles
    // q through q(klast), one past its end.
    detail::lu7cyc(krep, std::min(klast, n), q_);

    detail::lu7for(m, n, krep, klast, lena, luparm_, parmlu_, lenL, lenU, lrow, a_, indc_, indr_,
                   p_, q_, lenr_, locc_, locr_, inform, diag);
    if (inform == 7) goto L970;
    krep = klast;

    // Test for instability (diag much bigger than vnorm).
    singlr = vnorm < Utol2 * abs(diag);
    if (singlr) goto L920;
  }

  // ------------------------------------------------------------------
  // Test for singularity in column krep (where krep .le. nrank).
  // ------------------------------------------------------------------
  diag = kZero;
  iw = p(krep);
  singlr = lenr(iw) == 0;

  if (!singlr) {
    l1 = locr(iw);
    j1 = indr(l1);
    singlr = j1 != jrep;

    if (!singlr) {
      diag = a(l1);
      singlr = abs(diag) <= Utol1 || abs(diag) <= Utol2 * vnorm;
    }
  }

  if (singlr && krep < nrank) {
    // Perform cyclic permutations to move column jrep to the end.
    // Move the corresponding row to position nrank
    // then eliminate the resulting row spike.
    detail::lu7cyc(krep, nrank, p_);
    detail::lu7cyc(krep, n, q_);

    detail::lu7for(m, n, krep, nrank, lena, luparm_, parmlu_, lenL, lenU, lrow, a_, indc_,
                   indr_, p_, q_, lenr_, locc_, locr_, inform, diag);
    if (inform == 7) goto L970;
  }

  // Find the best column to be in position nrank.
  // If singlr, it can't be the new column, jrep.
  // If nothing satisfactory exists, nrank will be decreased.
  if (singlr || nrank < n) {
    jsing = 0;
    if (singlr) jsing = jrep;

    detail::lu7rnk(m, n, jsing, lena, parmlu_, lenL, lenU, lrow, nrank, a_, indc_, indr_, p_,
                   q_, lenr_, locc_, locr_, inform, diag);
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

  // Instability.
L920:
  inform = 2;
  goto L990;

  // Not enough storage.
L970:
  inform = 7;
  goto L990;

  // jrep  is out of range.
L980:
  inform = 8;

  // Exit.
L990:
  (void)w_;
  luparm(10) = inform;
  luparm(15) = luparm(15) + 1;
  luparm(16) = nrank;
  luparm(23) = lenL;
  luparm(24) = lenU;
  luparm(25) = lrow;
}

}  // namespace lusol
