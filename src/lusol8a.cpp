// SPDX-License-Identifier: MIT OR BSD-3-Clause
// Copyright (c) 2016 Systems Optimization Laboratory (LUSOL)
// Copyright (c) 2026 Grant Hecht (C++ port)
//
// Port of lusol.f90: lu8rpc (replace a column; "lusol8a").
#include "lusol_internal.hpp"

#include <algorithm>
#include <cmath>

namespace lusol::detail {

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
//                 v[*]  is not used or altered.
// If  mode2 = 1,  v[*]  must contain the new column  a(new).
//                 On exit,  v[*]  will satisfy  L*v = a(new).
// If  mode2 = 2,  v[*]  must satisfy  L*v = a(new).
//
// The array  w[*]  is not used or altered.
//
// On entry, all elements of  locc  are assumed to be -1 (unmarked).
// On a successful exit (inform != 7), this will again be true.
//
// On exit:
// inform = -1  if the rank of U decreased by 1.
//        =  0  if the rank of U stayed the same.
//        =  1  if the rank of U increased by 1.
//        =  2  if the update seemed to be unstable
//              (diag much bigger than vnorm).
//        =  7  if the update was not completed (lack of storage).
//        =  8  if jrep is not between 0 and n-1.
//        = 12  if a NaN or Inf arose (the new column, or an entry the update
//              computed, overflowed): the factors are not usable. Not in the
//              reference, which returns -1..2 with the NaN or Inf in L or U.
template <bool kGrow>
void lu8rpc_t(Index mode1, Index mode2, Index m, Index n, Index jrep, double* __restrict v_,
              double* __restrict w, Index lena, Index* __restrict luparm, double* __restrict parmlu,
              double* __restrict a, Index* __restrict indc, Index* __restrict indr,
              Index* __restrict p, Index* __restrict q, Index* __restrict lenc,
              Index* __restrict lenr, Index* __restrict locc, Index* __restrict locr, Index& inform,
              double& diag, double& vnorm, Growth* g) {
  bool singlr = false;
  bool nonfinite = false;  // (not in the reference: see inform 12)
  Index iw = 0, j1 = 0, jsing = 0, klast = 0, krep = 0, l1 = 0, lenL = 0, lenU = 0;
  Index lrow = 0, nrank = 0, nrank0 = 0;
  double Utol1 = 0, Utol2 = 0;

  nrank = luparm[15];
  lenL = luparm[22];
  lenU = luparm[23];
  lrow = luparm[24];
  Utol1 = parmlu[3];
  Utol2 = parmlu[4];
  nrank0 = nrank;
  diag = kZero;
  vnorm = kZero;
  if (jrep < 0) goto L980;
  if (jrep >= n) goto L980;

  // ------------------------------------------------------------------
  // If mode1 = 0, there are no elements to be removed from  U
  // but we still have to set  krep  (using a backward loop).
  // Otherwise, use lu7zap to remove column  jrep  from  U
  // and set  krep  at the same time.
  // ------------------------------------------------------------------
  if (mode1 == 0) {
    krep = n;
    do {
      krep = krep - 1;
    } while (q[krep] != jrep);
  } else {
    detail::lu7zap(m, n, jrep, krep, lena, lenU, lrow, nrank, a, indr, p, q, lenr, locr);
  }

  // ------------------------------------------------------------------
  // Insert a new column of u and find klast.
  // ------------------------------------------------------------------
  if (mode2 == 0) {
    klast = -1;
  } else {
    if (mode2 == 1) {
      // Transform v = a(new) to satisfy  L*v = a(new).
      detail::lu6L(inform, m, n, v_, lena, luparm, parmlu, a, indc, indr, lenc);
    }

    // Insert into  U  any nonzeros in the top of  v.
    // row  p[klast]  will contain the last nonzero in pivotal order.
    // Note that  klast  will be in the range  -1 .. nrank-1.
    detail::lu7add<kGrow>(m, n, jrep, v_, lena, luparm, parmlu, lenL, lenU, lrow, nrank, a, indr, p,
                          lenr, locr, inform, klast, vnorm, nonfinite, g);
    reload_storage<kGrow>(g, a, indc, indr, lena);
    if (inform == 7) goto L970;
  }

  // ------------------------------------------------------------------
  // In general, the new column causes U to look like this:
  //
  //             krep       n-1                krep n-1
  //
  //            ....a.........          ..........a...
  //             .  a        .           .        a  .
  //              . a        .            .       a  .
  //               .a        .             .      a  .
  //    P U Q =     a        .    or        .     a  .
  //                b.       .               .    a  .
  //                b .      .                .   a  .
  //                b  .     .                 .  a  .
  //                b   ......                  ..a...  nrank-1
  //                c                             c
  //                c                             c
  //                c                             c     m-1
  //
  //    Labels are pivot positions (column n-1 of P U Q is q[n-1], row
  //    nrank-1 is p[nrank-1]). klast points to the last nonzero "a" or "b".
  //    klast = -1 means all "a" and "b" entries are zero.
  // ------------------------------------------------------------------
  if (mode2 == 0) {
    if (krep >= nrank) goto L900;  // krep beyond the last pivot
  } else if (nrank < m) {
    // Eliminate any "c"s (in either case).
    // Row p[nrank] may end up containing one nonzero.
    detail::lu7elm<kGrow>(m, n, jrep, v_, lena, luparm, parmlu, lenL, lenU, lrow, nrank, a, indc,
                          indr, p, q, lenr, locc, locr, inform, diag, nonfinite, g);
    reload_storage<kGrow>(g, a, indc, indr, lena);
    if (inform == 7) goto L970;

    if (inform == 1) {
      // The nonzero is apparently significant.
      // Increase nrank by 1 and make klast point to the bottom.
      nrank = nrank + 1;
      klast = nrank - 1;
    }
  }

  // U has no rows and the new column had no entry larger than small
  // (lu7add and lu7elm found none): the rank stays 0 and U stays empty.
  // lusol.f90 goes on to swap q(krep) with q(nrank) = q(0) and reads p(0)
  // (1-based subscripts, one before the start of q and p).
  if (nrank == 0) goto L900;

  if (nrank < n) {
    // The column rank is low.
    //
    // In the first case, we want the new column to end up in
    // position nrank-1 (the last pivot), so the trapezoidal columns will
    // have a chance later on (in lu7rnk) to pivot in that position.
    //
    // Otherwise the new column is not part of the triangle.  We
    // swap it into position nrank-1 so we can judge it for singularity.
    // lu7rnk might choose some other trapezoidal column later.
    if (krep < nrank - 1) {
      klast = nrank - 1;
    } else {
      q[krep] = q[nrank - 1];
      q[nrank - 1] = jrep;
      krep = nrank - 1;
    }
  }

  // ------------------------------------------------------------------
  // If krep < klast, there are some "b"s to eliminate:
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
  //                b   ......  nrank-1
  //
  // If krep == klast, there are no "b"s, but the last "a" still
  // has to be moved to the front of row krep (by lu7for).
  // ------------------------------------------------------------------
  if (krep <= klast) {
    // Perform a cyclic permutation on the current pivotal order,
    // and eliminate the resulting row spike.  krep becomes klast.
    // The final diagonal (if any) will be correctly positioned at
    // the front of the new krep-th row.
    //
    // nrank stays the same.
    detail::lu7cyc(krep, klast, p);
    // klast = nrank - 1 = n is possible after lu7elm above (m > n).
    // q has n entries: column jrep goes to position n-1. lusol.f90 cycles
    // q through q(klast), one past its end.
    detail::lu7cyc(krep, std::min(klast, n - 1), q);

    detail::lu7for<kGrow>(m, n, krep, klast, lena, luparm, parmlu, lenL, lenU, lrow, a, indc, indr,
                          p, q, lenr, locc, locr, inform, diag, nonfinite, g);
    reload_storage<kGrow>(g, a, indc, indr, lena);
    if (inform == 7) goto L970;
    krep = klast;

    // Test for instability (diag much bigger than vnorm).
    singlr = vnorm < Utol2 * abs(diag);
    if (singlr) goto L920;
  }

  // ------------------------------------------------------------------
  // Test for singularity in column krep (where krep < nrank).
  // ------------------------------------------------------------------
  diag = kZero;
  iw = p[krep];
  singlr = lenr[iw] == 0;

  if (!singlr) {
    l1 = locr[iw];
    j1 = indr[l1];
    singlr = j1 != jrep;

    if (!singlr) {
      diag = a[l1];
      singlr = abs(diag) <= Utol1 || abs(diag) <= Utol2 * vnorm;
    }
  }

  if (singlr && krep < nrank - 1) {
    // Perform cyclic permutations to move column jrep to the end.
    // Move the corresponding row to position nrank-1
    // then eliminate the resulting row spike.
    detail::lu7cyc(krep, nrank - 1, p);
    detail::lu7cyc(krep, n - 1, q);

    detail::lu7for<kGrow>(m, n, krep, nrank - 1, lena, luparm, parmlu, lenL, lenU, lrow, a, indc,
                          indr, p, q, lenr, locc, locr, inform, diag, nonfinite, g);
    reload_storage<kGrow>(g, a, indc, indr, lena);
    if (inform == 7) goto L970;
  }

  // Find the best column to be in position nrank-1.
  // If singlr, it can't be the new column, jrep.
  // If nothing satisfactory exists, nrank will be decreased.
  if (singlr || nrank < n) {
    jsing = -1;
    if (singlr) jsing = jrep;

    detail::lu7rnk(m, n, jsing, lena, parmlu, lenL, lenU, lrow, nrank, a, indc, indr, p,
                   q, lenr, locc, locr, inform, diag);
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
  (void)w;
  if (nonfinite) inform = 12;
  luparm[9] = inform;
  luparm[14] = luparm[14] + 1;
  luparm[15] = nrank;
  luparm[22] = lenL;
  luparm[23] = lenU;
  luparm[24] = lrow;
}

template void lu8rpc_t<false>(Index, Index, Index, Index, Index, double* __restrict,
                              double* __restrict, Index, Index* __restrict, double* __restrict,
                              double* __restrict, Index* __restrict, Index* __restrict,
                              Index* __restrict, Index* __restrict, Index* __restrict,
                              Index* __restrict, Index* __restrict, Index* __restrict, Index&,
                              double&, double&, Growth*);
template void lu8rpc_t<true>(Index, Index, Index, Index, Index, double* __restrict,
                             double* __restrict, Index, Index* __restrict, double* __restrict,
                             double* __restrict, Index* __restrict, Index* __restrict,
                             Index* __restrict, Index* __restrict, Index* __restrict,
                             Index* __restrict, Index* __restrict, Index* __restrict, Index&,
                             double&, double&, Growth*);

}  // namespace lusol::detail

namespace lusol::raw {

void lu8rpc(Index mode1, Index mode2, Index m, Index n, Index jrep, double* __restrict v_,
            double* __restrict w, Index lena, Index* __restrict luparm,
            double* __restrict parmlu, double* __restrict a, Index* __restrict indc,
            Index* __restrict indr, Index* __restrict p, Index* __restrict q,
            Index* __restrict lenc, Index* __restrict lenr, Index* __restrict locc,
            Index* __restrict locr, Index& inform, double& diag, double& vnorm) {
  detail::check_update_args("lu8rpc", m, n, lena, luparm, parmlu, a, indc, indr, p, q,
                            lenc, lenr, locc, locr);
  detail::check_mode("lu8rpc", "mode1", mode1, 0, 1);
  detail::check_mode("lu8rpc", "mode2", mode2, 0, 2);
  detail::check_vector("lu8rpc", "v", v_, mode2 != 0);
  detail::lu8rpc_t<false>(mode1, mode2, m, n, jrep, v_, w, lena, luparm, parmlu, a, indc, indr, p,
                          q, lenc, lenr, locc, locr, inform, diag, vnorm, nullptr);
}

}  // namespace lusol::raw
