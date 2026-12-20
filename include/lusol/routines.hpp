// SPDX-License-Identifier: MIT OR BSD-3-Clause
// Copyright (c) 2016 Systems Optimization Laboratory (LUSOL)
// Copyright (c) 2026 Grant Hecht (C++ port)
//
// lusol-cpp: an independent C++ port of LUSOL, the sparse LU factorization
// package of the Systems Optimization Laboratory, Stanford University.
//
// This header declares the routine-level interface, namespace lusol::raw.
// Each function mirrors the LUSOL routine of the same name (as exported by
// LUSOL's C interface, clusol): same arguments, same storage layout, same
// return codes. The caller owns all storage. The class lusol::Factorization
// (lusol/lusol.hpp) is built on these routines and owns its storage.
//
// Conventions of the routine-level interface
// ------------------------------------------
//  * Every array argument is a pointer to the FIRST element of the
//    corresponding LUSOL array, and every index is 0-based: rows are
//    0..m-1, columns 0..n-1, positions in a/indc/indr 0..lena-1. This
//    holds for the contents of indc, indr, p, q, locc, locr, iploc, iqloc,
//    ipinv, iqinv, for the index arguments jrep, jdel, idel, irep, and for
//    the three index entries of luparm (table below). Where LUSOL uses 0
//    for "none" (no column, an unmarked column, a free slot, an empty row
//    file), the port uses -1. Counts (lengths, rank, numbers of entries)
//    are as in LUSOL; so the last pivot is at position nrank-1.
//  * luparm and parmlu have 30 entries each. Entry k of the C++ array is
//    LUSOL's entry k+1: luparm[5] is LUSOL's luparm(6). Comments here use
//    the C++ subscripts. luparm entries by kind:
//
//      C++         LUSOL        name     kind
//      luparm[0]   luparm(1)    nout     ignored (the port never prints)
//      luparm[1]   luparm(2)    lprint   ignored
//      luparm[2]   luparm(3)    maxcol   count (input)
//      luparm[5]   luparm(6)    pivot    option 0..3 (input)
//      luparm[7]   luparm(8)    keepLU   flag (input)
//      luparm[9]   luparm(10)   inform   return code
//      luparm[10]  luparm(11)   nsing    count
//      luparm[11]  luparm(12)   jsing    INDEX: a column, -1 if none
//      luparm[12]  luparm(13)   minlen   count
//      luparm[14]  luparm(15)   nupdat   count
//      luparm[15]  luparm(16)   nrank    count
//      luparm[16]  luparm(17)   ndens1   count
//      luparm[17]  luparm(18)   ndens2   count
//      luparm[18]  luparm(19)   jumin    INDEX: a column, -1 if none
//      luparm[19]  luparm(20)   numL0    count
//      luparm[20]  luparm(21)   lenL0    count
//      luparm[21]  luparm(22)   lenU0    count
//      luparm[22]  luparm(23)   lenL     count
//      luparm[23]  luparm(24)   lenU     count
//      luparm[24]  luparm(25)   lrow     INDEX: the last used position of
//                                        the row file, -1 if it is empty
//                                        (LUSOL stores its length, which
//                                        is the same number 1-based)
//      luparm[25]  luparm(26)   ncp      count
//      luparm[26]  luparm(27)   mersum   count
//      luparm[27]  luparm(28)   nUtri    count
//      luparm[28]  luparm(29)   nLtri    count
//      luparm[29]  luparm(30)   nslack   count
//
//    The other luparm entries are not used. Every parmlu entry is a real
//    value, never an index.
//  * a, indc, indr have length lena; p, lenr, locr, iqloc, ipinv have
//    length m; q, lenc, locc, iploc, iqinv, w have length n (as in LUSOL).
//  * Scalar arguments that LUSOL modifies are passed by reference.
//  * The functions never print and never terminate the program. Printing
//    controls luparm[0] (nout) and luparm[1] (lprint) are ignored.
//  * Scalar arguments are validated (positive dimensions, non-null
//    pointers, documented mode values, pivoting option); a violation
//    throws std::invalid_argument. Array lengths cannot be checked
//    through raw pointers: as in LUSOL, the caller provides arrays of
//    the documented lengths.
//
// The meaning of every luparm/parmlu entry, of the factor storage and of
// every return code is that of LUSOL; it is summarized at each function
// below and documented in full in the reference source.
//
// What the factors represent
// --------------------------
//  * After lu1fac with inform 0 or 1, L*U = A up to rounding, except
//    that entries of size <= parmlu[2] (small) are dropped, from A and
//    from the fill-in. small is an absolute tolerance: on a badly scaled
//    A the dropped entries can be large relative to max|A|. With
//    inform 1, the rows p[nrank..m-1] are empty; w[j] <= 0 flags the
//    columns that appear dependent on the others, as in lu1fac's
//    documentation: the columns q[nrank..n-1] and those whose diagonal
//    |d| <= Utol1 or |d| <= Utol2 * (largest |entry| of column j of U). The latter keep
//    their row of U, and a pivot of the dense phase (lu1ful) is stored
//    even when it is 0.0.
//  * After an update (lu8adc, lu8adr, lu8dlc, lu8dlr, lu8mod, lu8rpc,
//    lu8rpr) with inform -1, 0, 1 or 2, the factors are consistent and
//    L*U = A - E, where A is the updated matrix and E collects what the
//    update threw away:
//      - entries of size <= parmlu[2] produced during the update, and
//        products skipped because one factor is <= parmlu[2]: parmlu[2]
//        is compared with the factors, not with the product, so a skipped
//        product can be much larger. lu8mod (and lu8dlr, lu8rpr) skips
//        beta*y[i]*w[j], y = L\v, when |w[j]| <= parmlu[2] or
//        |y[i]| <= parmlu[2]; with |beta*v| or |w| large the dropped part
//        of A is beta*v*wd' + beta*L*yd*w', where wd and yd hold the
//        dropped entries of w and y;
//      - each row u of U deleted because it was judged negligible: the
//        rank-revealing step deletes the last pivotal row p[nrank-1] of U
//        and lowers nrank.
//        Then E gains (L e_k) u'. For lu8adr, lu8dlc and the lu8mod
//        family (lu8mod, lu8dlr, lu8rpr), max|u| <= parmlu[3] (Utol1).
//        For lu8rpc and lu8adc, max|u| = |diag| on exit: once the new
//        column is judged singular, the row is deleted whenever its
//        largest entry lies in that column, whatever its size.
//    A deletion can happen with inform 0 as well as -1: the update may
//    raise the rank by one and then delete a row (lu8mod with nrank < m;
//    lu8rpc and lu8adc, where the deleted row is the new diagonal and
//    |diag| <= max(Utol1, Utol2*vnorm), Utol2 = parmlu[4]). E accumulates
//    over a sequence of updates; only a new lu1fac clears it. inform 2
//    (lu8rpc: diag much larger than vnorm) deletes nothing, but the
//    factors may be unstable; LUSOL's advice is to refactorize.
//  * luparm[15] (nrank) and luparm[22] (lenL) are exact. luparm[23]
//    (lenU) is exact after lu1fac but can fall short of the stored
//    entries of U after updates (each update that adds a new row to U
//    through elimination below nrank adds one uncounted entry, as in
//    LUSOL). Do not use lenU - nsing or lenU as the number of stored
//    entries of U; sum lenr[p[k]] over k = 0..nrank-1.
//  * The update routines require locc[j] = -1 for every column j on
//    entry (lu1fac and every update with inform != 7 leave it so).
//  * inform 7 (lena too small) from an update leaves the factors
//    unusable: refactorize with a larger lena.
//  * inform 12 (not in LUSOL; lu1fac and every update): a NaN or Inf
//    arose from finite data (the elimination or the update overflowed).
//    The factors are unusable, as after inform 7: refactorize, after
//    scaling A so that its entries are far from the overflow threshold.
//    LUSOL returns 0 or 1 here (-1..2 from an update), with the NaN or
//    Inf in L or U, and can index outside its arrays when one reaches
//    the dense LU. No inform 0, 1 (or -1..2) leaves a NaN or Inf in L
//    or U.
#ifndef LUSOL_ROUTINES_HPP
#define LUSOL_ROUTINES_HPP

#include <cstdint>

namespace lusol {

// Integer type of all indices and integer parameters. The reference
// build of LUSOL (its makefile and C interface) uses 64-bit integers
// throughout, so the port does too.
using Index = std::int64_t;

namespace raw {

// lu1fac computes a factorization A = L*U of the sparse m x n matrix A,
// given as nelem triples (a[l], indc[l], indr[l]) = (aij, i, j).
// Row indices go in indc, column indices in indr.
//
// Inputs:  luparm[2] maxcol, luparm[5] pivoting (0 TPP, 1 TRP, 2 TCP,
//          3 TSP), luparm[7] keepLU; parmlu[0] Ltol1, [1] Ltol2,
//          [2] small, [3] Utol1, [4] Utol2, [5] Uspace, [6] dens1,
//          [7] dens2.
// Outputs: the factors in a, indc, indr, p, q, lenc, lenr, locc, locr;
//          w[j] <= 0 marks apparently dependent columns; luparm[9..29]
//          and parmlu[9..15] statistics; inform as in LUSOL:
//          0 ok, 1 singular, 3 index out of range, 4 duplicate entry,
//          7 lena too small (see luparm[12] minlen), 8 internal error,
//          9 TSP found no diagonal pivot (12 instead if a NaN or Inf
//          is left among the entries not yet eliminated), 10 other
//          fatal error,
//          11 (not in LUSOL) some a[l], l < nelem, is NaN or Inf: the
//          call returns before touching the entries; luparm[9..29] and
//          parmlu[9..15] are set as for the other error returns.
//          12 (not in LUSOL) the entries are finite, but the
//          elimination produced a NaN or Inf (overflow): no factors
//          (see above). luparm[9..29] and parmlu[9..15] are set as for
//          the other error returns.
void lu1fac(Index m, Index n, Index nelem, Index lena, Index* luparm, double* parmlu,
            double* a, Index* indc, Index* indr, Index* p, Index* q, Index* lenc, Index* lenr,
            Index* locc, Index* locr, Index* iploc, Index* iqloc, Index* ipinv, Index* iqinv,
            double* w, Index& inform);

// lu6sol solves with the factors from lu1fac (and any updates):
//   mode 1: L v = v(input)      mode 2: L'v = v(input)
//   mode 3: U w = v             mode 4: U'v = w  (w destroyed)
//   mode 5: A w = v (v altered) mode 6: A'v = w  (w destroyed)
//   mode 7, 8: the symmetric (TSP) solves of the reference.
// v has length m, w length n; they must not overlap.
// inform = 0, or 1 if the system appears incompatible (parmlu[19] resid).
void lu6sol(Index mode, Index m, Index n, double* v, double* w, Index lena, Index* luparm,
            double* parmlu, const double* a, const Index* indc, const Index* indr,
            const Index* p, const Index* q, const Index* lenc, const Index* lenr,
            const Index* locc, const Index* locr, Index& inform);

// lu6mul forms products with the factors:
//   mode 1: v = L v                 (w not touched)
//   mode 2: v = L'v                 (w not touched)
//   mode 3: v = U w                 (w not altered)
//   mode 4: w = U'v                 (v not altered)
//   mode 5: v = A w                 (w not altered)
//   mode 6: w = A'v                 (v is changed to L'v)
// For mode >= 3, v and w must not overlap. lenc and locc are not used.
void lu6mul(Index mode, Index m, Index n, double* v, double* w, Index lena, Index* luparm,
            double* parmlu, const double* a, const Index* indc, const Index* indr,
            const Index* p, const Index* q, const Index* lenc, const Index* lenr,
            const Index* locc, const Index* locr);

// lu8rpc replaces column jrep of A (Bartels-Golub update).
// mode1 = 0: the old column is taken to be zero and is not removed from U,
//            so U must hold no entry in column jrep. This holds for a
//            column added by lu8adc or replaced earlier with mode1 = 1 and
//            mode2 = 0; it is not ensured by a zero column of A: lu1fac's
//            dense phase stores its pivots even when they are 0.0, and
//            after updates U can hold the rounding error of a column of A
//            that became zero. An entry left in column jrep gives a row of
//            U with two entries in that column and wrong factors. If in
//            doubt, use mode1 = 1.
// mode1 = 1: the old column is removed from U.
// mode2 = 0: new column zero; 1: v holds the new column (on exit
// L v = a(new)); 2: v already satisfies L v = a(new). w is unused.
// inform: -1 rank decreased, 0 same, 1 increased, 2 unstable,
// 7 lena too small, 8 jrep not in [0, n-1], 12 NaN or Inf (see above;
// also from every update below).
void lu8rpc(Index mode1, Index mode2, Index m, Index n, Index jrep, double* v, double* w,
            Index lena, Index* luparm, double* parmlu, double* a, Index* indc, Index* indr,
            Index* p, Index* q, Index* lenc, Index* lenr, Index* locc, Index* locr,
            Index& inform, double& diag, double& vnorm);

// lu8adc adds a(new) as the last column of A, column n-1 (dimension
// grows from n-1 to n: arrays indexed by column must have room for n
// entries). Sets locc[n-1] = -1 and q[n-1] = n-1, then calls
// lu8rpc(0, mode, ..., jrep = n-1)
// with luparm[1] temporarily set to -1 (restored on exit).
// mode 1: v holds a(new); mode 2: v satisfies L v = a(new); on exit
// L v = a(new) in both cases. w is not used.
// inform: 0 rank unchanged, 1 rank increased, 7 lena too small (other
// lu8rpc codes are passed through).
void lu8adc(Index mode, Index m, Index n, double* v, double* w, Index lena, Index* luparm,
            double* parmlu, double* a, Index* indc, Index* indr, Index* p, Index* q,
            Index* lenc, Index* lenr, Index* locc, Index* locr, Index& inform, double& diag,
            double& vnorm);

// lu8adr adds the row w as the last row of A, row m-1 (dimension grows from m-1
// to m: arrays indexed by row must have room for m entries). w is not
// altered.
// inform: 0 rank unchanged, 1 rank increased, 7 lena too small.
void lu8adr(Index m, Index n, double* w, Index lena, Index* luparm, double* parmlu,
            double* a, Index* indc, Index* indr, Index* p, Index* q, Index* lenc, Index* lenr,
            Index* locc, Index* locr, Index& inform, double& diag);

// lu8dlc deletes column jdel of A. Columns to the right of jdel are
// renumbered (shifted one place left) in q and in U; the caller must
// then change n to n-1.
// inform: -1 rank decreased, 0 same, 7 lena too small, 8 jdel not in
// [0, n-1].
void lu8dlc(Index m, Index n, Index jdel, Index lena, Index* luparm, double* parmlu, double* a,
            Index* indc, Index* indr, Index* p, Index* q, Index* lenc, Index* lenr,
            Index* locc, Index* locr, Index& inform);

// lu8dlr deletes row idel of A as the rank-one modification
// A - e(idel) w' (via lu8mod), then renumbers rows so row idel (now
// zero) becomes row m-1 and rows idel+1..m-1 shift up; m does not change.
// mode 1: the old row is computed from the factors into w;
// mode 2: w holds the old row. v is workspace (length m).
// luparm[1] is set to -1 during the call and restored on exit.
// inform: -1 rank decreased, 0 same, 1 increased, 7 lena too small,
// 8 idel not in [0, m-1].
void lu8dlr(Index mode, Index m, Index n, Index idel, double* v, double* w, Index lena,
            Index* luparm, double* parmlu, double* a, Index* indc, Index* indr, Index* p,
            Index* q, Index* lenc, Index* lenr, Index* locc, Index* locr, Index& inform);

// lu8mod applies the rank-one modification A + beta*v*w'.
// mode 1: v holds v; on exit v holds y with L y = v.
// mode 2: v already holds y with L y = v. w is not altered.
// inform: -1 rank decreased, 0 same, 1 increased, 7 lena too small.
void lu8mod(Index mode, Index m, Index n, double beta, double* v, double* w, Index lena,
            Index* luparm, double* parmlu, double* a, Index* indc, Index* indr, Index* p,
            Index* q, Index* lenc, Index* lenr, Index* locc, Index* locr, Index& inform);

// lu8rpr replaces row irep of A (w(old)) by w(new), as the rank-one
// modification A - e(irep) (w(old) - w(new))' (via lu8mod).
// mode1 0: w(old) = 0 (w is overwritten);
//       1: w(old) computed from the factors into w;
//       2: w holds w(old); on exit w(old) - w(new);
//       3: w holds w(old) - w(new) (not altered; wnew, mode2 unused);
//       4: w holds w(new) - w(old) (not altered; wnew, mode2 unused).
// mode2 (mode1 <= 2) 0: w(new) = 0 (wnew unused); 1: wnew holds w(new).
// v is workspace (length m). luparm[1] is set to -1 during the call and
// restored on exit.
// inform: -1 rank decreased, 0 same, 1 increased, 7 lena too small,
// 8 irep not in [0, m-1].
void lu8rpr(Index mode1, Index mode2, Index m, Index n, Index irep, double* v, double* w,
            double* wnew, Index lena, Index* luparm, double* parmlu, double* a, Index* indc,
            Index* indr, Index* p, Index* q, Index* lenc, Index* lenr, Index* locc,
            Index* locr, Index& inform);

}  // namespace raw
}  // namespace lusol

#endif  // LUSOL_ROUTINES_HPP
