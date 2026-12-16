// SPDX-License-Identifier: MIT OR BSD-3-Clause
// Copyright (c) 2016 Systems Optimization Laboratory (LUSOL)
// Copyright (c) 2026 Grant Hecht (C++ port)
//
// lusol-cpp: an independent C++ port of LUSOL, the sparse LU factorization
// package of the Systems Optimization Laboratory, Stanford University.
//
// This header declares the routine-level interface. Each function mirrors
// the LUSOL routine of the same name (as exported by LUSOL's C interface,
// clusol): same arguments, same storage layout, same return codes.
//
// Conventions of the routine-level interface
// ------------------------------------------
//  * Every array argument is a pointer to the FIRST element of the
//    corresponding LUSOL array, and every index is 0-based: rows are
//    0..m-1, columns 0..n-1, positions in a/indc/indr 0..lena-1. This
//    holds for the contents of indc, indr, p, q, locc, locr, iploc, iqloc,
//    ipinv, iqinv, for the index arguments jrep, jdel, idel, irep, and for
//    the index entries of luparm: luparm(12) jsing, luparm(19) jumin,
//    luparm(25) lrow (the last used position of the row file). Where LUSOL
//    uses 0 for "none" (no column; an empty row file), the port uses -1.
//    Counts (lengths, rank, numbers of entries) are as in LUSOL.
//  * The parameter arrays keep LUSOL's numbering of their entries:
//    luparm[5] is LUSOL's luparm(6). Comments below use LUSOL's names
//    luparm(k), parmlu(k) for luparm[k-1], parmlu[k-1].
//  * luparm has 30 entries and parmlu has 30 entries.
//  * a, indc, indr have length lena; p, lenr, locr, iqloc, ipinv have
//    length m; q, lenc, locc, iploc, iqinv, w have length n (as in LUSOL).
//  * Scalar arguments that LUSOL modifies are passed by reference.
//  * The functions never print and never terminate the program. Printing
//    controls luparm(1) (nout) and luparm(2) (lprint) are ignored.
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
//    that entries of size <= parmlu(3) (small) are dropped, from A and
//    from the fill-in. small is an absolute tolerance: on a badly scaled
//    A the dropped entries can be large relative to max|A|. With
//    inform 1, rows nrank+1..m of P*U*Q are empty; w(j) <= 0 flags the
//    columns that appear dependent on the others, as in lu1fac's
//    documentation: those in positions nrank+1..n and those whose
//    diagonal |d| <= Utol1 or |d| <= Utol2 * max|U(:,j)|. The latter keep
//    their row of U, and a pivot of the dense phase (lu1ful) is stored
//    even when it is 0.0.
//  * After an update (lu8adc, lu8adr, lu8dlc, lu8dlr, lu8mod, lu8rpc,
//    lu8rpr) with inform -1, 0, 1 or 2, the factors are consistent and
//    L*U = A - E, where A is the updated matrix and E collects what the
//    update threw away:
//      - entries of size <= parmlu(3) produced during the update, and
//        products skipped because one factor is <= parmlu(3): parmlu(3)
//        is compared with the factors, not with the product, so a skipped
//        product can be much larger. lu8mod (and lu8dlr, lu8rpr) skips
//        beta*y(i)*w(j), y = L\v, when |w(j)| <= parmlu(3) or
//        |y(i)| <= parmlu(3); with |beta*v| or |w| large the dropped part
//        of A is beta*v*w(dropped)' + beta*L*y(dropped)*w';
//      - each row u of U deleted because it was judged negligible: the
//        rank-revealing step deletes row nrank of U and lowers nrank.
//        Then E gains (L e_k) u'. For lu8adr, lu8dlc and the lu8mod
//        family (lu8mod, lu8dlr, lu8rpr), max|u| <= parmlu(4) (Utol1).
//        For lu8rpc and lu8adc, max|u| = |diag| on exit: once the new
//        column is judged singular, the row is deleted whenever its
//        largest entry lies in that column, whatever its size.
//    A deletion can happen with inform 0 as well as -1: the update may
//    raise the rank by one and then delete a row (lu8mod with nrank < m;
//    lu8rpc and lu8adc, where the deleted row is the new diagonal and
//    |diag| <= max(Utol1, Utol2*vnorm), Utol2 = parmlu(5)). E accumulates
//    over a sequence of updates; only a new lu1fac clears it. inform 2
//    (lu8rpc: diag much larger than vnorm) deletes nothing, but the
//    factors may be unstable; LUSOL's advice is to refactorize.
//  * luparm(16) (nrank) and luparm(23) (lenL) are exact. luparm(24)
//    (lenU) is exact after lu1fac but can fall short of the stored
//    entries of U after updates (each update that adds a new row to U
//    through elimination below nrank adds one uncounted entry, as in
//    LUSOL). Do not use lenU - nsing or lenU as the number of stored
//    entries of U; sum lenr over rows p(1..nrank).
//  * inform 7 (lena too small) from an update leaves the factors
//    unusable: refactorize with a larger lena.
#ifndef LUSOL_LUSOL_HPP
#define LUSOL_LUSOL_HPP

#include <cstdint>

namespace lusol {

// Integer type of all indices and integer parameters. The reference
// build of LUSOL (its makefile and C interface) uses 64-bit integers
// throughout, so the port does too.
using Index = std::int64_t;

// lu1fac computes a factorization A = L*U of the sparse m x n matrix A,
// given as nelem triples (a(l), indc(l), indr(l)) = (aij, i, j).
// Row indices go in indc, column indices in indr.
//
// Inputs:  luparm(3) maxcol, luparm(6) pivoting (0 TPP, 1 TRP, 2 TCP,
//          3 TSP), luparm(8) keepLU; parmlu(1) Ltol1, (2) Ltol2,
//          (3) small, (4) Utol1, (5) Utol2, (6) Uspace, (7) dens1,
//          (8) dens2.
// Outputs: the factors in a, indc, indr, p, q, lenc, lenr, locc, locr;
//          w(j) <= 0 marks apparently dependent columns; luparm(10:30)
//          and parmlu(10:16) statistics; inform as in LUSOL:
//          0 ok, 1 singular, 3 index out of range, 4 duplicate entry,
//          7 lena too small (see luparm(13) minlen), 8 internal error,
//          9 TSP found no diagonal pivot, 10 other fatal error,
//          11 (not in LUSOL) some a(l), l <= nelem, is NaN or Inf: the
//          call returns before touching the entries; luparm(10:30) and
//          parmlu(10:16) are set as for the other error returns.
//          inform 11 checks the input only. Finite entries whose
//          elimination overflows are not detected: lu1fac can then return
//          inform 0 or 1 with Inf or NaN in the factors (Umax = parmlu(12)
//          is Inf). Scale A so that its entries are far from the overflow
//          threshold.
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
// inform = 0, or 1 if the system appears incompatible (parmlu(20) resid).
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
// 7 lena too small, 8 jrep out of range.
void lu8rpc(Index mode1, Index mode2, Index m, Index n, Index jrep, double* v, double* w,
            Index lena, Index* luparm, double* parmlu, double* a, Index* indc, Index* indr,
            Index* p, Index* q, Index* lenc, Index* lenr, Index* locc, Index* locr,
            Index& inform, double& diag, double& vnorm);

// lu8adc adds a(new) as the n-th column of A (dimension grows from n-1
// to n: arrays indexed by column must have room for n entries).
// Sets locc(n) = 0 and q(n) = n, then calls lu8rpc(0, mode, ..., jrep = n)
// with luparm(2) temporarily set to -1 (restored on exit).
// mode 1: v holds a(new); mode 2: v satisfies L v = a(new); on exit
// L v = a(new) in both cases. w is not used.
// inform: 0 rank unchanged, 1 rank increased, 7 lena too small (other
// lu8rpc codes are passed through).
void lu8adc(Index mode, Index m, Index n, double* v, double* w, Index lena, Index* luparm,
            double* parmlu, double* a, Index* indc, Index* indr, Index* p, Index* q,
            Index* lenc, Index* lenr, Index* locc, Index* locr, Index& inform, double& diag,
            double& vnorm);

// lu8adr adds the row w as the m-th row of A (dimension grows from m-1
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
// [1, n].
void lu8dlc(Index m, Index n, Index jdel, Index lena, Index* luparm, double* parmlu, double* a,
            Index* indc, Index* indr, Index* p, Index* q, Index* lenc, Index* lenr,
            Index* locc, Index* locr, Index& inform);

// lu8dlr deletes row idel of A as the rank-one modification
// A - e(idel) w' (via lu8mod), then renumbers rows so row idel (now
// zero) becomes row m and rows idel+1..m shift up; m does not change.
// mode 1: the old row is computed from the factors into w;
// mode 2: w holds the old row. v is workspace (length m).
// luparm(2) is set to -1 during the call and restored on exit.
// inform: -1 rank decreased, 0 same, 1 increased, 7 lena too small,
// 8 idel not in [1, m].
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
// v is workspace (length m). luparm(2) is set to -1 during the call and
// restored on exit.
// inform: -1 rank decreased, 0 same, 1 increased, 7 lena too small,
// 8 irep not in [1, m].
void lu8rpr(Index mode1, Index mode2, Index m, Index n, Index irep, double* v, double* w,
            double* wnew, Index lena, Index* luparm, double* parmlu, double* a, Index* indc,
            Index* indr, Index* p, Index* q, Index* lenc, Index* lenr, Index* locc,
            Index* locr, Index& inform);

}  // namespace lusol

#endif  // LUSOL_LUSOL_HPP
