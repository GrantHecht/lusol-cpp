// SPDX-License-Identifier: MIT OR BSD-3-Clause
// Copyright (c) 2016 Systems Optimization Laboratory (LUSOL)
// Copyright (c) 2026 Grant Hecht (C++ port)
//
// Internal declarations shared by the translation units of the port.
//
// Conventions used throughout the port (see also README.md):
//  * Array parameters are raw pointers to the first element, and every
//    index is 0-based: array contents, positions in a/indc/indr, pivot
//    positions k in p and q, and the index arguments. Where LUSOL uses 0
//    for "none" (no column, not marked, a free slot, an empty file) the
//    port uses -1. Counts (lengths, nrank, lenL, lenU) are as in LUSOL, so
//    the last pivot is at position nrank-1 and the L file occupies
//    positions lena-lenL .. lena-1. Arrays indexed by a count c = 1..n
//    (lu1pq1's num and loc, and lu1fad's iploc and iqloc, which are indexed
//    by the number of nonzeros of a row or column) are accessed as
//    x[c - 1]: c is a count, not an index.
//  * Pointer parameters carry `__restrict`, reflecting Fortran's rule that
//    a dummy argument that is modified does not alias another one.
//  * Labels and `goto` follow the Fortran control flow where that keeps
//    the port line-for-line comparable with the reference.
#ifndef LUSOL_INTERNAL_HPP
#define LUSOL_INTERNAL_HPP

#include "lusol/routines.hpp"

#include <cmath>
#include <limits>

namespace lusol::detail {

inline constexpr double kZero = 0.0;
inline constexpr double kOne = 1.0;

// False for NaN and +-Inf (the test jdamax makes).
inline bool is_finite(double x) noexcept {
  return std::abs(x) <= std::numeric_limits<double>::max();
}

// True if x[0..len) holds no NaN or Inf (len <= 0: true). Branch-free, so
// that the compilers vectorize it.
inline bool all_finite(const double* __restrict x, Index len) noexcept {
  bool ok = true;
  for (Index l = 0; l < len; ++l) ok &= is_finite(x[l]);
  return ok;
}

// Marks a routine that runs only on an error path: kept out of line (and, for
// GCC and Clang, placed with the cold code) so that it does not change the code
// generated for the routine that calls it.
#if defined(__GNUC__) || defined(__clang__)
#define LUSOL_COLD __attribute__((noinline, cold))
#elif defined(_MSC_VER)
#define LUSOL_COLD __declspec(noinline)
#else
#define LUSOL_COLD
#endif

// Placed before a loop over one row of U (typically one to a few entries):
// keeps Clang from unrolling it. The library is built with -ffp-contract=off,
// and then Clang unrolls such a loop four-fold with a remainder prologue,
// which for these trip counts costs about a quarter more instructions in lu6U
// than the rolled loop that GCC and gfortran produce. The order of the
// floating-point operations is the same either way. Only lu6U has it: the
// same pragma on the loops of lu6L, lu6Lt and lu6Ut made the solves slower
// on other matrices (measured).
#if defined(__clang__)
#define LUSOL_SHORT_LOOP _Pragma("clang loop unroll(disable)")
#else
#define LUSOL_SHORT_LOOP
#endif

// Storage growth inside the update routines (used by lusol::Factorization).
// LUSOL's update routines return inform 7 when, after a compression, fewer
// than `need` free entries remain before the L file. With a Growth, they call
// grow() there instead: it must enlarge the storage so that entries [0, tail)
// keep their positions and entries [tail, lena) move to the end of the new
// storage (the L file and, in lu7bak and lu8mod, the entries packed in front
// of it), store the new arrays and length in the Growth, and return true; or
// return false (the routine then returns inform 7). The routines keep a, indc,
// indr and lena of the Growth current, and reload theirs after every call
// that may grow. The raw routines use the instantiation kGrow = false, whose
// growth branches are compiled out.
enum GrowthSite : int {
  kGrowLu7add = 1,     // lu7add: room for a row of U moved to the end of the row file
  kGrowLu7elm = 2,     // lu7elm: room for the new column of L
  kGrowLu7for = 3,     // lu7for: room for row iw moved to the end, filled in completely
  kGrowLu7bak = 4,     // lu7bak: room for row v moved to the end
  kGrowLu8adr = 5,     // lu8adr: room for the new row
  kGrowLu8modW = 6,    // lu8mod: room to pack w in front of L
  kGrowLu8modRow = 7,  // lu8mod: room before adding w to a row above kfirst
  kGrowLu8modIw = 8,   // lu8mod: room before adding w to row iw
};
inline constexpr int kGrowthSites = 8;

struct Growth {
  double* a = nullptr;
  Index* indc = nullptr;
  Index* indr = nullptr;
  Index lena = 0;
  void* owner = nullptr;
  bool (*grow)(Growth& g, Index tail, Index need, int site) = nullptr;
};

// Calls g->grow with the caller's current arrays (so the compiler sees them
// passed to the call) and reloads them. Always false when !kGrow.
template <bool kGrow, class PA, class PC, class PR>
inline bool grow_storage(Growth* g, int site, Index tail, Index need, PA& a, PC& indc, PR& indr,
                         Index& lena) {
  if constexpr (!kGrow) {
    (void)g, (void)site, (void)tail, (void)need, (void)a, (void)indc, (void)indr, (void)lena;
    return false;
  } else {
    g->a = a;
    g->indc = indc;
    g->indr = indr;
    g->lena = lena;
    if (!g->grow(*g, tail, need, site)) return false;
    a = g->a;
    indc = g->indc;
    indr = g->indr;
    lena = g->lena;
    return true;
  }
}

// lu1rec gives every empty row a free slot, so a compression can make the
// row file longer: up to (nonzeros in rows) + (empty rows) entries. When that
// passes `tail`, the compression would overwrite what lies there (the L file,
// or w packed in front of it), and without growth the routine then returns
// inform 7. With growth, the storage grows first, by enough for the compressed
// file and minfre free entries; `delta` returns how far [tail, lena) moved.
template <bool kGrow, class PA, class PC, class PR>
inline bool grow_before_compression(Growth* g, int site, Index tail, Index minfre, Index m,
                                    const Index* __restrict lenr, PA& a, PC& indc, PR& indr,
                                    Index& lena, Index& delta) {
  delta = 0;
  if constexpr (!kGrow) {
    (void)g, (void)site, (void)tail, (void)minfre, (void)m, (void)lenr, (void)a, (void)indc,
        (void)indr, (void)lena;
    return true;
  } else {
    Index len = 0;
    for (Index i = 0; i < m; ++i) len += lenr[i] > 0 ? lenr[i] : (lenr[i] == 0 ? 1 : 0);
    const Index over = len - tail;
    if (over <= 0) return true;
    const Index old_lena = lena;
    if (!grow_storage<kGrow>(g, site, tail, over + minfre, a, indc, indr, lena)) return false;
    delta = lena - old_lena;
    return true;
  }
}

// Reloads the caller's arrays after a call that may have grown them.
template <bool kGrow, class PA, class PC, class PR>
inline void reload_storage(const Growth* g, PA& a, PC& indc, PR& indr, Index& lena) {
  if constexpr (kGrow) {
    a = g->a;
    indc = g->indc;
    indr = g->indr;
    lena = g->lena;
  } else {
    (void)g, (void)a, (void)indc, (void)indr, (void)lena;
  }
}

// Declarations of the internal routines (definitions in lusol1/6/7/7b.cpp).
//
// Not in the reference: lu1ful, lu1DPP and lu1DCP return false when they
// find a NaN or Inf in the dense matrix they factorize (lu1DPP and lu1DCP stop
// at once: their pivot search cannot continue), else true. nonfinite (the
// update utilities lu7add, lu7elm, lu7for, lu7asv, lu7bak) is set to true
// (never reset) when a NaN or Inf is found among the values the routine stores
// in L or U; they finish as in LUSOL, and the lu8 routines then return inform
// 12. See README, Differences from LUSOL.

void lu1fad(Index m, Index n, Index nelem, Index lena, Index* __restrict luparm,
            double* __restrict parmlu, double* __restrict a, Index* __restrict indc,
            Index* __restrict indr, Index* __restrict p, Index* __restrict q,
            Index* __restrict lenc, Index* __restrict lenr, Index* __restrict locc,
            Index* __restrict locr, Index* __restrict iploc, Index* __restrict iqloc,
            Index* __restrict ipinv, Index* __restrict iqinv, double* __restrict w,
            Index lenH, double* Ha, Index* Hj, Index* Hk, double* Amaxr, Index& inform,
            Index& lenL, Index& lenU, Index& minlen, Index& mersum, Index& nUtri,
            Index& nLtri, Index& ndens1, Index& ndens2, Index& nrank, Index nslack,
            double& Lmax, double& Umax, double& DUmax, double& DUmin, double& Akmax);

void lu1gau(Index m, Index melim, Index ncold, Index nspare, double small, Index lpivc1,
            Index lpivc2, Index& lfirst, Index lpivr2, Index lfree, Index minfre,
            Index& ilast, Index& jlast, Index& lrow, Index& lcol, Index& lu, Index& nfill,
            double* __restrict a, Index* __restrict indc, Index* __restrict indr,
            Index* __restrict lenc, Index* __restrict lenr, Index* __restrict locc,
            const Index* __restrict locr, const Index* __restrict mark,
            const double* __restrict al, Index* __restrict markl,
            const double* __restrict au, Index* __restrict ifill,
            Index* __restrict jfill);

void lu1mar(Index m, Index n, Index lena, Index maxmn, bool TCP, double aijtol, double Ltol,
            Index maxcol, Index maxrow, Index& ibest, Index& jbest, Index& mbest,
            const double* __restrict a, const Index* __restrict indc,
            const Index* __restrict indr, const Index* __restrict p,
            const Index* __restrict q, const Index* __restrict lenc,
            const Index* __restrict lenr, const Index* __restrict locc,
            const Index* __restrict locr, const Index* __restrict iploc,
            const Index* __restrict iqloc);

void lu1mRP(Index m, Index n, Index lena, Index maxmn, double Ltol, Index maxcol,
            Index maxrow, Index& ibest, Index& jbest, Index& mbest,
            const double* __restrict a, const Index* __restrict indc,
            const Index* __restrict indr, const Index* __restrict p,
            const Index* __restrict q, const Index* __restrict lenc,
            const Index* __restrict lenr, const Index* __restrict locc,
            const Index* __restrict locr, const Index* __restrict iploc,
            const Index* __restrict iqloc, const double* __restrict Amaxr);

void lu1mCP(Index m, Index n, Index lena, double aijtol, Index& ibest, Index& jbest,
            Index& mbest, const double* __restrict a, const Index* __restrict indc,
            const Index* __restrict indr, const Index* __restrict lenc,
            const Index* __restrict lenr, const Index* __restrict locc, Index Hlen,
            const double* __restrict Ha, const Index* __restrict Hj);

void lu1mSP(Index m, Index n, Index lena, Index maxmn, double Ltol, Index maxcol,
            Index& ibest, Index& jbest, Index& mbest, const double* __restrict a,
            const Index* __restrict indc, const Index* __restrict q,
            const Index* __restrict locc, const Index* __restrict iqloc);

void lu1pen(Index m, Index melim, Index ncold, Index nspare, Index& ilast, Index lpivc1,
            Index lpivc2, Index lpivr1, Index lpivr2, Index& lrow, Index* __restrict lenc,
            Index* __restrict lenr, const Index* __restrict locc, Index* __restrict locr,
            Index* __restrict indc, Index* __restrict indr, const Index* __restrict ifill,
            const Index* __restrict jfill);

void lu1mxc(Index k1, Index k2, const Index* __restrict q, double* __restrict a,
            Index* __restrict indc, const Index* __restrict lenc,
            const Index* __restrict locc);

void lu1mxr(Index mark, Index k1, Index k2, Index m, Index n, Index lena, Index& inform,
            const double* __restrict a, const Index* __restrict indc,
            const Index* __restrict lenc, const Index* __restrict locc,
            const Index* __restrict indr, const Index* __restrict lenr,
            const Index* __restrict locr, const Index* __restrict p,
            Index* __restrict markc, Index* __restrict markr, double* __restrict Amaxr,
            Index* __restrict cols);

void lu1or1(Index m, Index n, Index nelem, Index lena, double small, double* __restrict a,
            Index* __restrict indc, Index* __restrict indr, Index* __restrict lenc,
            Index* __restrict lenr, double& Amax, Index& numnz, Index& lerr,
            Index& inform);

void lu1or2(Index n, Index numa, Index lena, double* __restrict a, Index* __restrict inum,
            Index* __restrict jnum, const Index* __restrict lenc, Index* __restrict locc);

void lu1or3(Index m, Index n, Index lena, const Index* __restrict indc,
            const Index* __restrict lenc, const Index* __restrict locc,
            Index* __restrict iw, Index& lerr, Index& inform);

void lu1or4(Index m, Index n, Index nelem, Index lena, const Index* __restrict indc,
            Index* __restrict indr, const Index* __restrict lenc,
            const Index* __restrict lenr, const Index* __restrict locc,
            Index* __restrict locr);

void lu1pq1(Index m, Index n, const Index* __restrict len, Index* __restrict iperm,
            Index* __restrict loc, Index* __restrict inv, Index* __restrict num);

void lu1pq2(Index nzpiv, Index& nzchng, Index* __restrict indr,
            const Index* __restrict lenold, const Index* __restrict lennew,
            Index* __restrict iqloc, Index* __restrict q, Index* __restrict iqinv);

void lu1pq3(Index n, const Index* __restrict len, Index* __restrict iperm,
            Index* __restrict iw, Index& nrank);

void lu1rec(Index n, bool reals, Index* __restrict luparm, Index& ltop, Index& ilast,
            Index lena, double* __restrict a, Index* __restrict ind,
            Index* __restrict lenc, Index* __restrict locc);

void lu1slk(Index m, Index n, Index lena, const Index* __restrict q,
            const Index* __restrict iqloc, const double* __restrict a,
            const Index* __restrict indc, const Index* __restrict locc, Index& nslack,
            double* __restrict w);

bool lu1ful(Index m, Index n, Index lena, Index lenD, Index lu1, bool TPP, Index mleft,
            Index nleft, Index nrank, Index nrowu, Index& lenL, Index& lenU, Index& nsing,
            bool keepLU, double small, double* a, double* d,
            Index* __restrict indc, Index* __restrict indr, Index* __restrict p,
            Index* __restrict q, Index* __restrict lenc, Index* __restrict lenr,
            Index* __restrict locc, Index* __restrict ipinv, Index* __restrict ipvt);

bool lu1DPP(double* __restrict a, Index lda, Index m, Index n, double small, Index& nsing,
            Index* __restrict ipvt, Index* __restrict q);

bool lu1DCP(double* __restrict a, Index lda, Index m, Index n, double small, Index& nsing,
            Index* __restrict ipvt, Index* __restrict q);

Index jdamax(Index n, const double* __restrict x, Index incx);

void Hbuild(double* __restrict Ha, Index* __restrict Hj, Index* __restrict Hk, Index N,
            Index Nk, Index& hops);

void Hchange(double* __restrict Ha, Index* __restrict Hj, Index* __restrict Hk, Index N,
             Index Nk, Index k, double v, Index jv, Index& hops);

void Hdelete(double* __restrict Ha, Index* __restrict Hj, Index* __restrict Hk, Index Nin,
             Index& N, Index Nk, Index k, Index& hops);

void Hdown(double* __restrict Ha, Index* __restrict Hj, Index* __restrict Hk, Index N,
           Index Nk, Index kk, Index& hops);

void Hinsert(double* __restrict Ha, Index* __restrict Hj, Index* __restrict Hk, Index& N,
             Index Nk, double v, Index jv, Index& hops);

void Hup(double* __restrict Ha, Index* __restrict Hj, Index* __restrict Hk, Index N,
         Index Nk, Index kk, Index& hops);

void lu6L(Index& inform, Index m, Index n, double* __restrict v, Index lena,
          Index* __restrict luparm, double* __restrict parmlu, const double* __restrict a,
          const Index* __restrict indc, const Index* __restrict indr,
          const Index* __restrict lenc);

void lu6Lt(Index& inform, Index m, Index n, double* __restrict v, Index lena,
           Index* __restrict luparm, double* __restrict parmlu, const double* __restrict a,
           const Index* __restrict indc, const Index* __restrict indr,
           const Index* __restrict lenc);

void lu6U(Index& inform, Index m, Index n, double* __restrict v, double* __restrict w,
          Index lena, Index* __restrict luparm, double* __restrict parmlu,
          const double* __restrict a, const Index* __restrict indr,
          const Index* __restrict p, const Index* __restrict q,
          const Index* __restrict lenr, const Index* __restrict locr);

void lu6Ut(Index& inform, Index m, Index n, double* __restrict v, double* __restrict w,
           Index lena, Index* __restrict luparm, double* __restrict parmlu,
           const double* __restrict a, const Index* __restrict indr,
           const Index* __restrict p, const Index* __restrict q,
           const Index* __restrict lenr, const Index* __restrict locr);

void lu6LD(Index& inform, Index mode, Index m, Index n, double* __restrict v, Index lena,
           Index* __restrict luparm, double* __restrict parmlu, const double* __restrict a,
           const Index* __restrict indc, const Index* __restrict indr,
           const Index* __restrict lenc, const Index* __restrict locr);

void lu6chk(Index mode, Index m, Index n, Index nslack, double* __restrict w, Index lena,
            Index* __restrict luparm, double* __restrict parmlu,
            const double* __restrict a, const Index* __restrict indc,
            const Index* __restrict indr, const Index* __restrict p,
            const Index* __restrict q, const Index* __restrict lenc,
            const Index* __restrict lenr, const Index* __restrict locc,
            const Index* __restrict locr, Index& inform);

template <bool kGrow>
void lu7add(Index m, Index n, Index jadd, double* __restrict v, Index lena,
            Index* __restrict luparm, double* __restrict parmlu, Index& lenL, Index& lenU,
            Index& lrow, Index nrank, double* __restrict a, Index* __restrict indr,
            const Index* __restrict p, Index* __restrict lenr, Index* __restrict locr,
            Index& inform, Index& klast, double& vnorm, bool& nonfinite, Growth* g);

void lu7cyc(Index kfirst, Index klast, Index* __restrict p);

template <bool kGrow>
void lu7elm(Index m, Index n, Index jelm, const double* __restrict v, Index lena,
            Index* __restrict luparm, double* __restrict parmlu, Index& lenL, Index lenU,
            Index& lrow, Index nrank, double* __restrict a, Index* __restrict indc,
            Index* __restrict indr, Index* __restrict p, const Index* __restrict q,
            Index* __restrict lenr, Index* __restrict locc, Index* __restrict locr, Index& inform,
            double& diag, bool& nonfinite, Growth* g);

template <bool kGrow>
void lu7for(Index m, Index n, Index kfirst, Index klast, Index lena, Index* __restrict luparm,
            double* __restrict parmlu, Index& lenL, Index& lenU, Index& lrow, double* __restrict a,
            Index* __restrict indc, Index* __restrict indr, Index* __restrict p,
            const Index* __restrict q, Index* __restrict lenr, Index* __restrict locc,
            Index* __restrict locr, Index& inform, double& diag, bool& nonfinite, Growth* g);

void lu7rnk(Index m, Index n, Index jsing, Index lena, double* __restrict parmlu,
            Index& lenL, Index& lenU, Index& lrow, Index& nrank, double* __restrict a,
            Index* __restrict indc, Index* __restrict indr, const Index* __restrict p,
            Index* __restrict q, Index* __restrict lenr, Index* __restrict locc,
            Index* __restrict locr, Index& inform, double& diag);

void lu7zap(Index m, Index n, Index jzap, Index& kzap, Index lena, Index& lenU, Index& lrow,
            Index nrank, double* __restrict a, Index* __restrict indr,
            const Index* __restrict p, const Index* __restrict q, Index* __restrict lenr,
            const Index* __restrict locr);

// lusol7b.cpp (used by the lusol8b.cpp updates).

void lu7asv(Index m, Index n, Index iv, Index lenw, Index lw1, Index lw2, Index marker,
            double wmult, Index lena, Index* __restrict luparm, double* __restrict parmlu,
            Index& lenU, Index& lrow, double* __restrict a, Index* __restrict indc,
            Index* __restrict indr, Index* __restrict lenr, const Index* __restrict locc,
            Index* __restrict locr, bool& nonfinite);

template <bool kGrow>
void lu7bak(Index m, Index n, Index kfirst, Index klast, const double* __restrict c, Index lena,
            Index* __restrict luparm, double* __restrict parmlu, Index& lenL, Index& lenU,
            Index& lrow, double* __restrict a, Index* __restrict indc, Index* __restrict indr,
            Index* __restrict p, const Index* __restrict q, Index* __restrict lenr,
            Index* __restrict locc, Index* __restrict locr, Index& inform, bool& nonfinite,
            Growth* g);

// Boundary validation (lusol_check.cpp). Each throws std::invalid_argument.
void check_lu1fac_args(Index m, Index n, Index nelem, Index lena, const Index* luparm,
                       const double* parmlu, const double* a, const Index* indc,
                       const Index* indr, const Index* p, const Index* q, const Index* lenc,
                       const Index* lenr, const Index* locc, const Index* locr,
                       const Index* iploc, const Index* iqloc, const Index* ipinv,
                       const Index* iqinv, const double* w);
void check_lu6sol_args(Index mode, Index m, Index n, const double* v, const double* w,
                       Index lena, const Index* luparm, const double* parmlu, const double* a,
                       const Index* indc, const Index* indr, const Index* p, const Index* q,
                       const Index* lenc, const Index* lenr, const Index* locc,
                       const Index* locr);
// Common checks for the routines that use existing factors (lu6mul, lu8*).
void check_update_args(const char* routine, Index m, Index n, Index lena, const Index* luparm,
                       const double* parmlu, const double* a, const Index* indc,
                       const Index* indr, const Index* p, const Index* q, const Index* lenc,
                       const Index* lenr, const Index* locc, const Index* locr);
// Throws unless lo <= value <= hi.
void check_mode(const char* routine, const char* name, Index value, Index lo, Index hi);
// Throws if required and ptr is null.
void check_vector(const char* routine, const char* name, const void* ptr, bool required);

// The update routines of lusol::raw as templates (see Growth).
template <bool kGrow>
void lu8rpc_t(Index mode1, Index mode2, Index m, Index n, Index jrep, double* __restrict v_,
              double* __restrict w, Index lena, Index* __restrict luparm, double* __restrict parmlu,
              double* __restrict a, Index* __restrict indc, Index* __restrict indr,
              Index* __restrict p, Index* __restrict q, Index* __restrict lenc,
              Index* __restrict lenr, Index* __restrict locc, Index* __restrict locr, Index& inform,
              double& diag, double& vnorm, Growth* g);
template <bool kGrow>
void lu8adc_t(Index mode, Index m, Index n, double* __restrict v_, double* __restrict w, Index lena,
              Index* __restrict luparm, double* __restrict parmlu, double* __restrict a,
              Index* __restrict indc, Index* __restrict indr, Index* __restrict p,
              Index* __restrict q, Index* __restrict lenc, Index* __restrict lenr,
              Index* __restrict locc, Index* __restrict locr, Index& inform, double& diag,
              double& vnorm, Growth* g);
template <bool kGrow>
void lu8adr_t(Index m, Index n, double* __restrict w, Index lena, Index* __restrict luparm,
              double* __restrict parmlu, double* __restrict a, Index* __restrict indc,
              Index* __restrict indr, Index* __restrict ip, Index* __restrict iq,
              Index* __restrict lenc, Index* __restrict lenr, Index* __restrict locc,
              Index* __restrict locr, Index& inform, double& diag, Growth* g);
template <bool kGrow>
void lu8dlc_t(Index m, Index n, Index jdel, Index lena, Index* __restrict luparm,
              double* __restrict parmlu, double* __restrict a, Index* __restrict indc,
              Index* __restrict indr, Index* __restrict ip, Index* __restrict iq,
              Index* __restrict lenc, Index* __restrict lenr, Index* __restrict locc,
              Index* __restrict locr, Index& inform, Growth* g);
template <bool kGrow>
void lu8dlr_t(Index mode, Index m, Index n, Index idel, double* __restrict v, double* __restrict w_,
              Index lena, Index* __restrict luparm, double* __restrict parmlu, double* __restrict a,
              Index* __restrict indc, Index* __restrict indr, Index* __restrict ip,
              Index* __restrict q, Index* __restrict lenc, Index* __restrict lenr,
              Index* __restrict locc, Index* __restrict locr, Index& inform, Growth* g);
template <bool kGrow>
void lu8mod_t(Index mode, Index m, Index n, double beta, double* __restrict v, double* __restrict w,
              Index lena, Index* __restrict luparm, double* __restrict parmlu, double* __restrict a,
              Index* __restrict indc, Index* __restrict indr, Index* __restrict ip,
              Index* __restrict iq, Index* __restrict lenc, Index* __restrict lenr,
              Index* __restrict locc, Index* __restrict locr, Index& inform, Growth* g);
template <bool kGrow>
void lu8rpr_t(Index mode1, Index mode2, Index m, Index n, Index irep, double* __restrict v,
              double* __restrict w, double* __restrict wnew, Index lena, Index* __restrict luparm,
              double* __restrict parmlu, double* __restrict a, Index* __restrict indc,
              Index* __restrict indr, Index* __restrict p, Index* __restrict q,
              Index* __restrict lenc, Index* __restrict lenr, Index* __restrict locc,
              Index* __restrict locr, Index& inform, Growth* g);

}  // namespace lusol::detail

#endif  // LUSOL_INTERNAL_HPP
