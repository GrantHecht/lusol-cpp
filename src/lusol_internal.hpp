// SPDX-License-Identifier: MIT OR BSD-3-Clause
// Copyright (c) 2016 Systems Optimization Laboratory (LUSOL)
// Copyright (c) 2026 Grant Hecht (C++ port)
//
// Internal declarations shared by the translation units of the port.
//
// Conventions used throughout the port (see also README.md):
//  * Every array keeps LUSOL's 1-based meaning. A raw pointer parameter
//    `x_` points at element 1 of the Fortran array; the local accessor
//    `F1 x{x_}` makes `x(i)` read exactly like the Fortran source.
//  * Pointer parameters carry `__restrict`, reflecting Fortran's rule that
//    a dummy argument that is modified does not alias another one.
//  * Labels and `goto` follow the Fortran control flow where that keeps
//    the port line-for-line comparable with the reference.
#ifndef LUSOL_INTERNAL_HPP
#define LUSOL_INTERNAL_HPP

#include "lusol/lusol.hpp"

#include <cmath>

namespace lusol::detail {

// 1-based view of a Fortran array.
template <class T>
struct F1 {
  T* p;
  T& operator()(Index i) const noexcept { return p[i - 1]; }
};

template <class T>
F1(T*) -> F1<T>;

inline constexpr double kZero = 0.0;
inline constexpr double kOne = 1.0;

// Declarations of the internal routines (definitions in lusol1/6/7/7b.cpp).

void lu1fad(Index m, Index n, Index nelem, Index lena, Index* __restrict luparm_,
            double* __restrict parmlu_, double* __restrict a_, Index* __restrict indc_,
            Index* __restrict indr_, Index* __restrict p_, Index* __restrict q_,
            Index* __restrict lenc_, Index* __restrict lenr_, Index* __restrict locc_,
            Index* __restrict locr_, Index* __restrict iploc_, Index* __restrict iqloc_,
            Index* __restrict ipinv_, Index* __restrict iqinv_, double* __restrict w_,
            Index lenH, double* Ha_, Index* Hj_, Index* Hk_, double* Amaxr_, Index& inform,
            Index& lenL, Index& lenU, Index& minlen, Index& mersum, Index& nUtri,
            Index& nLtri, Index& ndens1, Index& ndens2, Index& nrank, Index nslack,
            double& Lmax, double& Umax, double& DUmax, double& DUmin, double& Akmax);

void lu1gau(Index m, Index melim, Index ncold, Index nspare, double small, Index lpivc1,
            Index lpivc2, Index& lfirst, Index lpivr2, Index lfree, Index minfre,
            Index& ilast, Index& jlast, Index& lrow, Index& lcol, Index& lu, Index& nfill,
            double* __restrict a_, Index* __restrict indc_, Index* __restrict indr_,
            Index* __restrict lenc_, Index* __restrict lenr_, Index* __restrict locc_,
            const Index* __restrict locr_, const Index* __restrict mark_,
            const double* __restrict al_, Index* __restrict markl_,
            const double* __restrict au_, Index* __restrict ifill_,
            Index* __restrict jfill_);

void lu1mar(Index m, Index n, Index lena, Index maxmn, bool TCP, double aijtol, double Ltol,
            Index maxcol, Index maxrow, Index& ibest, Index& jbest, Index& mbest,
            const double* __restrict a_, const Index* __restrict indc_,
            const Index* __restrict indr_, const Index* __restrict p_,
            const Index* __restrict q_, const Index* __restrict lenc_,
            const Index* __restrict lenr_, const Index* __restrict locc_,
            const Index* __restrict locr_, const Index* __restrict iploc_,
            const Index* __restrict iqloc_);

void lu1mRP(Index m, Index n, Index lena, Index maxmn, double Ltol, Index maxcol,
            Index maxrow, Index& ibest, Index& jbest, Index& mbest,
            const double* __restrict a_, const Index* __restrict indc_,
            const Index* __restrict indr_, const Index* __restrict p_,
            const Index* __restrict q_, const Index* __restrict lenc_,
            const Index* __restrict lenr_, const Index* __restrict locc_,
            const Index* __restrict locr_, const Index* __restrict iploc_,
            const Index* __restrict iqloc_, const double* __restrict Amaxr_);

void lu1mCP(Index m, Index n, Index lena, double aijtol, Index& ibest, Index& jbest,
            Index& mbest, const double* __restrict a_, const Index* __restrict indc_,
            const Index* __restrict indr_, const Index* __restrict lenc_,
            const Index* __restrict lenr_, const Index* __restrict locc_, Index Hlen,
            const double* __restrict Ha_, const Index* __restrict Hj_);

void lu1mSP(Index m, Index n, Index lena, Index maxmn, double Ltol, Index maxcol,
            Index& ibest, Index& jbest, Index& mbest, const double* __restrict a_,
            const Index* __restrict indc_, const Index* __restrict q_,
            const Index* __restrict locc_, const Index* __restrict iqloc_);

void lu1pen(Index m, Index melim, Index ncold, Index nspare, Index& ilast, Index lpivc1,
            Index lpivc2, Index lpivr1, Index lpivr2, Index& lrow, Index* __restrict lenc_,
            Index* __restrict lenr_, const Index* __restrict locc_, Index* __restrict locr_,
            Index* __restrict indc_, Index* __restrict indr_, const Index* __restrict ifill_,
            const Index* __restrict jfill_);

void lu1mxc(Index k1, Index k2, const Index* __restrict q_, double* __restrict a_,
            Index* __restrict indc_, const Index* __restrict lenc_,
            const Index* __restrict locc_);

void lu1mxr(Index mark, Index k1, Index k2, Index m, Index n, Index lena, Index& inform,
            const double* __restrict a_, const Index* __restrict indc_,
            const Index* __restrict lenc_, const Index* __restrict locc_,
            const Index* __restrict indr_, const Index* __restrict lenr_,
            const Index* __restrict locr_, const Index* __restrict p_,
            Index* __restrict markc_, Index* __restrict markr_, double* __restrict Amaxr_,
            Index* __restrict cols_);

void lu1or1(Index m, Index n, Index nelem, Index lena, double small, double* __restrict a_,
            Index* __restrict indc_, Index* __restrict indr_, Index* __restrict lenc_,
            Index* __restrict lenr_, double& Amax, Index& numnz, Index& lerr,
            Index& inform);

void lu1or2(Index n, Index numa, Index lena, double* __restrict a_, Index* __restrict inum_,
            Index* __restrict jnum_, const Index* __restrict lenc_, Index* __restrict locc_);

void lu1or3(Index m, Index n, Index lena, const Index* __restrict indc_,
            const Index* __restrict lenc_, const Index* __restrict locc_,
            Index* __restrict iw_, Index& lerr, Index& inform);

void lu1or4(Index m, Index n, Index nelem, Index lena, const Index* __restrict indc_,
            Index* __restrict indr_, const Index* __restrict lenc_,
            const Index* __restrict lenr_, const Index* __restrict locc_,
            Index* __restrict locr_);

void lu1pq1(Index m, Index n, const Index* __restrict len_, Index* __restrict iperm_,
            Index* __restrict loc_, Index* __restrict inv_, Index* __restrict num_);

void lu1pq2(Index nzpiv, Index& nzchng, Index* __restrict indr_,
            const Index* __restrict lenold_, const Index* __restrict lennew_,
            Index* __restrict iqloc_, Index* __restrict q_, Index* __restrict iqinv_);

void lu1pq3(Index n, const Index* __restrict len_, Index* __restrict iperm_,
            Index* __restrict iw_, Index& nrank);

void lu1rec(Index n, bool reals, Index* __restrict luparm_, Index& ltop, Index& ilast,
            Index lena, double* __restrict a_, Index* __restrict ind_,
            Index* __restrict lenc_, Index* __restrict locc_);

void lu1slk(Index m, Index n, Index lena, const Index* __restrict q_,
            const Index* __restrict iqloc_, const double* __restrict a_,
            const Index* __restrict indc_, const Index* __restrict locc_, Index& nslack,
            double* __restrict w_);

void lu1ful(Index m, Index n, Index lena, Index lenD, Index lu1, bool TPP, Index mleft,
            Index nleft, Index nrank, Index nrowu, Index& lenL, Index& lenU, Index& nsing,
            bool keepLU, double small, double* __restrict a_, double* __restrict d_,
            Index* __restrict indc_, Index* __restrict indr_, Index* __restrict p_,
            Index* __restrict q_, Index* __restrict lenc_, Index* __restrict lenr_,
            Index* __restrict locc_, Index* __restrict ipinv_, Index* __restrict ipvt_);

void lu1DPP(double* __restrict a_, Index lda, Index m, Index n, double small, Index& nsing,
            Index* __restrict ipvt_, Index* __restrict q_);

void lu1DCP(double* __restrict a_, Index lda, Index m, Index n, double small, Index& nsing,
            Index* __restrict ipvt_, Index* __restrict q_);

Index jdamax(Index n, const double* __restrict x_, Index incx);

void Hbuild(double* __restrict Ha_, Index* __restrict Hj_, Index* __restrict Hk_, Index N,
            Index Nk, Index& hops);

void Hchange(double* __restrict Ha_, Index* __restrict Hj_, Index* __restrict Hk_, Index N,
             Index Nk, Index k, double v, Index jv, Index& hops);

void Hdelete(double* __restrict Ha_, Index* __restrict Hj_, Index* __restrict Hk_, Index Nin,
             Index& N, Index Nk, Index k, Index& hops);

void Hdown(double* __restrict Ha_, Index* __restrict Hj_, Index* __restrict Hk_, Index N,
           Index Nk, Index kk, Index& hops);

void Hinsert(double* __restrict Ha_, Index* __restrict Hj_, Index* __restrict Hk_, Index& N,
             Index Nk, double v, Index jv, Index& hops);

void Hup(double* __restrict Ha_, Index* __restrict Hj_, Index* __restrict Hk_, Index N,
         Index Nk, Index kk, Index& hops);

void lu6L(Index& inform, Index m, Index n, double* __restrict v_, Index lena,
          Index* __restrict luparm_, double* __restrict parmlu_, const double* __restrict a_,
          const Index* __restrict indc_, const Index* __restrict indr_,
          const Index* __restrict lenc_);

void lu6Lt(Index& inform, Index m, Index n, double* __restrict v_, Index lena,
           Index* __restrict luparm_, double* __restrict parmlu_, const double* __restrict a_,
           const Index* __restrict indc_, const Index* __restrict indr_,
           const Index* __restrict lenc_);

void lu6U(Index& inform, Index m, Index n, double* __restrict v_, double* __restrict w_,
          Index lena, Index* __restrict luparm_, double* __restrict parmlu_,
          const double* __restrict a_, const Index* __restrict indr_,
          const Index* __restrict p_, const Index* __restrict q_,
          const Index* __restrict lenr_, const Index* __restrict locr_);

void lu6Ut(Index& inform, Index m, Index n, double* __restrict v_, double* __restrict w_,
           Index lena, Index* __restrict luparm_, double* __restrict parmlu_,
           const double* __restrict a_, const Index* __restrict indr_,
           const Index* __restrict p_, const Index* __restrict q_,
           const Index* __restrict lenr_, const Index* __restrict locr_);

void lu6LD(Index& inform, Index mode, Index m, Index n, double* __restrict v_, Index lena,
           Index* __restrict luparm_, double* __restrict parmlu_, const double* __restrict a_,
           const Index* __restrict indc_, const Index* __restrict indr_,
           const Index* __restrict lenc_, const Index* __restrict locr_);

void lu6chk(Index mode, Index m, Index n, Index nslack, double* __restrict w_, Index lena,
            Index* __restrict luparm_, double* __restrict parmlu_,
            const double* __restrict a_, const Index* __restrict indc_,
            const Index* __restrict indr_, const Index* __restrict p_,
            const Index* __restrict q_, const Index* __restrict lenc_,
            const Index* __restrict lenr_, const Index* __restrict locc_,
            const Index* __restrict locr_, Index& inform);

void lu7add(Index m, Index n, Index jadd, double* __restrict v_, Index lena,
            Index* __restrict luparm_, double* __restrict parmlu_, Index& lenL, Index& lenU,
            Index& lrow, Index nrank, double* __restrict a_, Index* __restrict indr_,
            const Index* __restrict p_, Index* __restrict lenr_, Index* __restrict locr_,
            Index& inform, Index& klast, double& vnorm);

void lu7cyc(Index kfirst, Index klast, Index* __restrict p_);

void lu7elm(Index m, Index n, Index jelm, const double* __restrict v_, Index lena,
            Index* __restrict luparm_, double* __restrict parmlu_, Index& lenL, Index lenU,
            Index& lrow, Index nrank, double* __restrict a_, Index* __restrict indc_,
            Index* __restrict indr_, Index* __restrict p_, const Index* __restrict q_,
            Index* __restrict lenr_, Index* __restrict locc_, Index* __restrict locr_,
            Index& inform, double& diag);

void lu7for(Index m, Index n, Index kfirst, Index klast, Index lena,
            Index* __restrict luparm_, double* __restrict parmlu_, Index& lenL, Index& lenU,
            Index& lrow, double* __restrict a_, Index* __restrict indc_,
            Index* __restrict indr_, Index* __restrict p_, const Index* __restrict q_,
            Index* __restrict lenr_, Index* __restrict locc_, Index* __restrict locr_,
            Index& inform, double& diag);

void lu7rnk(Index m, Index n, Index jsing, Index lena, double* __restrict parmlu_,
            Index& lenL, Index& lenU, Index& lrow, Index& nrank, double* __restrict a_,
            Index* __restrict indc_, Index* __restrict indr_, const Index* __restrict p_,
            Index* __restrict q_, Index* __restrict lenr_, Index* __restrict locc_,
            Index* __restrict locr_, Index& inform, double& diag);

void lu7zap(Index m, Index n, Index jzap, Index& kzap, Index lena, Index& lenU, Index& lrow,
            Index nrank, double* __restrict a_, Index* __restrict indr_,
            const Index* __restrict p_, const Index* __restrict q_, Index* __restrict lenr_,
            const Index* __restrict locr_);

// lusol7b.cpp (used by the lusol8b.cpp updates).

void lu7asv(Index m, Index n, Index iv, Index lenw, Index lw1, Index lw2, Index marker,
            double wmult, Index lena, Index* __restrict luparm_, double* __restrict parmlu_,
            Index& lenU, Index& lrow, double* __restrict a_, Index* __restrict indc_,
            Index* __restrict indr_, Index* __restrict lenr_, const Index* __restrict locc_,
            Index* __restrict locr_);

void lu7bak(Index m, Index n, Index kfirst, Index klast, const double* __restrict c_,
            Index lena, Index* __restrict luparm_, double* __restrict parmlu_, Index& lenL,
            Index& lenU, Index& lrow, double* __restrict a_, Index* __restrict indc_,
            Index* __restrict indr_, Index* __restrict p_, const Index* __restrict q_,
            Index* __restrict lenr_, Index* __restrict locc_, Index* __restrict locr_,
            Index& inform);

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

}  // namespace lusol::detail

#endif  // LUSOL_INTERNAL_HPP
