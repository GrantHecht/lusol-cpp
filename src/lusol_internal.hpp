// SPDX-License-Identifier: MIT OR BSD-3-Clause
// Copyright (c) 2016 Systems Optimization Laboratory (LUSOL)
// Copyright (c) 2026 Grant Hecht (C++ port)
//
// Internal declarations shared by the translation units of the port.
//
// Conventions used throughout the port (see also README.md):
//  * Array parameters are raw pointers to the first element. During the
//    conversion to 0-based indexing (stage 2) the remaining 1-based
//    accesses are written x[i - 1] until they are converted.
//  * Pointer parameters carry `__restrict`, reflecting Fortran's rule that
//    a dummy argument that is modified does not alias another one.
//  * Labels and `goto` follow the Fortran control flow where that keeps
//    the port line-for-line comparable with the reference.
#ifndef LUSOL_INTERNAL_HPP
#define LUSOL_INTERNAL_HPP

#include "lusol/lusol.hpp"

#include <cmath>

namespace lusol::detail {

inline constexpr double kZero = 0.0;
inline constexpr double kOne = 1.0;

// Declarations of the internal routines (definitions in lusol1/6/7/7b.cpp).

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

void lu1ful(Index m, Index n, Index lena, Index lenD, Index lu1, bool TPP, Index mleft,
            Index nleft, Index nrank, Index nrowu, Index& lenL, Index& lenU, Index& nsing,
            bool keepLU, double small, double* a, double* d,
            Index* __restrict indc, Index* __restrict indr, Index* __restrict p,
            Index* __restrict q, Index* __restrict lenc, Index* __restrict lenr,
            Index* __restrict locc, Index* __restrict ipinv, Index* __restrict ipvt);

void lu1DPP(double* __restrict a, Index lda, Index m, Index n, double small, Index& nsing,
            Index* __restrict ipvt, Index* __restrict q);

void lu1DCP(double* __restrict a, Index lda, Index m, Index n, double small, Index& nsing,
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

void lu7add(Index m, Index n, Index jadd, double* __restrict v, Index lena,
            Index* __restrict luparm, double* __restrict parmlu, Index& lenL, Index& lenU,
            Index& lrow, Index nrank, double* __restrict a, Index* __restrict indr,
            const Index* __restrict p, Index* __restrict lenr, Index* __restrict locr,
            Index& inform, Index& klast, double& vnorm);

void lu7cyc(Index kfirst, Index klast, Index* __restrict p);

void lu7elm(Index m, Index n, Index jelm, const double* __restrict v, Index lena,
            Index* __restrict luparm, double* __restrict parmlu, Index& lenL, Index lenU,
            Index& lrow, Index nrank, double* __restrict a, Index* __restrict indc,
            Index* __restrict indr, Index* __restrict p, const Index* __restrict q,
            Index* __restrict lenr, Index* __restrict locc, Index* __restrict locr,
            Index& inform, double& diag);

void lu7for(Index m, Index n, Index kfirst, Index klast, Index lena,
            Index* __restrict luparm, double* __restrict parmlu, Index& lenL, Index& lenU,
            Index& lrow, double* __restrict a, Index* __restrict indc,
            Index* __restrict indr, Index* __restrict p, const Index* __restrict q,
            Index* __restrict lenr, Index* __restrict locc, Index* __restrict locr,
            Index& inform, double& diag);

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
            Index* __restrict locr);

void lu7bak(Index m, Index n, Index kfirst, Index klast, const double* __restrict c,
            Index lena, Index* __restrict luparm, double* __restrict parmlu, Index& lenL,
            Index& lenU, Index& lrow, double* __restrict a, Index* __restrict indc,
            Index* __restrict indr, Index* __restrict p, const Index* __restrict q,
            Index* __restrict lenr, Index* __restrict locc, Index* __restrict locr,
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

void shift_index_contents(Index d, Index m, Index n, Index lena, Index* luparm, Index* indc,
                          Index* indr, Index* p, Index* q, Index* locc, Index* locr,
                          Index* iploc, Index* iqloc, Index* ipinv, Index* iqinv);

}  // namespace lusol::detail

// TEMPORARY (conversion to 0-based indexing): the not yet converted bodies of
// the public routines, on 1-based index contents (lusol_shift.cpp).
namespace lusol {
void lu1fac_1b(Index m, Index n, Index nelem, Index lena, Index* luparm, double* parmlu, double* a, Index* indc, Index* indr, Index* p, Index* q, Index* lenc, Index* lenr, Index* locc, Index* locr, Index* iploc, Index* iqloc, Index* ipinv, Index* iqinv, double* w, Index& inform);
void lu6sol_1b(Index mode, Index m, Index n, double* v, double* w, Index lena, Index* luparm, double* parmlu, const double* a, const Index* indc, const Index* indr, const Index* p, const Index* q, const Index* lenc, const Index* lenr, const Index* locc, const Index* locr, Index& inform);
void lu6mul_1b(Index mode, Index m, Index n, double* v, double* w, Index lena, Index* luparm, double* parmlu, const double* a, const Index* indc, const Index* indr, const Index* p, const Index* q, const Index* lenc, const Index* lenr, const Index* locc, const Index* locr);
void lu8rpc_1b(Index mode1, Index mode2, Index m, Index n, Index jrep, double* v, double* w, Index lena, Index* luparm, double* parmlu, double* a, Index* indc, Index* indr, Index* p, Index* q, Index* lenc, Index* lenr, Index* locc, Index* locr, Index& inform, double& diag, double& vnorm);
void lu8adc_1b(Index mode, Index m, Index n, double* v, double* w, Index lena, Index* luparm, double* parmlu, double* a, Index* indc, Index* indr, Index* p, Index* q, Index* lenc, Index* lenr, Index* locc, Index* locr, Index& inform, double& diag, double& vnorm);
void lu8adr_1b(Index m, Index n, double* w, Index lena, Index* luparm, double* parmlu, double* a, Index* indc, Index* indr, Index* p, Index* q, Index* lenc, Index* lenr, Index* locc, Index* locr, Index& inform, double& diag);
void lu8dlc_1b(Index m, Index n, Index jdel, Index lena, Index* luparm, double* parmlu, double* a, Index* indc, Index* indr, Index* p, Index* q, Index* lenc, Index* lenr, Index* locc, Index* locr, Index& inform);
void lu8dlr_1b(Index mode, Index m, Index n, Index idel, double* v, double* w, Index lena, Index* luparm, double* parmlu, double* a, Index* indc, Index* indr, Index* p, Index* q, Index* lenc, Index* lenr, Index* locc, Index* locr, Index& inform);
void lu8mod_1b(Index mode, Index m, Index n, double beta, double* v, double* w, Index lena, Index* luparm, double* parmlu, double* a, Index* indc, Index* indr, Index* p, Index* q, Index* lenc, Index* lenr, Index* locc, Index* locr, Index& inform);
void lu8rpr_1b(Index mode1, Index mode2, Index m, Index n, Index irep, double* v, double* w, double* wnew, Index lena, Index* luparm, double* parmlu, double* a, Index* indc, Index* indr, Index* p, Index* q, Index* lenc, Index* lenr, Index* locc, Index* locr, Index& inform);
}  // namespace lusol

#endif  // LUSOL_INTERNAL_HPP
