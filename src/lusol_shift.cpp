// SPDX-License-Identifier: MIT OR BSD-3-Clause
// Copyright (c) 2026 Grant Hecht (C++ port)
//
// TEMPORARY (conversion to 0-based indexing): the public routines take and
// return 0-based index contents; the routines that are not yet converted
// work on 1-based contents. Each public routine shifts the index contents
// on entry and back on exit. This file disappears when the conversion is
// complete.
#include "lusol_internal.hpp"

namespace lusol {
namespace detail {

void shift_index_contents(Index d, Index m, Index n, Index lena, Index* luparm, Index* indc,
                          Index* indr, Index* p, Index* q, Index* locc, Index* locr,
                          Index* iploc, Index* iqloc, Index* ipinv, Index* iqinv) {
  auto add = [d](Index* x, Index len) {
    if (x)
      for (Index k = 0; k < len; ++k) x[k] += d;
  };
  add(indc, lena);
  add(indr, lena);
  add(p, m);
  add(locr, m);
  add(iqloc, m);
  add(ipinv, m);
  add(q, n);
  add(locc, n);
  add(iploc, n);
  add(iqinv, n);
  if (luparm) {
    luparm[11] += d;  // jsing
    luparm[18] += d;  // jumin
    luparm[24] += d;  // lrow
  }
}

}  // namespace detail

void lu1fac(Index m, Index n, Index nelem, Index lena, Index* luparm, double* parmlu, double* a, Index* indc, Index* indr, Index* p, Index* q, Index* lenc, Index* lenr, Index* locc, Index* locr, Index* iploc, Index* iqloc, Index* ipinv, Index* iqinv, double* w, Index& inform) {
  detail::shift_index_contents(+1, m, n, lena, luparm, indc, indr, p, q, locc, locr, iploc, iqloc, ipinv, iqinv);
  try {
    lu1fac_1b(m, n, nelem, lena, luparm, parmlu, a, indc, indr, p, q, lenc, lenr, locc, locr, iploc, iqloc, ipinv, iqinv, w, inform);
  } catch (...) {
    detail::shift_index_contents(-1, m, n, lena, luparm, indc, indr, p, q, locc, locr, iploc, iqloc, ipinv, iqinv);
    throw;
  }
  detail::shift_index_contents(-1, m, n, lena, luparm, indc, indr, p, q, locc, locr, iploc, iqloc, ipinv, iqinv);
}

void lu6sol(Index mode, Index m, Index n, double* v, double* w, Index lena, Index* luparm, double* parmlu, const double* a, const Index* indc, const Index* indr, const Index* p, const Index* q, const Index* lenc, const Index* lenr, const Index* locc, const Index* locr, Index& inform) {
  detail::shift_index_contents(+1, m, n, lena, luparm, const_cast<Index*>(indc), const_cast<Index*>(indr), const_cast<Index*>(p), const_cast<Index*>(q), const_cast<Index*>(locc), const_cast<Index*>(locr), nullptr, nullptr, nullptr, nullptr);
  try {
    lu6sol_1b(mode, m, n, v, w, lena, luparm, parmlu, a, indc, indr, p, q, lenc, lenr, locc, locr, inform);
  } catch (...) {
    detail::shift_index_contents(-1, m, n, lena, luparm, const_cast<Index*>(indc), const_cast<Index*>(indr), const_cast<Index*>(p), const_cast<Index*>(q), const_cast<Index*>(locc), const_cast<Index*>(locr), nullptr, nullptr, nullptr, nullptr);
    throw;
  }
  detail::shift_index_contents(-1, m, n, lena, luparm, const_cast<Index*>(indc), const_cast<Index*>(indr), const_cast<Index*>(p), const_cast<Index*>(q), const_cast<Index*>(locc), const_cast<Index*>(locr), nullptr, nullptr, nullptr, nullptr);
}

void lu6mul(Index mode, Index m, Index n, double* v, double* w, Index lena, Index* luparm, double* parmlu, const double* a, const Index* indc, const Index* indr, const Index* p, const Index* q, const Index* lenc, const Index* lenr, const Index* locc, const Index* locr) {
  detail::shift_index_contents(+1, m, n, lena, luparm, const_cast<Index*>(indc), const_cast<Index*>(indr), const_cast<Index*>(p), const_cast<Index*>(q), const_cast<Index*>(locc), const_cast<Index*>(locr), nullptr, nullptr, nullptr, nullptr);
  try {
    lu6mul_1b(mode, m, n, v, w, lena, luparm, parmlu, a, indc, indr, p, q, lenc, lenr, locc, locr);
  } catch (...) {
    detail::shift_index_contents(-1, m, n, lena, luparm, const_cast<Index*>(indc), const_cast<Index*>(indr), const_cast<Index*>(p), const_cast<Index*>(q), const_cast<Index*>(locc), const_cast<Index*>(locr), nullptr, nullptr, nullptr, nullptr);
    throw;
  }
  detail::shift_index_contents(-1, m, n, lena, luparm, const_cast<Index*>(indc), const_cast<Index*>(indr), const_cast<Index*>(p), const_cast<Index*>(q), const_cast<Index*>(locc), const_cast<Index*>(locr), nullptr, nullptr, nullptr, nullptr);
}

void lu8rpc(Index mode1, Index mode2, Index m, Index n, Index jrep, double* v, double* w, Index lena, Index* luparm, double* parmlu, double* a, Index* indc, Index* indr, Index* p, Index* q, Index* lenc, Index* lenr, Index* locc, Index* locr, Index& inform, double& diag, double& vnorm) {
  detail::shift_index_contents(+1, m, n, lena, luparm, indc, indr, p, q, locc, locr, nullptr, nullptr, nullptr, nullptr);
  try {
    lu8rpc_1b(mode1, mode2, m, n, jrep + 1, v, w, lena, luparm, parmlu, a, indc, indr, p, q, lenc, lenr, locc, locr, inform, diag, vnorm);
  } catch (...) {
    detail::shift_index_contents(-1, m, n, lena, luparm, indc, indr, p, q, locc, locr, nullptr, nullptr, nullptr, nullptr);
    throw;
  }
  detail::shift_index_contents(-1, m, n, lena, luparm, indc, indr, p, q, locc, locr, nullptr, nullptr, nullptr, nullptr);
}

void lu8adc(Index mode, Index m, Index n, double* v, double* w, Index lena, Index* luparm, double* parmlu, double* a, Index* indc, Index* indr, Index* p, Index* q, Index* lenc, Index* lenr, Index* locc, Index* locr, Index& inform, double& diag, double& vnorm) {
  detail::shift_index_contents(+1, m, n, lena, luparm, indc, indr, p, q, locc, locr, nullptr, nullptr, nullptr, nullptr);
  try {
    lu8adc_1b(mode, m, n, v, w, lena, luparm, parmlu, a, indc, indr, p, q, lenc, lenr, locc, locr, inform, diag, vnorm);
  } catch (...) {
    detail::shift_index_contents(-1, m, n, lena, luparm, indc, indr, p, q, locc, locr, nullptr, nullptr, nullptr, nullptr);
    throw;
  }
  detail::shift_index_contents(-1, m, n, lena, luparm, indc, indr, p, q, locc, locr, nullptr, nullptr, nullptr, nullptr);
}

void lu8adr(Index m, Index n, double* w, Index lena, Index* luparm, double* parmlu, double* a, Index* indc, Index* indr, Index* p, Index* q, Index* lenc, Index* lenr, Index* locc, Index* locr, Index& inform, double& diag) {
  detail::shift_index_contents(+1, m, n, lena, luparm, indc, indr, p, q, locc, locr, nullptr, nullptr, nullptr, nullptr);
  try {
    lu8adr_1b(m, n, w, lena, luparm, parmlu, a, indc, indr, p, q, lenc, lenr, locc, locr, inform, diag);
  } catch (...) {
    detail::shift_index_contents(-1, m, n, lena, luparm, indc, indr, p, q, locc, locr, nullptr, nullptr, nullptr, nullptr);
    throw;
  }
  detail::shift_index_contents(-1, m, n, lena, luparm, indc, indr, p, q, locc, locr, nullptr, nullptr, nullptr, nullptr);
}

void lu8dlc(Index m, Index n, Index jdel, Index lena, Index* luparm, double* parmlu, double* a, Index* indc, Index* indr, Index* p, Index* q, Index* lenc, Index* lenr, Index* locc, Index* locr, Index& inform) {
  detail::shift_index_contents(+1, m, n, lena, luparm, indc, indr, p, q, locc, locr, nullptr, nullptr, nullptr, nullptr);
  try {
    lu8dlc_1b(m, n, jdel + 1, lena, luparm, parmlu, a, indc, indr, p, q, lenc, lenr, locc, locr, inform);
  } catch (...) {
    detail::shift_index_contents(-1, m, n, lena, luparm, indc, indr, p, q, locc, locr, nullptr, nullptr, nullptr, nullptr);
    throw;
  }
  detail::shift_index_contents(-1, m, n, lena, luparm, indc, indr, p, q, locc, locr, nullptr, nullptr, nullptr, nullptr);
}

void lu8dlr(Index mode, Index m, Index n, Index idel, double* v, double* w, Index lena, Index* luparm, double* parmlu, double* a, Index* indc, Index* indr, Index* p, Index* q, Index* lenc, Index* lenr, Index* locc, Index* locr, Index& inform) {
  detail::shift_index_contents(+1, m, n, lena, luparm, indc, indr, p, q, locc, locr, nullptr, nullptr, nullptr, nullptr);
  try {
    lu8dlr_1b(mode, m, n, idel + 1, v, w, lena, luparm, parmlu, a, indc, indr, p, q, lenc, lenr, locc, locr, inform);
  } catch (...) {
    detail::shift_index_contents(-1, m, n, lena, luparm, indc, indr, p, q, locc, locr, nullptr, nullptr, nullptr, nullptr);
    throw;
  }
  detail::shift_index_contents(-1, m, n, lena, luparm, indc, indr, p, q, locc, locr, nullptr, nullptr, nullptr, nullptr);
}

void lu8mod(Index mode, Index m, Index n, double beta, double* v, double* w, Index lena, Index* luparm, double* parmlu, double* a, Index* indc, Index* indr, Index* p, Index* q, Index* lenc, Index* lenr, Index* locc, Index* locr, Index& inform) {
  detail::shift_index_contents(+1, m, n, lena, luparm, indc, indr, p, q, locc, locr, nullptr, nullptr, nullptr, nullptr);
  try {
    lu8mod_1b(mode, m, n, beta, v, w, lena, luparm, parmlu, a, indc, indr, p, q, lenc, lenr, locc, locr, inform);
  } catch (...) {
    detail::shift_index_contents(-1, m, n, lena, luparm, indc, indr, p, q, locc, locr, nullptr, nullptr, nullptr, nullptr);
    throw;
  }
  detail::shift_index_contents(-1, m, n, lena, luparm, indc, indr, p, q, locc, locr, nullptr, nullptr, nullptr, nullptr);
}

void lu8rpr(Index mode1, Index mode2, Index m, Index n, Index irep, double* v, double* w, double* wnew, Index lena, Index* luparm, double* parmlu, double* a, Index* indc, Index* indr, Index* p, Index* q, Index* lenc, Index* lenr, Index* locc, Index* locr, Index& inform) {
  detail::shift_index_contents(+1, m, n, lena, luparm, indc, indr, p, q, locc, locr, nullptr, nullptr, nullptr, nullptr);
  try {
    lu8rpr_1b(mode1, mode2, m, n, irep + 1, v, w, wnew, lena, luparm, parmlu, a, indc, indr, p, q, lenc, lenr, locc, locr, inform);
  } catch (...) {
    detail::shift_index_contents(-1, m, n, lena, luparm, indc, indr, p, q, locc, locr, nullptr, nullptr, nullptr, nullptr);
    throw;
  }
  detail::shift_index_contents(-1, m, n, lena, luparm, indc, indr, p, q, locc, locr, nullptr, nullptr, nullptr, nullptr);
}

}  // namespace lusol
