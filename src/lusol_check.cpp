// SPDX-License-Identifier: MIT OR BSD-3-Clause
// Copyright (c) 2026 Grant Hecht (C++ port)
//
// Validation of scalar arguments at the routine-level boundary.
// The reference LUSOL performs none of these checks; they only reject
// calls that would read or write outside the arrays.
#include <stdexcept>
#include <string>

#include "lusol_internal.hpp"

namespace lusol::detail {

namespace {

[[noreturn]] void fail(const char* routine, const std::string& what) {
  throw std::invalid_argument(std::string("lusol::") + routine + ": " + what);
}

void need(const char* routine, const char* name, const void* ptr) {
  if (ptr == nullptr) fail(routine, std::string(name) + " is null");
}

void check_dims(const char* routine, Index m, Index n, Index lena) {
  if (m < 1) fail(routine, "m = " + std::to_string(m) + " must be positive");
  if (n < 1) fail(routine, "n = " + std::to_string(n) + " must be positive");
  if (lena < 1) fail(routine, "lena = " + std::to_string(lena) + " must be positive");
}

}  // namespace

void check_lu1fac_args(Index m, Index n, Index nelem, Index lena, const Index* luparm,
                       const double* parmlu, const double* a, const Index* indc,
                       const Index* indr, const Index* p, const Index* q, const Index* lenc,
                       const Index* lenr, const Index* locc, const Index* locr,
                       const Index* iploc, const Index* iqloc, const Index* ipinv,
                       const Index* iqinv, const double* w) {
  const char* r = "lu1fac";
  check_dims(r, m, n, lena);
  if (nelem < 0 || nelem > lena) {
    fail(r, "nelem = " + std::to_string(nelem) + " must lie in [0, lena = " +
                std::to_string(lena) + "]");
  }
  need(r, "luparm", luparm);
  need(r, "parmlu", parmlu);
  need(r, "a", a);
  need(r, "indc", indc);
  need(r, "indr", indr);
  need(r, "p", p);
  need(r, "q", q);
  need(r, "lenc", lenc);
  need(r, "lenr", lenr);
  need(r, "locc", locc);
  need(r, "locr", locr);
  need(r, "iploc", iploc);
  need(r, "iqloc", iqloc);
  need(r, "ipinv", ipinv);
  need(r, "iqinv", iqinv);
  need(r, "w", w);
  // luparm[5]: the reference implements 0 (TPP), 1 (TRP), 2 (TCP), 3 (TSP).
  // Any other value makes lu1fac address a(0) when it lays out its work
  // arrays, so it is rejected here.
  const Index lpiv = luparm[5];
  if (lpiv < 0 || lpiv > 3) {
    fail(r, "luparm[5] (pivoting option) = " + std::to_string(lpiv) + " must be 0 (TPP), 1 (TRP), 2 (TCP) or 3 (TSP)");
  }
  // TSP is defined for symmetric matrices only. On rectangular input
  // lusol.f90's lu1fac can return inform 0 with factors that do not
  // reproduce A, or that hold an out-of-range row index.
  if (lpiv == 3 && m != n) {
    fail(r, "luparm[5] = 3 (TSP) needs a square matrix, got m = " + std::to_string(m) +
                ", n = " + std::to_string(n));
  }
  // TRP and TCP carve m (resp. n) entries off the end of a, indc, indr.
  const Index extra = (lpiv == 1) ? m : (lpiv == 2) ? n : 0;
  if (lena <= extra) {
    fail(r, "lena = " + std::to_string(lena) + " is too small for the chosen pivoting");
  }
}

void check_lu6sol_args(Index mode, Index m, Index n, const double* v, const double* w,
                       Index lena, const Index* luparm, const double* parmlu, const double* a,
                       const Index* indc, const Index* indr, const Index* p, const Index* q,
                       const Index* lenc, const Index* lenr, const Index* locc,
                       const Index* locr) {
  const char* r = "lu6sol";
  check_update_args(r, m, n, lena, luparm, parmlu, a, indc, indr, p, q, lenc, lenr, locc,
                    locr);
  check_mode(r, "mode", mode, 1, 8);
  need(r, "v", v);
  if (mode >= 3 && mode <= 6) need(r, "w", w);
}

void check_update_args(const char* routine, Index m, Index n, Index lena, const Index* luparm,
                       const double* parmlu, const double* a, const Index* indc,
                       const Index* indr, const Index* p, const Index* q, const Index* lenc,
                       const Index* lenr, const Index* locc, const Index* locr) {
  check_dims(routine, m, n, lena);
  need(routine, "luparm", luparm);
  need(routine, "parmlu", parmlu);
  need(routine, "a", a);
  need(routine, "indc", indc);
  need(routine, "indr", indr);
  need(routine, "p", p);
  need(routine, "q", q);
  need(routine, "lenc", lenc);
  need(routine, "lenr", lenr);
  need(routine, "locc", locc);
  need(routine, "locr", locr);
}

void check_mode(const char* routine, const char* name, Index value, Index lo, Index hi) {
  if (value < lo || value > hi) {
    fail(routine, std::string(name) + " = " + std::to_string(value) + " must lie in [" +
                      std::to_string(lo) + ", " + std::to_string(hi) + "]");
  }
}

void check_vector(const char* routine, const char* name, const void* ptr, bool required) {
  if (required) need(routine, name, ptr);
}

}  // namespace lusol::detail
