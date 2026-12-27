// SPDX-License-Identifier: MIT OR BSD-3-Clause
// Copyright (c) 2026 Grant Hecht (C++ port)
//
// lusol::Factorization: an object that owns LUSOL's storage and calls the
// routines of lusol/routines.hpp.
#include "lusol/lusol.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>

#include "factorization_impl.hpp"

namespace lusol {

namespace {

[[noreturn]] void bad(const std::string& what) { throw std::invalid_argument("lusol: " + what); }
[[noreturn]] void misuse(const std::string& what) { throw std::logic_error("lusol: " + what); }

std::atomic<std::uint64_t> g_stamp{0};

void check_option(bool ok, const char* name) {
  if (!ok) bad(std::string("invalid option ") + name);
}

void validate(const Options& o) {
  const auto finite_at_least = [](double x, double lo) { return std::isfinite(x) && x >= lo; };
  check_option(o.pivoting == Pivoting::kPartial || o.pivoting == Pivoting::kRook ||
                   o.pivoting == Pivoting::kComplete || o.pivoting == Pivoting::kSymmetric,
               "pivoting");
  check_option(o.max_search_columns >= 1, "max_search_columns (>= 1)");
  check_option(finite_at_least(o.factor_tolerance, 1.0), "factor_tolerance (finite, >= 1)");
  check_option(finite_at_least(o.update_tolerance, 1.0), "update_tolerance (finite, >= 1)");
  check_option(finite_at_least(o.drop_tolerance, 0.0), "drop_tolerance (finite, >= 0)");
  check_option(finite_at_least(o.singularity_tolerance, 0.0),
               "singularity_tolerance (finite, >= 0)");
  check_option(finite_at_least(o.relative_singularity_tolerance, 0.0),
               "relative_singularity_tolerance (finite, >= 0)");
  check_option(finite_at_least(o.compression_factor, 0.0), "compression_factor (finite, >= 0)");
  check_option(finite_at_least(o.density_rows_off, 0.0), "density_rows_off (finite, >= 0)");
  check_option(finite_at_least(o.density_dense, 0.0), "density_dense (finite, >= 0)");
  check_option(finite_at_least(o.solve_zero_tolerance, 0.0),
               "solve_zero_tolerance (finite, >= 0)");
  check_option(o.storage.initial_length >= 0, "storage.initial_length (>= 0)");
  check_option(finite_at_least(o.storage.initial_factor, 1.0),
               "storage.initial_factor (finite, >= 1)");
  check_option(finite_at_least(o.storage.growth_factor, 1.0),
               "storage.growth_factor (finite, >= 1)");
  check_option(o.storage.max_length >= 0, "storage.max_length (>= 0)");
  check_option(o.refactorization.max_updates >= 1, "refactorization.max_updates (>= 1)");
  check_option(o.refactorization.max_fill_ratio >= 1.0,
               "refactorization.max_fill_ratio (>= 1, may be infinite)");
}

// True if the byte ranges [a, a+na) and [b, b+nb) share an address.
bool overlaps(const void* a, std::size_t na, const void* b, std::size_t nb) noexcept {
  if (na == 0 || nb == 0) return false;
  const auto x = reinterpret_cast<std::uintptr_t>(a);
  const auto y = reinterpret_cast<std::uintptr_t>(b);
  return x < y + nb && y < x + na;
}

template <class T, class U>
bool overlaps(std::span<T> a, std::span<U> b) noexcept {
  return overlaps(a.data(), a.size_bytes(), b.data(), b.size_bytes());
}

bool all_finite(std::span<const double> v) noexcept {
  for (const double x : v)
    if (!std::isfinite(x)) return false;
  return true;
}

// Copies src to dst (src.size() entries) and tells whether all of them are finite,
// in one pass without an early exit, so the compiler can vectorize it. dst holds
// scratch (a workspace of the object) that the caller overwrites anyway, so what
// it holds after a false result does not matter.
bool copy_if_finite(std::span<const double> src, double* dst) noexcept {
  unsigned bad = 0;
  for (std::size_t i = 0; i < src.size(); ++i) {
    const double x = src[i];
    dst[i] = x;
    bad |= static_cast<unsigned>(!std::isfinite(x));
  }
  return bad == 0;
}

// x * factor rounded up, saturated.
std::int64_t scaled(std::int64_t x, double factor) {
  const double y = std::ceil(static_cast<double>(x) * factor);
  if (!(y < 9.0e18)) return std::numeric_limits<std::int64_t>::max() / 2;
  return static_cast<std::int64_t>(y);
}

}  // namespace

SolveWorkspace::SolveWorkspace(Index size) { resize(size); }

void SolveWorkspace::resize(Index size) {
  if (size < 0) bad("SolveWorkspace: negative size");
  buffer_.resize(static_cast<std::size_t>(size));
}

std::uint64_t detail::next_stamp() noexcept {
  return g_stamp.fetch_add(1, std::memory_order_relaxed) + 1;
}

// ---------------------------------------------------------------------------
// Impl helpers
// ---------------------------------------------------------------------------

void Factorization::Impl::ensure_dims(Index mm, Index nn) {
  const auto grow = [](auto& v, Index k) {
    if (static_cast<Index>(v.size()) < k) v.resize(static_cast<std::size_t>(k));
  };
  for (auto* v : {&p, &lenr, &locr, &iqloc, &ipinv}) grow(*v, mm);
  for (auto* v : {&q, &lenc, &locc, &iploc, &iqinv}) grow(*v, nn);
  grow(w, nn);
  grow(ws1, std::max(mm, nn) + 1);
  grow(ws2, std::max(mm, nn) + 1);
  grow(ws3, std::max(mm, nn) + 1);
}

void Factorization::Impl::ensure_storage(std::int64_t len, bool keep) {
  if (static_cast<std::int64_t>(a.size()) >= len) return;
  // All three or none (strong guarantee on std::bad_alloc).
  detail::Storage<double> a2(static_cast<std::size_t>(len));
  detail::Storage<Index> c2(static_cast<std::size_t>(len)), r2(static_cast<std::size_t>(len));
  if (keep) {
    detail::copy_entries(a.begin(), a.end(), a2.begin());
    detail::copy_entries(indc.begin(), indc.end(), c2.begin());
    detail::copy_entries(indr.begin(), indr.end(), r2.begin());
  }
  a.swap(a2);
  indc.swap(c2);
  indr.swap(r2);
}

void Factorization::Impl::load_parameters() {
  luparm[2] = opt.max_search_columns;
  luparm[5] = static_cast<Index>(opt.pivoting);
  luparm[7] = opt.keep_factors ? 1 : 0;
  parmlu[0] = opt.factor_tolerance;
  parmlu[1] = opt.update_tolerance;
  parmlu[2] = opt.drop_tolerance;
  parmlu[3] = opt.singularity_tolerance;
  parmlu[4] = opt.relative_singularity_tolerance;
  parmlu[5] = opt.compression_factor;
  parmlu[6] = opt.density_rows_off;
  parmlu[7] = opt.density_dense;
}

bool Factorization::Impl::owns(const void* ptr, std::size_t bytes) const noexcept {
  const auto in = [&](const auto& v) {
    return overlaps(ptr, bytes, v.data(), v.size() * sizeof(typename std::decay_t<decltype(v)>::value_type));
  };
  return in(a) || in(indc) || in(indr) || in(p) || in(q) || in(lenc) || in(lenr) || in(locc) ||
         in(locr) || in(iploc) || in(iqloc) || in(ipinv) || in(iqinv) || in(w) || in(ws1) ||
         in(ws2) || in(ws3);
}

void Factorization::Impl::reject_own(const void* ptr, std::size_t bytes, const char* what) const {
  if (owns(ptr, bytes))
    bad(std::string(what) + " points into the object's own storage (a view of row_order(), "
                            "column_order() or u_row(), for example)");
}

template <InputIndex I>
void Factorization::Impl::reject_own_csc(const CscView<I>& A) const {
  reject_own(A.col_start.data(), A.col_start.size_bytes(), "factorize: col_start");
  reject_own(A.row_index.data(), A.row_index.size_bytes(), "factorize: row_index");
  reject_own(A.values.data(), A.values.size_bytes(), "factorize: values");
}

Index Factorization::Impl::u_count() const noexcept {
  Index u = 0;
  for (Index k = 0; k < luparm[15]; ++k) u += lenr[static_cast<std::size_t>(p[static_cast<std::size_t>(k)])];
  return u;
}

bool Factorization::Impl::u_rows_valid() const noexcept {
  const Index r = luparm[15];
  if (r < 0 || r > std::min(m, n)) return false;
  for (Index k = 0; k < r; ++k) {
    const auto i = static_cast<std::size_t>(p[static_cast<std::size_t>(k)]);
    if (lenr[i] <= 0 || indr[static_cast<std::size_t>(locr[i])] != q[static_cast<std::size_t>(k)])
      return false;
  }
  return true;
}

void Factorization::Impl::forget() noexcept {
  state = State::kNone;
  stamp = detail::next_stamp();
}

template <class Fill>
FactorStatus Factorization::Impl::run(Index mm, Index nn, std::int64_t nelem, Fill&& fill) {
  forget();
  m = 0;
  n = 0;
  lena = 0;
  attempts = 0;
  growths = 0;
  updates = 0;
  sticky = 0;
  site_growths.fill(0);
  luparm.fill(0);
  parmlu.fill(0.0);
  ensure_dims(mm, nn);
  m = mm;
  n = nn;

  // The least length lu1fac accepts: the entries, and TRP/TCP's workspace.
  const std::int64_t extra = opt.pivoting == Pivoting::kRook       ? m
                             : opt.pivoting == Pivoting::kComplete ? n
                                                                   : 0;
  const std::int64_t least = std::max<std::int64_t>({nelem, extra + 1, 1});
  std::int64_t len = 0;
  if (opt.storage.initial_length > 0) {
    len = opt.storage.initial_length;
  } else {
    len = std::max<std::int64_t>(
        {scaled(nelem, opt.storage.initial_factor) + 2 * (m + n), 10 * m, 10 * n, 10000});
  }
  len = std::max(len, least);
  const std::int64_t cap = opt.storage.max_length;
  if (cap > 0) len = std::min(len, cap);
  for (;;) {
    if (len < least) return FactorStatus::kOutOfStorage;
    // What the arrays hold is not needed: fill() and lu1fac write anew.
    ensure_storage(len, false);
    fill();
    load_parameters();
    Index inform = 0;
    ++attempts;
    lena = len;
    raw::lu1fac(m, n, nelem, len, luparm.data(), parmlu.data(), a.data(), indc.data(),
                indr.data(), p.data(), q.data(), lenc.data(), lenr.data(), locc.data(),
                locr.data(), iploc.data(), iqloc.data(), ipinv.data(), iqinv.data(), w.data(),
                inform);
    switch (inform) {
      case 0:
      case 1:
        state = opt.keep_factors ? State::kFactors : State::kOrderOnly;
        // After lu1fac its count of the entries of U is exact (it falls
        // short only after updates), so the rows need not be counted.
        fill0 = luparm[22] + luparm[23];
        return full_rank() ? FactorStatus::kOk : FactorStatus::kSingular;
      case 7: {
        if (cap > 0 && len >= cap) return FactorStatus::kOutOfStorage;
        std::int64_t next = std::max<std::int64_t>(
            {scaled(len, opt.storage.growth_factor), luparm[12], len + 1});
        if (cap > 0) next = std::min(next, cap);
        len = next;
        continue;
      }
      case 3:
        bad("factorize: an index is out of range");
      case 4:
        bad("factorize: duplicate (row, column) entry");
      case 9:
        return FactorStatus::kNoDiagonalPivot;
      case 11:
        return FactorStatus::kNonFiniteInput;
      case 12:
        return FactorStatus::kNonFiniteFactors;
      default:
        throw std::runtime_error("lusol: factorize: lu1fac failed (inform " +
                                 std::to_string(inform) + ")");
    }
  }
}

// rank == min(m, n) and no diagonal within the rank flagged. lu1fac flags every
// column beyond the rank, so the flagged columns within it are nsing - (n - nrank).
bool Factorization::Impl::full_rank() const noexcept {
  const Index nrank = luparm[15], nsing = luparm[10];
  return nrank == std::min(m, n) && nsing - (n - nrank) == 0;
}

void Factorization::Impl::require_order() const {
  if (state == State::kNone) misuse("no factorization (factorize first, or it failed)");
}

void Factorization::Impl::require_factors() const {
  if (state == State::kFactors) return;
  if (state == State::kOrderOnly)
    misuse("the factors were not kept (Options::keep_factors was false at factorize)");
  misuse("no factors (factorize first, or the factorization or an update failed)");
}

// ---------------------------------------------------------------------------
// Construction, options
// ---------------------------------------------------------------------------

Factorization::Factorization(const Options& options) {
  validate(options);
  impl_ = std::make_unique<Impl>();
  impl_->opt = options;
  impl_->stamp = detail::next_stamp();
}
Factorization::~Factorization() = default;
Factorization::Factorization(const Factorization& o)
    : impl_(o.impl_ ? std::make_unique<Impl>(*o.impl_) : nullptr) {}
Factorization& Factorization::operator=(const Factorization& o) {
  if (this != &o) impl_ = o.impl_ ? std::make_unique<Impl>(*o.impl_) : nullptr;
  return *this;
}
Factorization::Factorization(Factorization&&) noexcept = default;
Factorization& Factorization::operator=(Factorization&&) noexcept = default;

const Options& Factorization::options() const noexcept { return impl_->opt; }

void Factorization::set_options(const Options& options) {
  validate(options);
  impl_->opt = options;
}

void Factorization::reserve(Index rows, Index cols, std::int64_t storage_length) {
  if (rows < 0 || cols < 0 || storage_length < 0) bad("reserve: negative size");
  impl_->ensure_dims(rows, cols);
  impl_->ensure_storage(storage_length, true);
}

// ---------------------------------------------------------------------------
// Factorize
// ---------------------------------------------------------------------------

namespace {

template <InputIndex I>
void check_csc_frame(const CscView<I>& A) {
  if (A.rows < 1 || A.cols < 0) bad("factorize: dimensions (rows >= 1, cols >= 0)");
  // (cols >= 0 here: the comparison cannot overflow)
  if (static_cast<std::uint64_t>(A.col_start.size()) != static_cast<std::uint64_t>(A.cols) + 1)
    bad("factorize: col_start must have cols + 1 entries");
  if (A.col_start[0] != 0) bad("factorize: col_start[0] must be 0");
}

// Checks column c of a CSC view; returns its number of entries.
template <InputIndex I>
Index check_csc_column(const CscView<I>& A, Index c) {
  const Index l1 = A.col_start[static_cast<std::size_t>(c)];
  const Index l2 = A.col_start[static_cast<std::size_t>(c + 1)];
  if (l1 < 0) bad("factorize: col_start is negative at column " + std::to_string(c));
  if (l2 < l1) bad("factorize: col_start is decreasing at column " + std::to_string(c));
  if (l2 > static_cast<Index>(A.row_index.size()) || l2 > static_cast<Index>(A.values.size()))
    bad("factorize: row_index/values shorter than col_start says");
  for (Index t = l1; t < l2; ++t) {
    const Index i = A.row_index[static_cast<std::size_t>(t)];
    if (i < 0 || i >= A.rows)
      bad("factorize: row index " + std::to_string(i) + " out of range in column " +
          std::to_string(c));
  }
  return l2 - l1;
}

}  // namespace

template <InputIndex I>
FactorStatus Factorization::factorize(const CscView<I>& A) {
  Impl& s = *impl_;
  s.reject_own_csc(A);
  check_csc_frame(A);
  if (A.cols < 1) bad("factorize: dimensions (cols >= 1)");
  std::int64_t nelem = 0;
  for (Index c = 0; c < A.cols; ++c) nelem += check_csc_column(A, c);
  return s.run(A.rows, A.cols, nelem, [&] {
    std::int64_t l = 0;
    for (Index c = 0; c < A.cols; ++c) {
      const Index l2 = A.col_start[static_cast<std::size_t>(c + 1)];
      for (Index t = A.col_start[static_cast<std::size_t>(c)]; t < l2; ++t, ++l) {
        s.a[l] = A.values[static_cast<std::size_t>(t)];
        s.indc[l] = A.row_index[static_cast<std::size_t>(t)];
        s.indr[l] = c;
      }
    }
  });
}

template <InputIndex I>
FactorStatus Factorization::factorize(const CscView<I>& A, const ColumnSelection<I>& sel) {
  Impl& s = *impl_;
  s.reject_own_csc(A);
  s.reject_own(sel.columns.data(), sel.columns.size_bytes(), "factorize: columns");
  check_csc_frame(A);
  const Index nb = static_cast<Index>(sel.columns.size());
  if (nb < 1) bad("factorize: empty column selection");
  std::int64_t nelem = 0;
  for (std::size_t k = 0; k < sel.columns.size(); ++k) {
    const Index c = sel.columns[k];
    // c - A.cols cannot overflow: 0 <= A.cols <= c
    if (c < 0 || (c >= A.cols && c - A.cols >= A.rows))
      bad("factorize: selected column " + std::to_string(c) + " out of range");
    nelem += c < A.cols ? check_csc_column(A, c) : 1;
    // a column selected many times counts every time
    if (nelem > (std::numeric_limits<std::int64_t>::max() >> 2))
      bad("factorize: too many entries in the selected columns");
  }
  return s.run(A.rows, nb, nelem, [&] {
    std::int64_t l = 0;
    for (Index k = 0; k < nb; ++k) {
      const Index c = sel.columns[static_cast<std::size_t>(k)];
      if (c < A.cols) {
        const Index l2 = A.col_start[static_cast<std::size_t>(c + 1)];
        for (Index t = A.col_start[static_cast<std::size_t>(c)]; t < l2; ++t, ++l) {
          s.a[l] = A.values[static_cast<std::size_t>(t)];
          s.indc[l] = A.row_index[static_cast<std::size_t>(t)];
          s.indr[l] = k;
        }
      } else {
        s.a[l] = sel.slack_value;
        s.indc[l] = c - A.cols;
        s.indr[l] = k;
        ++l;
      }
    }
  });
}

template <InputIndex I>
FactorStatus Factorization::factorize(const TripletView<I>& A) {
  Impl& s = *impl_;
  s.reject_own(A.row_index.data(), A.row_index.size_bytes(), "factorize: row_index");
  s.reject_own(A.col_index.data(), A.col_index.size_bytes(), "factorize: col_index");
  s.reject_own(A.values.data(), A.values.size_bytes(), "factorize: values");
  if (A.rows < 1 || A.cols < 1) bad("factorize: dimensions (rows, cols >= 1)");
  const std::size_t nz = A.values.size();
  if (A.row_index.size() != nz || A.col_index.size() != nz)
    bad("factorize: row_index, col_index and values must have the same size");
  for (std::size_t l = 0; l < nz; ++l) {
    if (A.row_index[l] < 0 || A.row_index[l] >= A.rows || A.col_index[l] < 0 ||
        A.col_index[l] >= A.cols)
      bad("factorize: entry " + std::to_string(l) + " has an index out of range");
  }
  return s.run(A.rows, A.cols, static_cast<std::int64_t>(nz), [&] {
    for (std::size_t l = 0; l < nz; ++l) {
      s.a[l] = A.values[l];
      s.indc[l] = A.row_index[l];
      s.indr[l] = A.col_index[l];
    }
  });
}

template FactorStatus Factorization::factorize(const CscView<std::int32_t>&);
template FactorStatus Factorization::factorize(const CscView<std::int64_t>&);
template FactorStatus Factorization::factorize(const CscView<std::int32_t>&,
                                               const ColumnSelection<std::int32_t>&);
template FactorStatus Factorization::factorize(const CscView<std::int64_t>&,
                                               const ColumnSelection<std::int64_t>&);
template FactorStatus Factorization::factorize(const TripletView<std::int32_t>&);
template FactorStatus Factorization::factorize(const TripletView<std::int64_t>&);

// ---------------------------------------------------------------------------
// State, rank, statistics
// ---------------------------------------------------------------------------

bool Factorization::has_factors() const noexcept {
  return impl_ && impl_->state == Impl::State::kFactors;
}
bool Factorization::has_pivot_order() const noexcept {
  return impl_ && impl_->state != Impl::State::kNone;
}
Index Factorization::rows() const noexcept { return impl_->m; }
Index Factorization::cols() const noexcept { return impl_->n; }
Index Factorization::rank() const noexcept {
  return impl_->state == Impl::State::kNone ? 0 : impl_->luparm[15];
}

Statistics Factorization::statistics() const {
  const Impl& s = *impl_;
  Statistics t;
  t.storage_length = s.lena;
  t.storage_capacity = static_cast<std::int64_t>(s.a.size());
  t.factor_attempts = s.attempts;
  t.storage_growths = s.growths;
  if (s.state == Impl::State::kNone) return t;
  const auto& lp = s.luparm;
  const auto& pl = s.parmlu;
  t.rank = lp[15];
  t.flagged_columns = lp[10];
  t.l0_columns = lp[19];
  t.l0_nonzeros = lp[20];
  t.u0_nonzeros = lp[21];
  t.dense_columns_1 = lp[16];
  t.dense_columns_2 = lp[17];
  t.markowitz_sum = lp[26];
  t.triangular_u_rows = lp[27];
  t.triangular_l_rows = lp[28];
  t.slacks = lp[29];
  t.min_diagonal_column = lp[18];
  t.a_max = pl[9];
  t.l_max = pl[10];
  t.u_max = pl[11];
  t.u_diagonal_max = pl[12];
  t.u_diagonal_min = pl[13];
  t.ak_max = pl[14];
  t.growth = pl[15];
  t.l_nonzeros = lp[22];
  if (s.state == Impl::State::kFactors) {
    t.u_nonzeros = s.u_count();
  }
  t.updates = s.updates;
  t.compressions = lp[25];
  return t;
}

std::span<const Index> Factorization::row_order() const noexcept {
  if (impl_->state == Impl::State::kNone) return {};
  return {impl_->p.data(), static_cast<std::size_t>(impl_->m)};
}
std::span<const Index> Factorization::column_order() const noexcept {
  if (impl_->state == Impl::State::kNone) return {};
  return {impl_->q.data(), static_cast<std::size_t>(impl_->n)};
}

}  // namespace lusol

// ---------------------------------------------------------------------------
// Solves and products. The routines write their return values into luparm
// and parmlu, so each call works on copies (the const members stay const and
// may run concurrently).
// ---------------------------------------------------------------------------

namespace lusol {

namespace {

void check_size(std::size_t got, Index want, const char* what) {
  if (static_cast<Index>(got) != want)
    bad(std::string(what) + " has " + std::to_string(got) + " entries, expected " +
        std::to_string(want));
}

// Two spans of one call that the routine needs apart: any shared address throws.
template <class T, class U>
void require_disjoint(std::span<T> a, std::span<U> b, const char* what) {
  if (overlaps(a, b))
    bad(std::string(what) + ": the two vectors overlap (they must be separate memory)");
}

double* ws_buffer(SolveWorkspace& ws, Index size) {
  if (ws.size() < size) ws.resize(size);
  return detail::WorkspaceAccess::data(ws);
}

}  // namespace

double Factorization::Impl::lu6sol(Index mode, double* v, double* w, double small) const {
  std::array<Index, 30> lp = luparm;
  std::array<double, 30> pl = parmlu;
  pl[2] = small;
  Index inform = 0;
  raw::lu6sol(mode, m, n, v, w, lena, lp.data(), pl.data(), a.data(), indc.data(),
              indr.data(), p.data(), q.data(), lenc.data(), lenr.data(), locc.data(),
              locr.data(), inform);
  return pl[19];
}

void Factorization::Impl::lu6mul(Index mode, double* v, double* w) const {
  std::array<Index, 30> lp = luparm;
  std::array<double, 30> pl = parmlu;
  raw::lu6mul(mode, m, n, v, w, lena, lp.data(), pl.data(), a.data(), indc.data(), indr.data(),
              p.data(), q.data(), lenc.data(), lenr.data(), locc.data(), locr.data());
}

SolveInfo Factorization::solve(std::span<const double> b, std::span<double> x) {
  Impl& s = *impl_;
  s.require_factors();
  check_size(b.size(), s.m, "solve: b");
  check_size(x.size(), s.n, "solve: x");
  s.reject_own(x.data(), x.size_bytes(), "solve: x");
  std::copy(b.begin(), b.end(), s.ws1.begin());
  return {s.lu6sol(5, s.ws1.data(), x.data(), s.opt.solve_zero_tolerance)};
}

SolveInfo Factorization::solve(std::span<const double> b, std::span<double> x,
                               SolveWorkspace& ws) const {
  const Impl& s = *impl_;
  s.require_factors();
  check_size(b.size(), s.m, "solve: b");
  check_size(x.size(), s.n, "solve: x");
  s.reject_own(x.data(), x.size_bytes(), "solve: x");
  double* v = ws_buffer(ws, std::max(s.m, s.n));
  std::copy(b.begin(), b.end(), v);
  return {s.lu6sol(5, v, x.data(), s.opt.solve_zero_tolerance)};
}

SolveInfo Factorization::solve_transpose(std::span<const double> c, std::span<double> y) {
  Impl& s = *impl_;
  s.require_factors();
  check_size(c.size(), s.n, "solve_transpose: c");
  check_size(y.size(), s.m, "solve_transpose: y");
  s.reject_own(y.data(), y.size_bytes(), "solve_transpose: y");
  std::copy(c.begin(), c.end(), s.ws1.begin());
  return {s.lu6sol(6, y.data(), s.ws1.data(), s.opt.solve_zero_tolerance)};
}

SolveInfo Factorization::solve_transpose(std::span<const double> c, std::span<double> y,
                                         SolveWorkspace& ws) const {
  const Impl& s = *impl_;
  s.require_factors();
  check_size(c.size(), s.n, "solve_transpose: c");
  check_size(y.size(), s.m, "solve_transpose: y");
  s.reject_own(y.data(), y.size_bytes(), "solve_transpose: y");
  double* w = ws_buffer(ws, std::max(s.m, s.n));
  std::copy(c.begin(), c.end(), w);
  return {s.lu6sol(6, y.data(), w, s.opt.solve_zero_tolerance)};
}

void Factorization::solve_l(std::span<double> v) const {
  const Impl& s = *impl_;
  s.require_factors();
  check_size(v.size(), s.m, "solve_l: v");
  s.reject_own(v.data(), v.size_bytes(), "solve_l: v");
  (void)s.lu6sol(1, v.data(), nullptr, s.opt.solve_zero_tolerance);
}

void Factorization::solve_l_transpose(std::span<double> v) const {
  const Impl& s = *impl_;
  s.require_factors();
  check_size(v.size(), s.m, "solve_l_transpose: v");
  s.reject_own(v.data(), v.size_bytes(), "solve_l_transpose: v");
  (void)s.lu6sol(2, v.data(), nullptr, s.opt.solve_zero_tolerance);
}

SolveInfo Factorization::solve_u(std::span<const double> v, std::span<double> w) const {
  const Impl& s = *impl_;
  s.require_factors();
  check_size(v.size(), s.m, "solve_u: v");
  check_size(w.size(), s.n, "solve_u: w");
  require_disjoint(v, w, "solve_u");
  s.reject_own(w.data(), w.size_bytes(), "solve_u: w");
  // lu6sol mode 3 (lu6U) reads v and does not write it.
  return {s.lu6sol(3, const_cast<double*>(v.data()), w.data(), s.opt.solve_zero_tolerance)};
}

SolveInfo Factorization::solve_u_transpose(std::span<double> w, std::span<double> v) const {
  const Impl& s = *impl_;
  s.require_factors();
  check_size(w.size(), s.n, "solve_u_transpose: w");
  check_size(v.size(), s.m, "solve_u_transpose: v");
  require_disjoint(w, v, "solve_u_transpose");
  s.reject_own(w.data(), w.size_bytes(), "solve_u_transpose: w");
  s.reject_own(v.data(), v.size_bytes(), "solve_u_transpose: v");
  return {s.lu6sol(4, v.data(), w.data(), s.opt.solve_zero_tolerance)};
}

void Factorization::solve_l(std::span<const double> a, LSolvedColumn& out) const {
  const Impl& s = *impl_;
  s.require_factors();
  check_size(a.size(), s.m, "solve_l: a");
  if (overlaps(a.data(), a.size_bytes(), out.values_.data(), out.values_.size() * sizeof(double)))
    bad("solve_l: a is the storage of out");
  out.values_.assign(a.begin(), a.end());
  out.stamp_ = 0;
  // As the update routines' own solve with L: zero tolerance drop_tolerance.
  (void)s.lu6sol(1, out.values_.data(), nullptr, s.opt.drop_tolerance);
  out.stamp_ = s.stamp;
}

void Factorization::multiply(std::span<const double> x, std::span<double> y) const {
  const Impl& s = *impl_;
  s.require_factors();
  check_size(x.size(), s.n, "multiply: x");
  check_size(y.size(), s.m, "multiply: y");
  require_disjoint(x, y, "multiply");
  s.reject_own(y.data(), y.size_bytes(), "multiply: y");
  // lu6mul mode 5: v = L U w, w not altered.
  s.lu6mul(5, y.data(), const_cast<double*>(x.data()));
}

void Factorization::multiply_transpose(std::span<const double> y, std::span<double> x,
                                       SolveWorkspace& ws) const {
  const Impl& s = *impl_;
  s.require_factors();
  check_size(y.size(), s.m, "multiply_transpose: y");
  check_size(x.size(), s.n, "multiply_transpose: x");
  s.reject_own(x.data(), x.size_bytes(), "multiply_transpose: x");
  double* v = ws_buffer(ws, std::max(s.m, s.n));
  std::copy(y.begin(), y.end(), v);
  s.lu6mul(6, v, x.data());  // mode 6: w = (L U)' v, v altered
}

void Factorization::multiply_l(std::span<double> v) const {
  const Impl& s = *impl_;
  s.require_factors();
  check_size(v.size(), s.m, "multiply_l: v");
  s.reject_own(v.data(), v.size_bytes(), "multiply_l: v");
  s.lu6mul(1, v.data(), nullptr);
}

void Factorization::multiply_l_transpose(std::span<double> v) const {
  const Impl& s = *impl_;
  s.require_factors();
  check_size(v.size(), s.m, "multiply_l_transpose: v");
  s.reject_own(v.data(), v.size_bytes(), "multiply_l_transpose: v");
  s.lu6mul(2, v.data(), nullptr);
}

void Factorization::multiply_u(std::span<const double> w, std::span<double> v) const {
  const Impl& s = *impl_;
  s.require_factors();
  check_size(w.size(), s.n, "multiply_u: w");
  check_size(v.size(), s.m, "multiply_u: v");
  require_disjoint(w, v, "multiply_u");
  s.reject_own(v.data(), v.size_bytes(), "multiply_u: v");
  s.lu6mul(3, v.data(), const_cast<double*>(w.data()));  // mode 3: v = U w, w not altered
}

void Factorization::multiply_u_transpose(std::span<const double> v, std::span<double> w) const {
  const Impl& s = *impl_;
  s.require_factors();
  check_size(v.size(), s.m, "multiply_u_transpose: v");
  check_size(w.size(), s.n, "multiply_u_transpose: w");
  require_disjoint(v, w, "multiply_u_transpose");
  s.reject_own(w.data(), w.size_bytes(), "multiply_u_transpose: w");
  s.lu6mul(4, const_cast<double*>(v.data()), w.data());  // mode 4: w = U' v, v not altered
}

}  // namespace lusol

// ---------------------------------------------------------------------------
// Rank evidence and views of the factors
// ---------------------------------------------------------------------------

namespace lusol {

void Factorization::Impl::require_fresh() const {
  require_order();
  if (updates > 0)
    misuse("singularities() and column_u_max() describe the last factorization; "
           "the factors were updated since");
}

std::vector<Singularity> Factorization::singularities() const {
  const Impl& s = *impl_;
  s.require_fresh();
  const Index r = s.luparm[15];
  const bool kept = s.state == Impl::State::kFactors;
  std::vector<Singularity> out;
  for (Index k = 0; k < std::max(s.m, s.n); ++k) {
    const Index j = k < s.n ? s.q[k] : -1;
    const Index i = k < s.m ? s.p[k] : -1;
    const bool beyond = k >= r;
    const bool flagged = j >= 0 && s.w[j] <= 0.0;
    if (!beyond && !flagged) continue;
    double d = 0;
    if (!beyond) d = !kept ? std::abs(s.w[j]) : s.lenr[i] > 0 ? std::abs(s.a[s.locr[i]]) : 0.0;
    out.push_back({k, j, i, d});
  }
  return out;
}

double Factorization::column_u_max(Index j) const {
  const Impl& s = *impl_;
  s.require_fresh();
  if (j < 0 || j >= s.n) bad("column_u_max: column out of range");
  return std::abs(s.w[j]);
}

double Factorization::pivot(Index k) const {
  const Impl& s = *impl_;
  s.require_factors();
  if (k < 0 || k >= s.luparm[15]) bad("pivot: position out of range");
  const Index i = s.p[k];
  return s.lenr[i] > 0 ? s.a[s.locr[i]] : 0.0;  // a row with no entries: U_kk = 0 (see u_row)
}

Index Factorization::l_size() const noexcept {
  return has_factors() ? impl_->luparm[22] : 0;
}
Index Factorization::l_initial_size() const noexcept {
  return has_factors() ? impl_->luparm[20] : 0;
}

LEntry Factorization::l_entry(Index t) const {
  const Impl& s = *impl_;
  s.require_factors();
  if (t < 0 || t >= s.luparm[22]) bad("l_entry: index out of range");
  const std::int64_t l = s.lena - 1 - t;
  return {s.indc[l], s.indr[l], s.a[l]};
}

URow Factorization::u_row(Index k) const {
  const Impl& s = *impl_;
  s.require_factors();
  if (k < 0 || k >= s.luparm[15]) bad("u_row: position out of range");
  const Index i = s.p[k];
  // Defensive: a row of U within the rank without entries (replace_column
  // returns kRefactorize rather than leave one) is a zero diagonal.
  if (s.lenr[i] <= 0) return {i, s.q[k], 0.0, {}, {}};
  const Index l = s.locr[i];
  const auto len = static_cast<std::size_t>(s.lenr[i] - 1);
  return {i, s.indr[l], s.a[l], {s.indr.data() + l + 1, len}, {s.a.data() + l + 1, len}};
}

}  // namespace lusol

// ---------------------------------------------------------------------------
// Updates
// ---------------------------------------------------------------------------

namespace lusol {

// Called by an update routine that still lacks `need` free entries after a
// compression: move [tail, lena) to the end of a longer storage.
bool Factorization::Impl::grow(detail::Growth& g, Index tail, Index need, int site) {
  Impl& s = *static_cast<Impl*>(g.owner);
  const std::int64_t old_len = g.lena;
  const std::int64_t least = old_len + need;
  std::int64_t next = std::max(scaled(old_len, s.opt.storage.growth_factor), least);
  const std::int64_t cap = s.opt.storage.max_length;
  if (cap > 0) {
    if (least > cap) return false;
    next = std::min(next, cap);
  }
  const std::int64_t delta = next - old_len;
  if (static_cast<std::int64_t>(s.a.size()) >= next) {
    // Room in the allocation: move the tail within the arrays.
    detail::copy_entries(s.a.begin() + tail, s.a.begin() + old_len, s.a.begin() + tail + delta);
    detail::copy_entries(s.indc.begin() + tail, s.indc.begin() + old_len,
                         s.indc.begin() + tail + delta);
    detail::copy_entries(s.indr.begin() + tail, s.indr.begin() + old_len,
                         s.indr.begin() + tail + delta);
  } else {
    // All three arrays or none (std::bad_alloc leaves the old ones).
    detail::Storage<double> a2(static_cast<std::size_t>(next));
    detail::Storage<Index> c2(static_cast<std::size_t>(next)), r2(static_cast<std::size_t>(next));
    detail::copy_entries(s.a.begin(), s.a.begin() + tail, a2.begin());
    detail::copy_entries(s.indc.begin(), s.indc.begin() + tail, c2.begin());
    detail::copy_entries(s.indr.begin(), s.indr.begin() + tail, r2.begin());
    detail::copy_entries(s.a.begin() + tail, s.a.begin() + old_len, a2.begin() + tail + delta);
    detail::copy_entries(s.indc.begin() + tail, s.indc.begin() + old_len,
                         c2.begin() + tail + delta);
    detail::copy_entries(s.indr.begin() + tail, s.indr.begin() + old_len,
                         r2.begin() + tail + delta);
    s.a.swap(a2);
    s.indc.swap(c2);
    s.indr.swap(r2);
  }
  s.lena = next;
  ++s.growths;
  ++s.site_growths[static_cast<std::size_t>(site)];
  g.a = s.a.data();
  g.indc = s.indc.data();
  g.indr = s.indr.data();
  g.lena = next;
  return true;
}

template <class Call>
UpdateResult Factorization::Impl::update(Call&& call) {
  // The parameters the update routines read, from the current options.
  parmlu[1] = opt.update_tolerance;
  parmlu[2] = opt.drop_tolerance;
  parmlu[3] = opt.singularity_tolerance;
  parmlu[4] = opt.relative_singularity_tolerance;
  parmlu[5] = opt.compression_factor;
  const Index r0 = luparm[15];
  stamp = detail::next_stamp();
  detail::Growth g;
  g.a = a.data();
  g.indc = indc.data();
  g.indr = indr.data();
  g.lena = lena;
  g.owner = this;
  g.grow = &Impl::grow;
  Index inform = 0;
  double diag = 0, vnorm = 0;
  try {
    call(g, inform, diag, vnorm);
  } catch (...) {
    forget();
    throw;
  }
  UpdateResult r;
  if (inform == 7) {
    forget();
    r.status = UpdateStatus::kOutOfStorage;
    return r;
  }
  if (inform == 12) {
    forget();
    r.status = UpdateStatus::kNonFiniteFactors;
    return r;
  }
  if (inform < -1 || inform > 2) {
    forget();
    throw std::runtime_error("lusol: update failed (inform " + std::to_string(inform) + ")");
  }
  ++updates;
  r.rank_change = static_cast<int>(luparm[15] - r0);
  r.diagonal = diag;
  r.norm = vnorm;
  if (r.rank_change != 0)
    sticky |= static_cast<std::uint32_t>(RefactorizationReason::kRankChangedByUpdate);
  if (inform == 2) {
    r.status = UpdateStatus::kUnstable;
    sticky |= static_cast<std::uint32_t>(RefactorizationReason::kUnstableUpdate);
  } else if (luparm[15] < std::min(m, n)) {
    r.status = UpdateStatus::kSingular;
  }
  return r;
}

namespace {
void check_spike(const LSolvedColumn& spike, std::uint64_t stamp, Index m, const char* who) {
  if (spike.values().empty() || spike.values().size() != static_cast<std::size_t>(m) ||
      detail::SpikeAccess::stamp(spike) != stamp)
    misuse(std::string(who) +
           ": the L-solved column was computed with other factors (or they changed since)");
}
}  // namespace

namespace {
// Non-finite data: reported before anything is touched.
UpdateResult non_finite() {
  UpdateResult r;
  r.status = UpdateStatus::kNonFiniteInput;
  return r;
}
}  // namespace

#define LUSOL_STATE                                                                           \
  g.lena, s.luparm.data(), s.parmlu.data(), g.a, g.indc, g.indr, s.p.data(), s.q.data(),     \
      s.lenc.data(), s.lenr.data(), s.locc.data(), s.locr.data()

// lu8rpc (LUSOL, and the port unchanged) can lose the pivot structure of U
// when the rank before the update is below min(m, n): lu7elm then adds a row
// whose only entry lies in column jrep, and the cyclic permutation pairs it
// with another column. At full rank this cannot happen: with rank m (m <= n)
// lu7elm is not called (no rows beyond the rank); with rank n < m the new row
// ends in position n-1 together with column jrep (the port's correction of
// lu8rpc's q permutation), and the row left in position n is eliminated
// completely by lu7for and removed by lu7rnk. So the check below runs only on
// factors that were rank-deficient, and costs one comparison otherwise.
UpdateResult Factorization::Impl::guard_replace(UpdateResult r,
                                                bool rank_deficient_before) noexcept {
  if (!rank_deficient_before) return r;
  if (r.status != UpdateStatus::kOk && r.status != UpdateStatus::kSingular &&
      r.status != UpdateStatus::kUnstable)
    return r;
  if (u_rows_valid()) return r;
  forget();
  UpdateResult out;
  out.status = UpdateStatus::kRefactorize;
  return out;
}

UpdateResult Factorization::replace_column(Index j, std::span<const double> col) {
  Impl& s = *impl_;
  s.require_factors();
  if (j < 0 || j >= s.n) bad("replace_column: column out of range");
  check_size(col.size(), s.m, "replace_column: column");
  s.reject_own(col.data(), col.size_bytes(), "replace_column: column");
  if (!copy_if_finite(col, s.ws1.data())) return non_finite();
  const bool deficient = s.luparm[15] < std::min(s.m, s.n);
  const UpdateResult r =
      s.update([&](detail::Growth& g, Index& inform, double& diag, double& vnorm) {
        detail::lu8rpc_t<true>(1, 1, s.m, s.n, j, s.ws1.data(), s.ws2.data(), LUSOL_STATE, inform,
                               diag, vnorm, &g);
      });
  return s.guard_replace(r, deficient);
}

UpdateResult Factorization::replace_column(Index j, const LSolvedColumn& spike) {
  Impl& s = *impl_;
  s.require_factors();
  if (j < 0 || j >= s.n) bad("replace_column: column out of range");
  check_spike(spike, s.stamp, s.m, "replace_column");
  if (!copy_if_finite(spike.values(), s.ws1.data())) return non_finite();
  const bool deficient = s.luparm[15] < std::min(s.m, s.n);
  const UpdateResult r =
      s.update([&](detail::Growth& g, Index& inform, double& diag, double& vnorm) {
        detail::lu8rpc_t<true>(1, 2, s.m, s.n, j, s.ws1.data(), s.ws2.data(), LUSOL_STATE, inform,
                               diag, vnorm, &g);
      });
  return s.guard_replace(r, deficient);
}

UpdateResult Factorization::add_column(std::span<const double> col) {
  Impl& s = *impl_;
  s.require_factors();
  check_size(col.size(), s.m, "add_column: column");
  s.reject_own(col.data(), col.size_bytes(), "add_column: column");
  if (!all_finite(col)) return non_finite();
  try {
    s.ensure_dims(s.m, s.n + 1);
  } catch (...) {
    s.forget();
    throw;
  }
  std::copy(col.begin(), col.end(), s.ws1.begin());
  return s.update([&](detail::Growth& g, Index& inform, double& diag, double& vnorm) {
    ++s.n;
    detail::lu8adc_t<true>(1, s.m, s.n, s.ws1.data(), s.ws2.data(), LUSOL_STATE, inform, diag,
                           vnorm, &g);
  });
}

UpdateResult Factorization::add_column(const LSolvedColumn& spike) {
  Impl& s = *impl_;
  s.require_factors();
  check_spike(spike, s.stamp, s.m, "add_column");
  if (!all_finite(spike.values())) return non_finite();
  try {
    s.ensure_dims(s.m, s.n + 1);
  } catch (...) {
    s.forget();
    throw;
  }
  std::copy(spike.values().begin(), spike.values().end(), s.ws1.begin());
  return s.update([&](detail::Growth& g, Index& inform, double& diag, double& vnorm) {
    ++s.n;
    detail::lu8adc_t<true>(2, s.m, s.n, s.ws1.data(), s.ws2.data(), LUSOL_STATE, inform, diag,
                           vnorm, &g);
  });
}

UpdateResult Factorization::delete_column(Index j) {
  Impl& s = *impl_;
  s.require_factors();
  if (j < 0 || j >= s.n) bad("delete_column: column out of range");
  if (s.n < 2) bad("delete_column: the last column cannot be deleted");
  return s.update([&](detail::Growth& g, Index& inform, double&, double&) {
    detail::lu8dlc_t<true>(s.m, s.n, j, LUSOL_STATE, inform, &g);
    --s.n;
  });
}

UpdateResult Factorization::add_row(std::span<const double> row) {
  Impl& s = *impl_;
  s.require_factors();
  check_size(row.size(), s.n, "add_row: row");
  s.reject_own(row.data(), row.size_bytes(), "add_row: row");
  if (!all_finite(row)) return non_finite();
  try {
    s.ensure_dims(s.m + 1, s.n);
  } catch (...) {
    s.forget();
    throw;
  }
  std::copy(row.begin(), row.end(), s.ws1.begin());
  return s.update([&](detail::Growth& g, Index& inform, double& diag, double&) {
    s.lenr[static_cast<std::size_t>(s.m)] = 0;  // lu8adr may compress with the new row
    s.locr[static_cast<std::size_t>(s.m)] = 0;
    ++s.m;
    detail::lu8adr_t<true>(s.m, s.n, s.ws1.data(), LUSOL_STATE, inform, diag, &g);
  });
}

UpdateResult Factorization::replace_row(Index i, std::span<const double> row) {
  Impl& s = *impl_;
  s.require_factors();
  if (i < 0 || i >= s.m) bad("replace_row: row out of range");
  check_size(row.size(), s.n, "replace_row: row");
  s.reject_own(row.data(), row.size_bytes(), "replace_row: row");
  if (!copy_if_finite(row, s.ws3.data())) return non_finite();
  return s.update([&](detail::Growth& g, Index& inform, double&, double&) {
    // mode1 = 1: the old row is computed from the factors (into ws1).
    detail::lu8rpr_t<true>(1, 1, s.m, s.n, i, s.ws2.data(), s.ws1.data(), s.ws3.data(),
                           LUSOL_STATE, inform, &g);
  });
}

UpdateResult Factorization::zero_row_to_end(Index i) {
  Impl& s = *impl_;
  s.require_factors();
  if (i < 0 || i >= s.m) bad("zero_row_to_end: row out of range");
  return s.update([&](detail::Growth& g, Index& inform, double&, double&) {
    detail::lu8dlr_t<true>(1, s.m, s.n, i, s.ws2.data(), s.ws1.data(), LUSOL_STATE, inform, &g);
  });
}

UpdateResult Factorization::rank_one_update(double beta, std::span<const double> v,
                                            std::span<const double> w) {
  Impl& s = *impl_;
  s.require_factors();
  check_size(v.size(), s.m, "rank_one_update: v");
  check_size(w.size(), s.n, "rank_one_update: w");
  s.reject_own(v.data(), v.size_bytes(), "rank_one_update: v");
  s.reject_own(w.data(), w.size_bytes(), "rank_one_update: w");
  if (!std::isfinite(beta) || !all_finite(v) || !all_finite(w)) return non_finite();
  std::copy(v.begin(), v.end(), s.ws2.begin());
  std::copy(w.begin(), w.end(), s.ws1.begin());
  return s.update([&](detail::Growth& g, Index& inform, double&, double&) {
    detail::lu8mod_t<true>(1, s.m, s.n, beta, s.ws2.data(), s.ws1.data(), LUSOL_STATE, inform,
                           &g);
  });
}

UpdateResult Factorization::rank_one_update(double beta, const LSolvedColumn& y,
                                            std::span<const double> w) {
  Impl& s = *impl_;
  s.require_factors();
  check_spike(y, s.stamp, s.m, "rank_one_update");
  check_size(w.size(), s.n, "rank_one_update: w");
  s.reject_own(w.data(), w.size_bytes(), "rank_one_update: w");
  if (!std::isfinite(beta) || !all_finite(y.values()) || !all_finite(w)) return non_finite();
  std::copy(y.values().begin(), y.values().end(), s.ws2.begin());
  std::copy(w.begin(), w.end(), s.ws1.begin());
  return s.update([&](detail::Growth& g, Index& inform, double&, double&) {
    detail::lu8mod_t<true>(2, s.m, s.n, beta, s.ws2.data(), s.ws1.data(), LUSOL_STATE, inform,
                           &g);
  });
}

#undef LUSOL_STATE

RefactorizationAdvice Factorization::refactorization_advice() const noexcept {
  const Impl& s = *impl_;
  RefactorizationAdvice r;
  if (s.state != Impl::State::kFactors) return r;
  const RefactorizationPolicy& pol = s.opt.refactorization;
  r.reasons = s.sticky;
  if (s.updates >= pol.max_updates)
    r.reasons |= static_cast<std::uint32_t>(RefactorizationReason::kUpdateCount);
  // LUSOL's lenU (luparm[23]) can fall short after updates: count the entries.
  const double fill = static_cast<double>(s.luparm[22] + s.u_count());
  if (fill > pol.max_fill_ratio * static_cast<double>(s.fill0))
    r.reasons |= static_cast<std::uint32_t>(RefactorizationReason::kFill);
  return r;
}

}  // namespace lusol
