// SPDX-License-Identifier: MIT OR BSD-3-Clause
// Copyright (c) 2026 Grant Hecht (C++ port)
//
// The state behind lusol::Factorization (not installed).
#ifndef LUSOL_FACTORIZATION_IMPL_HPP
#define LUSOL_FACTORIZATION_IMPL_HPP

#include <array>
#include <cstdint>
#include <vector>

#include "lusol/lusol.hpp"
#include "lusol_internal.hpp"

namespace lusol {

namespace detail {
// A process-wide counter: every change of an object's factors takes a new
// value, so an LSolvedColumn can tell which factors it belongs to.
std::uint64_t next_stamp() noexcept;
}  // namespace detail

struct Factorization::Impl {
  enum class State : std::uint8_t {
    kNone,       // no factorization, or it failed, or an update lost the factors
    kOrderOnly,  // factorized with keep_factors = false: rank and orders only
    kFactors,    // L and U held
  };

  Options opt;
  State state = State::kNone;
  Index m = 0, n = 0;
  std::int64_t lena = 0;  // the length LUSOL works with (a.size() is the capacity)
  std::array<Index, 30> luparm{};
  std::array<double, 30> parmlu{};
  std::vector<double> a;
  std::vector<Index> indc, indr;
  std::vector<Index> p, q, lenc, lenr, locc, locr, iploc, iqloc, ipinv, iqinv;
  std::vector<double> w;         // lu1fac's w: column flags of the factorization
  std::vector<double> ws1, ws2, ws3;  // workspace of the non-const members
  Index attempts = 0, growths = 0, updates = 0;
  Index fill0 = 0;           // lenL + lenU after the factorization
  std::uint32_t sticky = 0;  // RefactorizationReason bits set by updates
  std::uint64_t stamp = 0;   // changes whenever the factors change
  // Growths in updates by place (detail::GrowthSite), for the tests.
  std::array<Index, detail::kGrowthSites + 1> site_growths{};

  void ensure_dims(Index mm, Index nn);
  void ensure_storage(std::int64_t len);
  void load_parameters();
  void forget() noexcept;
  // Does [ptr, ptr + bytes) share an address with any array of this object?
  bool owns(const void* ptr, std::size_t bytes) const noexcept;
  // Throws std::invalid_argument if it does (the caller changed nothing yet).
  void reject_own(const void* ptr, std::size_t bytes, const char* what) const;
  template <InputIndex I>
  void reject_own_csc(const CscView<I>& a) const;
  Index u_count() const noexcept;  // entries of U, counted (rows of the rank's pivots)
  bool full_rank() const noexcept;
  // Every row of U within the rank holds entries and stores its diagonal first,
  // in its pivot column: lenr[p[k]] > 0 and indr[locr[p[k]]] == q[k], k < rank.
  bool u_rows_valid() const noexcept;
  // replace_column's check after the update (see the header, kRefactorize).
  UpdateResult guard_replace(UpdateResult r, bool rank_deficient_before) noexcept;
  void require_order() const;
  void require_factors() const;
  void require_fresh() const;  // a factorization and no update since
  // lu6sol and lu6mul on copies of luparm/parmlu; lu6sol with parmlu[2] = small.
  // lu6sol returns the residual (parmlu[19]).
  double lu6sol(Index mode, double* v, double* w, double small) const;
  void lu6mul(Index mode, double* v, double* w) const;
  template <class Fill>
  FactorStatus run(Index mm, Index nn, std::int64_t nelem, Fill&& fill);

  // Updates: `call` runs one lu8 routine (kGrow = true) on the Growth it is
  // given; update() handles parameters, growth, statuses and failures.
  template <class Call>
  UpdateResult update(Call&& call);
  static bool grow(detail::Growth& g, Index tail, Index need, int site);
};

namespace detail {
struct SpikeAccess {
  static std::uint64_t stamp(const LSolvedColumn& c) noexcept { return c.stamp_; }
};

struct WorkspaceAccess {
  static double* data(SolveWorkspace& ws) noexcept { return ws.buffer_.data(); }
};

// Read access to the state, for the tests.
struct FactorizationAccess {
  static const Factorization::Impl& impl(const Factorization& f) { return *f.impl_; }
  // Moves the L file to the end of a storage `extra` entries longer, as a
  // growth in an update does (the factors do not change).
  static void relocate(Factorization& f, Index extra) {
    Factorization::Impl& s = *f.impl_;
    Growth g;
    g.a = s.a.data();
    g.indc = s.indc.data();
    g.indr = s.indr.data();
    g.lena = s.lena;
    g.owner = &s;
    const auto saved = s.opt.storage;
    s.opt.storage.growth_factor = 1.0;
    s.opt.storage.max_length = 0;
    Factorization::Impl::grow(g, s.lena - s.luparm[22], extra, 0);
    s.opt.storage = saved;
    s.growths = 0;
    s.site_growths.fill(0);
  }
};
}  // namespace detail

}  // namespace lusol

#endif  // LUSOL_FACTORIZATION_IMPL_HPP
