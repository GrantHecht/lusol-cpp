// SPDX-License-Identifier: MIT OR BSD-3-Clause
// Copyright (c) 2016 Systems Optimization Laboratory (LUSOL)
// Copyright (c) 2026 Grant Hecht (C++ port)
//
// lusol-cpp: the C++ interface, class lusol::Factorization.
//
// A Factorization owns sparse LU factors A = L*U of an m x n matrix (square or
// rectangular, possibly singular), computed and updated by the routines of
// lusol/routines.hpp (namespace lusol::raw), and owns their storage.
//   * L is a row permutation of a unit lower triangular matrix and U a row and
//     column permutation of an upper trapezoidal matrix. row_order() and
//     column_order() (p and q) give the pivot sequence: position k pivots on
//     row p[k] and column q[k].
//   * All indices are 0-based; "none" is -1.
//   * Misuse (wrong sizes, out-of-range indices, duplicate entries, a call in
//     the wrong state, invalid options) throws std::invalid_argument or
//     std::logic_error. Numerical outcomes (singular, non-finite input, storage
//     limit, unstable update) are returned as status values.
//   * The object never refactorizes, repairs, scales or equilibrates by itself:
//     it reports (statuses, rank, singularities, refactorization advice) and the
//     caller decides.
//   * Thread safety: the library has no global mutable state other than an
//     atomic counter, so distinct objects may be used concurrently. Const member
//     functions may run concurrently on one object; the const solves that need
//     scratch take a SolveWorkspace, one per thread. Non-const member functions
//     need exclusive access.
#ifndef LUSOL_LUSOL_HPP
#define LUSOL_LUSOL_HPP

#include <concepts>
#include <cstdint>
#include <memory>
#include <span>
#include <vector>

#include "lusol/routines.hpp"

namespace lusol {

// The version of this library (as in CMake's project version).
inline constexpr int kVersionMajor = 0;
inline constexpr int kVersionMinor = 3;
inline constexpr int kVersionPatch = 1;

// Index types accepted in input views. Entries are copied into the 64-bit
// internal storage, which LUSOL overwrites anyway.
template <class I>
concept InputIndex = std::same_as<I, std::int32_t> || std::same_as<I, std::int64_t>;

// ---------------------------------------------------------------------------
// Input
// ---------------------------------------------------------------------------

// Compressed sparse column matrix: column j holds the entries
// col_start[j] .. col_start[j+1]-1 of row_index and values, rows in any order.
// Entries with |value| <= Options::drop_tolerance are dropped, as in LUSOL.
// Checked (std::invalid_argument): sizes, col_start[0] == 0, col_start
// nondecreasing, row indices in range; duplicate (row, column) pairs.
template <InputIndex I>
struct CscView {
  Index rows = 0;
  Index cols = 0;
  std::span<const I> col_start;    // cols + 1 entries
  std::span<const I> row_index;    // at least col_start[cols] entries
  std::span<const double> values;  // at least col_start[cols] entries
};

// Coordinate (triplet) matrix, entries in any order; same rules as CscView.
template <InputIndex I>
struct TripletView {
  Index rows = 0;
  Index cols = 0;
  std::span<const I> row_index;
  std::span<const I> col_index;
  std::span<const double> values;
};

// A selection of columns of [A, slack_value * I]: column k of the factorized
// matrix B is
//   A(:, columns[k])                       if columns[k] < A.cols,
//   slack_value * e_(columns[k] - A.cols)  if A.cols <= columns[k] < A.cols + A.rows.
// This is the basis of an LP or QP with slacks. B has A.rows rows and
// columns.size() columns. Only the selected columns of A are read and checked,
// so the cost does not depend on the number of entries of A. A column may be
// selected twice (B is then singular, which is reported).
template <InputIndex I>
struct ColumnSelection {
  std::span<const I> columns;
  double slack_value = 1.0;
};

// ---------------------------------------------------------------------------
// Options
// ---------------------------------------------------------------------------

enum class Pivoting : std::uint8_t {
  kPartial,    // TPP: threshold partial pivoting (fastest; weakest at revealing rank)
  kRook,       // TRP: threshold rook pivoting (rank-revealing)
  kComplete,   // TCP: threshold complete pivoting (rank-revealing)
  kSymmetric,  // TSP: diagonal pivots, for symmetric definite or quasi-definite
               //      matrices; needs rows == cols
};

// How much storage (entries of the value and index arrays, 24 bytes each) the
// factorization runs with. These are the library's own choices, not LUSOL's.
// The length LUSOL works with depends on these options and the input only,
// never on what the object allocated before, so neither does the result.
struct StorageOptions {
  // Length of the first attempt; 0 = the schedule
  //   max(initial_factor * nnz + 2 * (rows + cols), 10 * rows, 10 * cols, 10000),
  // nnz = entries of the input (selected columns). A nonzero value is used as
  // given, raised to the least length lu1fac accepts if smaller (nnz; with
  // rook or complete pivoting also rows + 1 or cols + 1).
  std::int64_t initial_length = 0;
  double initial_factor = 5.0;
  // After an attempt that runs out of storage, the next length is
  //   max(growth_factor * length, the minimum LUSOL reports, length + 1);
  // the same factor sizes the growth in updates (at least what the update needs).
  double growth_factor = 2.0;
  // Upper limit on the length; 0 = none. Reaching it is reported, never ignored.
  std::int64_t max_length = 0;
};

// When refactorization_advice() reports that a new factorization is due.
// These thresholds are the library's own defaults; the object only reports.
struct RefactorizationPolicy {
  Index max_updates = 100;      // updates since the last factorization
  double max_fill_ratio = 3.0;  // nnz(L) + nnz(U) against their values after factorizing
};

// Every LUSOL input parameter (luparm, parmlu) has a field here. Defaults are
// the values LUSOL documents as typical (lusol.f90), except solve_zero_tolerance
// and the two nested structs, which are this library's own.
struct Options {
  Pivoting pivoting = Pivoting::kPartial;  // luparm[5]
  Index max_search_columns = 5;            // luparm[2] maxcol: columns searched per pivot
  bool keep_factors = true;                // luparm[7] keepLU: false = rank and orders only
  double factor_tolerance = 10.0;          // parmlu[0] Ltol1: |L_ij| bound in factorize
                                           //   (TPP 10 or 100; TRP, TCP, TSP 4 to 10)
  double update_tolerance = 10.0;          // parmlu[1] Ltol2: |L_ij| bound in updates
  double drop_tolerance = 3.0e-13;         // parmlu[2] small: entries with |x| <= small are
                                           //   dropped in factorize and updates (absolute)
  double singularity_tolerance = 3.7e-11;  // parmlu[3] Utol1: |U_kk| <= Utol1 flags q[k]
  double relative_singularity_tolerance = 3.7e-11;  // parmlu[4] Utol2: |U_kk| <= Utol2 *
                                                    //   max|U(:, q[k])| flags q[k]
  double compression_factor = 3.0;  // parmlu[5] Uspace: compress a file whose length exceeds
                                    //   this times its live entries
  double density_rows_off = 0.3;    // parmlu[6] dens1: from this density, search columns only
  double density_dense = 0.5;       // parmlu[7] dens2: from this density, switch to dense LU
                                    //   (if storage allows)
  // Entries with |x| <= solve_zero_tolerance are treated as zero in solves.
  // 0 skips exact zeros only, so the solves are scale invariant. LUSOL uses
  // drop_tolerance here (absolute): set it to drop_tolerance for LUSOL's solves.
  double solve_zero_tolerance = 0.0;
  StorageOptions storage;
  RefactorizationPolicy refactorization;
};

// ---------------------------------------------------------------------------
// Results
// ---------------------------------------------------------------------------

enum class [[nodiscard]] FactorStatus : std::uint8_t {
  kOk,               // rank() == min(rows, cols) and no diagonal of U flagged small
  kSingular,         // factors valid, but rank() < min(rows, cols) or a diagonal of U was
                     //   flagged small; see singularities(). (LUSOL's inform 1 also
                     //   covers a wide matrix's columns beyond the rank; this does not.)
  kNonFiniteInput,   // an entry is NaN or Inf; no factors
  kNoDiagonalPivot,  // Pivoting::kSymmetric found no acceptable diagonal pivot; no factors
  kOutOfStorage,     // StorageOptions::max_length reached; no factors
  kNonFiniteFactors,  // the input is finite, but the elimination overflowed: an entry of L
                      //   or U would be Inf or NaN; no factors. The matrix has entries near
                      //   the largest double (or tiny pivots): scale it and factorize again.
                      //   With kSymmetric this takes precedence over kNoDiagonalPivot when
                      //   an overflowed value is left among the entries not yet eliminated.
};

enum class [[nodiscard]] UpdateStatus : std::uint8_t {
  kOk,            // factors updated, rank == min(rows, cols)
  kSingular,      // factors updated, rank < min(rows, cols)
  kUnstable,      // factors updated (rank() is current), but LUSOL's stability test
                  //   failed: |diagonal| * relative_singularity_tolerance > norm. Column
                  //   updates only. As in LUSOL this also happens when the new column
                  //   has no part in the old rows of U (norm 0), for example when an
                  //   update restores the rank. LUSOL's advice: refactorize.
  kOutOfStorage,  // StorageOptions::max_length reached during the update; no factors
  kNonFiniteInput,  // beta or an entry of a vector (or of an L-solved column) is NaN or
                    //   Inf. Checked before anything is touched: the factors, the rank,
                    //   the update count and the advice are exactly as before the call and
                    //   remain usable, and an LSolvedColumn made from them stays valid.
                    //   (The status factorize uses for such input; there the factors are
                    //   lost, here the old ones are kept.) Values that turn non-finite
                    //   by overflow inside the update are reported as kNonFiniteFactors.
  kNonFiniteFactors,  // the data is finite, but the update overflowed: an entry of L or U
                      //   would be Inf or NaN. As for kOutOfStorage, the object holds no
                      //   factors (copy the object first to be able to go back): factorize
                      //   the updated matrix, scaled if its entries are near the largest
                      //   double.
  kRefactorize,  // replace_column on factors with rank() < min(rows, cols): LUSOL's update
                 //   could not keep U triangular in the pivot order (a row of U lost its
                 //   diagonal), so its rank and solves would be wrong. The object holds no
                 //   factors, as for kNonFiniteFactors: factorize the new matrix. (LUSOL
                 //   continues there with a wrong rank; see the README.)
};

struct [[nodiscard]] UpdateResult {
  UpdateStatus status = UpdateStatus::kOk;
  int rank_change = 0;  // -1, 0 or +1
  double diagonal = 0;  // new diagonal of U (column and row updates; else 0)
  double norm = 0;      // 1-norm of the new column's part in U (column updates; else 0)
};

enum class RefactorizationReason : std::uint32_t {
  kUpdateCount = 1u << 0,          // RefactorizationPolicy::max_updates reached
  kFill = 1u << 1,                 // RefactorizationPolicy::max_fill_ratio exceeded
  kUnstableUpdate = 1u << 2,       // an update returned UpdateStatus::kUnstable
  kRankChangedByUpdate = 1u << 3,  // an update changed the rank
};
struct RefactorizationAdvice {
  std::uint32_t reasons = 0;  // bits of RefactorizationReason
  bool due() const noexcept { return reasons != 0; }
  bool has(RefactorizationReason r) const noexcept {
    return (reasons & static_cast<std::uint32_t>(r)) != 0;
  }
};

// What a solve reports besides its solution: residual is the 1-norm of the
// components of the right-hand side that lie beyond the rank (rows p[k],
// k >= rank()) after the solve with L (solve, solve_u) or with U'
// (solve_transpose, solve_u_transpose), which the solution cannot match. It is
// zero when rank() == rows() (resp. cols()). For a consistent singular system
// it is a rounding-level number, not necessarily zero. Diagonals within the
// rank that were flagged small are divided by like the others (LUSOL's dense
// phase keeps every pivot): the residual does not account for them.
struct SolveInfo {
  double residual = 0;
};

// A position of the pivot sequence judged dependent at the last factorization.
struct Singularity {
  Index position;   // k
  Index column;     // q[k], or -1 if k >= cols (a tall matrix's unpivoted row)
  Index row;        // p[k], or -1 if k >= rows (a wide matrix's surplus column)
  double diagonal;  // |U_kk| if k < rank(), else 0
};

struct Statistics {
  // Of the last factorization (LUSOL's names in parentheses).
  Index rank = 0;                  // current rank (nrank)
  Index flagged_columns = 0;       // nsing: columns flagged dependent
  Index l0_columns = 0;            // numL0
  Index l0_nonzeros = 0;           // lenL0
  Index u0_nonzeros = 0;           // lenU0
  Index dense_columns_1 = 0;       // ndens1: columns left when the density reached dens1
  Index dense_columns_2 = 0;       // ndens2: columns left when it reached dens2
  Index markowitz_sum = 0;         // mersum
  Index triangular_u_rows = 0;     // nUtri
  Index triangular_l_rows = 0;     // nLtri
  Index slacks = 0;                // nslack: unit columns at the start of U
  Index min_diagonal_column = -1;  // jumin: column of the smallest |U_kk|
  double a_max = 0;                // Amax: max |a_ij|
  double ak_max = 0;               // Akmax: max |entry| generated (TRP, TCP, TSP)
  double growth = 0;               // TPP: Umax / Amax; else Akmax / Amax
  double u_diagonal_max = 0;       // DUmax
  double u_diagonal_min = 0;       // DUmin
  double l_max = 0;                // Lmax: max |L_ij|
  double u_max = 0;                // Umax: max |U_ij|
  // Current (after updates).
  Index l_nonzeros = 0;  // lenL
  Index u_nonzeros = 0;  // entries stored in U, counted (LUSOL's lenU can fall short)
  Index updates = 0;     // updates since the factorization
  // Storage: never part of the result.
  std::int64_t storage_length = 0;    // the length LUSOL works with now
  std::int64_t storage_capacity = 0;  // entries allocated
  Index factor_attempts = 0;          // lu1fac runs of the last factorize (1 = first fit)
  Index storage_growths = 0;          // growths in updates since the factorization
  Index compressions = 0;             // ncp
};

// One elementary operation of L^{-1}: v[row] += value * v[pivot_row]. L^{-1}
// applies entries 0, 1, ..., l_size()-1 in this order; the first
// l_initial_size() come from the factorization, the rest from updates.
struct LEntry {
  Index row;
  Index pivot_row;
  double value;
};

// One row of U: U(row, column) = diagonal, U(row, columns[t]) = values[t].
// For position k, row is row_order()[k]; column and diagonal are the entry
// LUSOL stores first in the row, its diagonal, and columns/values the other
// entries of the row; column is column_order()[k]. (Defensive: a row that
// holds no entries would be returned with diagonal 0, empty spans and column =
// column_order()[k]. replace_column returns UpdateStatus::kRefactorize rather
// than leave such a row, or a row not led by its pivot column.)
struct URow {
  Index row;
  Index column;
  double diagonal;
  std::span<const Index> columns;
  std::span<const double> values;
};

namespace detail {
struct FactorizationAccess;  // the tests' read access
struct WorkspaceAccess;
struct SpikeAccess;
}  // namespace detail

// L^{-1} a for a column a, as solve_l computes it for an update (the first
// half of an FTRAN). replace_column, add_column and rank_one_update accept it
// and skip their own solve with L. It records the factors it was computed
// with: using it after any change of those factors throws std::logic_error.
class LSolvedColumn {
 public:
  LSolvedColumn() = default;
  std::span<const double> values() const noexcept { return values_; }

 private:
  friend class Factorization;
  friend struct detail::SpikeAccess;
  std::vector<double> values_;
  std::uint64_t stamp_ = 0;
};

// Scratch for the const solves and products that need it: max(rows, cols)
// doubles, allocated on first use if smaller. One per concurrent caller.
class SolveWorkspace {
 public:
  SolveWorkspace() = default;
  // size >= 0, else std::invalid_argument.
  explicit SolveWorkspace(Index size);
  void resize(Index size);
  Index size() const noexcept { return static_cast<Index>(buffer_.size()); }

 private:
  friend struct detail::WorkspaceAccess;
  std::vector<double> buffer_;
};


// ---------------------------------------------------------------------------
// The factorization
// ---------------------------------------------------------------------------

class Factorization {
 public:
  explicit Factorization(const Options& options = {});  // validates the options
  ~Factorization();
  Factorization(const Factorization&);  // deep copy
  Factorization& operator=(const Factorization&);
  // A moved-from object may only be destroyed, assigned to or copied (the copy
  // is again moved-from).
  Factorization(Factorization&&) noexcept;
  Factorization& operator=(Factorization&&) noexcept;

  // Options. Validated (std::invalid_argument); on an exception the options
  // are unchanged. A change never alters factors that exist, and takes effect
  // as follows (read at the time of the call named):
  //   * pivoting, max_search_columns, keep_factors, factor_tolerance,
  //     density_rows_off, density_dense: at the next factorize. (What a
  //     factorization kept, keep_factors, stays what it was: has_factors()
  //     does not change by set_options.)
  //   * update_tolerance: at the next update.
  //   * singularity_tolerance, relative_singularity_tolerance, compression_factor:
  //     at the next factorize and at the next update (both read them).
  //   * drop_tolerance: at the next update and at the next factorize; it is also
  //     what solve_l(a, out) uses, at that call.
  //   * storage.initial_length, initial_factor: at the next factorize;
  //     storage.growth_factor and storage.max_length: at the next factorize and
  //     at every growth in an update.
  //   * solve_zero_tolerance: at the next solve (solve, solve_transpose,
  //     solve_l, solve_l_transpose, solve_u, solve_u_transpose).
  //   * refactorization (the policy): immediately, at the next
  //     refactorization_advice().
  const Options& options() const noexcept;
  void set_options(const Options& options);

  // Allocate for matrices up to rows x cols and the given storage length.
  // Changes no result.
  void reserve(Index rows, Index cols, std::int64_t storage_length);

  // ---- Factorize. Replaces any previous factors. -------------------------
  // The arguments are validated first (sizes, col_start, index ranges, the
  // views not pointing into this object's own storage, e.g. into row_order(),
  // column_order() or u_row()): if that throws std::invalid_argument, nothing
  // has started and the object is exactly as before the call, old factors
  // included. From then on the old factors are gone: kNonFiniteInput,
  // kNoDiagonalPivot, kOutOfStorage, kNonFiniteFactors, and any exception thrown later (a
  // duplicate (row, column) entry, which lu1fac finds, is reported as
  // std::invalid_argument but is such a later failure; std::bad_alloc) leave
  // the object without factors, otherwise valid. An attempt that runs out of
  // storage is repeated with more (StorageOptions).
  // An input view that overlaps an array of this object throws before anything
  // changes: copy the data first, if you need it.
  template <InputIndex I>
  FactorStatus factorize(const CscView<I>& a);
  template <InputIndex I>
  FactorStatus factorize(const CscView<I>& a, const ColumnSelection<I>& selection);
  template <InputIndex I>
  FactorStatus factorize(const TripletView<I>& a);

  // ---- State and rank ------------------------------------------------------
  // True after a factorization with status kOk or kSingular and keep_factors,
  // while no update lost the factors. Solves, products, views of L and U and
  // updates need it (else std::logic_error).
  bool has_factors() const noexcept;
  // True after a factorization with status kOk or kSingular, also without
  // keep_factors: rank(), the orders and singularities() are available.
  bool has_pivot_order() const noexcept;
  Index rows() const noexcept;
  Index cols() const noexcept;
  // LUSOL's nrank: the number of pivots, current after updates. Positions
  // k < rank() whose diagonal was flagged small also count (singularities()),
  // so cols() - statistics().flagged_columns is the rank the factorization
  // reveals.
  Index rank() const noexcept;
  Statistics statistics() const;   // O(rows)

  // Pivot sequence, current after updates: position k pivots on row_order()[k]
  // and column_order()[k]; positions k >= rank() are not pivoted.
  std::span<const Index> row_order() const noexcept;     // p, rows() entries
  std::span<const Index> column_order() const noexcept;  // q, cols() entries

  // Rank evidence of the last factorization. After an update they throw
  // std::logic_error: the factors no longer match them.
  //
  // singularities(): every position k that lies beyond the rank or whose
  // diagonal was flagged (Utol1, Utol2), in increasing k. LUSOL's slack repair
  // of a square basis B replaces column `column` of B by the unit column
  // e_row (a slack) for every entry, then factorizes again. What is
  // guaranteed (shown in the tests):
  //   * If every entry lies beyond the rank, one round gives a B that is
  //     nonsingular in exact arithmetic: row p[k] is not a pivot row of L, so
  //     L^{-1} e_p[k] = e_p[k], and the repaired B equals L times a matrix
  //     whose pivotal block is the old U(0:rank, 0:rank).
  //   * An entry within the rank (a small diagonal) has no such property: the
  //     repaired B can be singular again, and another round is needed.
  //   * With ColumnSelection::slack_value = +1 or -1, distinct unit columns
  //     are slacks that lu1fac pivots first and never flags, and each round
  //     turns at least one other column (structural, or a repeated slack) into
  //     a new slack: the rounds end with kOk after at most as many rounds as B
  //     has such other columns.
  std::vector<Singularity> singularities() const;
  // |w[j]| of lu1fac for column j: max |U(:, j)| at the factorization (with
  // keep_factors = false: the diagonal of U in column j).
  double column_u_max(Index j) const;

  // ---- Solves (rows() = m, cols() = n) -------------------------------------
  // x (n) solves A x = b (m); y (m) solves A' y = c (n). For singular or
  // rectangular A the solution is LUSOL's: components beyond the rank are zero.
  // The convenience forms use the object's own workspace (not const); the const
  // forms take one.
  SolveInfo solve(std::span<const double> b, std::span<double> x);
  SolveInfo solve(std::span<const double> b, std::span<double> x, SolveWorkspace& ws) const;
  SolveInfo solve_transpose(std::span<const double> c, std::span<double> y);
  SolveInfo solve_transpose(std::span<const double> c, std::span<double> y,
                            SolveWorkspace& ws) const;

  // Partial solves, in place or with the input overwritten, as in LUSOL.
  // solve_l, solve_l_transpose, multiply_l and multiply_l_transpose work in
  // place on their one vector. In every function with two vectors, other than
  // solve, solve_transpose and multiply_transpose(y, x, ws), the two must not
  // share any address, not even partly (the routines read one while writing the
  // other): std::invalid_argument is thrown, before anything is written. In
  // solve(b, x), solve_transpose(c, y) and multiply_transpose(y, x, ws) the
  // input is copied first, so the two may be the same vector, and may overlap.
  // solve_l(a, out) needs a to be other than out.values(). A vector that is
  // written must not point into this object's own storage
  // (std::invalid_argument).
  // solve(b, x) is solve_l(b) followed by solve_u(b, x); solve_transpose(c, y)
  // is solve_u_transpose(c, y) followed by solve_l_transpose(y).
  void solve_l(std::span<double> v) const;            // v (m) := L^{-1} v
  void solve_l_transpose(std::span<double> v) const;  // v (m) := L^{-T} v
  SolveInfo solve_u(std::span<const double> v, std::span<double> w) const;  // w (n): U w = v
  SolveInfo solve_u_transpose(std::span<double> w, std::span<double> v) const;  // v (m):
                                                                     // U' v = w; w overwritten
  // out := L^{-1} a (m) for an update, with drop_tolerance as the zero
  // tolerance (as the update's own solve with L): replace_column(j, out)
  // gives bitwise the same factors as replace_column(j, a).
  void solve_l(std::span<const double> a, LSolvedColumn& out) const;

  // ---- Products with the factors ------------------------------------------
  // With L*U, the matrix the factors represent (it differs from the input by
  // the dropped entries): y (m) = L U x (n); x (n) = (L U)' y (m).
  void multiply(std::span<const double> x, std::span<double> y) const;
  void multiply_transpose(std::span<const double> y, std::span<double> x,
                          SolveWorkspace& ws) const;
  void multiply_l(std::span<double> v) const;            // v (m) := L v
  void multiply_l_transpose(std::span<double> v) const;  // v (m) := L' v
  void multiply_u(std::span<const double> w, std::span<double> v) const;  // v (m) := U w (n)
  void multiply_u_transpose(std::span<const double> v, std::span<double> w) const;  // w := U'v

  // ---- Updates (Bartels-Golub; LUSOL's lu8 routines) ------------------------
  // Each needs has_factors(). The data is copied before anything changes: an
  // input that points into this object's own storage (a view of u_row(), for
  // example) throws std::invalid_argument, and non-finite data returns
  // UpdateStatus::kNonFiniteInput with the factors untouched. Storage grows
  // inside the update when needed (StorageOptions); the result does not depend
  // on it. On kOutOfStorage, kNonFiniteFactors and kRefactorize, and if
  // std::bad_alloc is thrown, the object holds no factors (copy the object
  // first to be able to go back).
  // Column j := a (m), or := the column whose L^{-1} a is `spike`. On factors
  // with rank() < min(rows(), cols()) the result is checked (O(rank())): every
  // row of U within the rank must still store its diagonal first, in its pivot
  // column; else kRefactorize. At full rank the check is skipped (it cannot fail).
  UpdateResult replace_column(Index j, std::span<const double> a);
  UpdateResult replace_column(Index j, const LSolvedColumn& spike);
  // Append a as column n; cols() grows by one.
  UpdateResult add_column(std::span<const double> a);
  UpdateResult add_column(const LSolvedColumn& spike);
  // Delete column j; columns j+1.. move to j..; cols() shrinks by one (needs cols() >= 2).
  UpdateResult delete_column(Index j);
  // Append `row` (n) as row m; rows() grows by one.
  UpdateResult add_row(std::span<const double> row);
  // Row i := `row` (n); the old row is computed from the factors.
  UpdateResult replace_row(Index i, std::span<const double> row);
  // Row i := 0, then rows i+1..m-1 move up one and the zero row becomes row
  // m-1; rows() does not change (LUSOL's row deletion, lu8dlr).
  UpdateResult zero_row_to_end(Index i);
  // A := A + beta v w', v (m), w (n); or with y = L^{-1} v given.
  UpdateResult rank_one_update(double beta, std::span<const double> v,
                               std::span<const double> w);
  UpdateResult rank_one_update(double beta, const LSolvedColumn& y, std::span<const double> w);

  // Whether a refactorization is due by the policy and the updates' outcomes.
  // The object only reports; the caller owns A and decides. The fill is
  // l_nonzeros + u_nonzeros as statistics() reports them, the entries of U
  // counted from the row lengths (LUSOL's own counter can fall short); the
  // count costs O(rank()) per call.
  RefactorizationAdvice refactorization_advice() const noexcept;

  // ---- Read access to the factors (needs has_factors()) ---------------------
  // Spans stay valid until the next non-const call.
  double pivot(Index k) const;            // u_row(k).diagonal, k < rank()
  Index l_size() const noexcept;          // number of LEntry
  Index l_initial_size() const noexcept;  // of which from the factorization
  LEntry l_entry(Index t) const;          // t < l_size()
  URow u_row(Index k) const;              // the row of U at position k < rank()

 private:
  friend struct detail::FactorizationAccess;
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

}  // namespace lusol

#endif  // LUSOL_LUSOL_HPP
