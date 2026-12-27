# lusol-cpp

An independent C++ port of LUSOL — not a Stanford release, and not affiliated
with or endorsed by Stanford University or the Systems Optimization Laboratory.

LUSOL computes and maintains sparse LU factors of a square or rectangular,
possibly singular, sparse matrix. It was written by Michael Saunders and
colleagues at the Systems Optimization Laboratory (SOL), Stanford University,
and is described in

> P. E. Gill, W. Murray, M. A. Saunders and M. H. Wright (1987),
> Maintaining LU factors of a general sparse matrix,
> *Linear Algebra and its Applications* 88/89, 239–270.

This repository is a direct, routine-by-routine C++20 translation of the
Fortran in the standalone LUSOL distribution
[nwh/lusol](https://github.com/nwh/lusol) at commit
[`e35b66d`](https://github.com/nwh/lusol/tree/e35b66d23729936bd475b31d933feca2b0021a13).
It follows the reference's algorithms exactly: the same pivot order, the same
fill, the same storage layout, the same parameters (`luparm`, `parmlu`) and the
same return codes. It has no dependencies beyond the C++ standard library.

## Two layers

* **The routines**, `#include <lusol/routines.hpp>`, namespace `lusol::raw`:
  the ported LUSOL routines with LUSOL's arguments (caller-owned arrays,
  `luparm`/`parmlu`, `inform` codes), 0-based. For code that already drives
  LUSOL through its routine interface, and for anyone who needs a mode or an
  array the class does not expose. See [The routines](#the-routines-lusolraw).
* **The class**, `#include <lusol/lusol.hpp>`, `lusol::Factorization`: owns
  the storage and calls the same routines. Named options for every LUSOL
  parameter, status enums, solves, products, views of the factors, and the
  updates, with the storage grown as needed. For new code. See
  [The C++ interface](#the-c-interface).

The class makes no decision of its own about the factors: it never
refactorizes, repairs or scales by itself, and every LUSOL parameter can be
set. Its own choices are listed under [Its own defaults](#its-own-defaults).
Before version 1.0 either layer may change in a minor version (0.x).

## The C++ interface

```cpp
#include <lusol/lusol.hpp>

lusol::Options options;                    // LUSOL's typical values
options.pivoting = lusol::Pivoting::kRook;
lusol::Factorization lu(options);

// A in compressed sparse columns (int32 or int64 indices), or as triplets
// (lusol::TripletView); a lusol::ColumnSelection picks columns of [A, I].
lusol::FactorStatus status = lu.factorize(lusol::CscView<int>{m, n, start, row, value});
if (status == lusol::FactorStatus::kSingular) {
  for (const lusol::Singularity& s : lu.singularities()) { /* s.column, s.row */ }
}

lu.solve(b, x);                            // A x = b
lu.solve_transpose(c, y);                  // A' y = c
lusol::UpdateResult r = lu.replace_column(j, a_new);
if (lu.refactorization_advice().due()) { /* refactorize when it suits you */ }
```

A complete program (a basis of `[A, I]`, slack repair, 100 column
replacements) is in
[`examples/factorization_example.cpp`](examples/factorization_example.cpp).
The header `include/lusol/lusol.hpp` documents every member. In short:

* **Factorize** from CSC, from a selection of columns of `[A, slack*I]`, or
  from triplets. Statuses: `kOk`, `kSingular` (factors usable;
  `singularities()` lists the dependent columns with the row each would
  pair with, for a slack repair), `kNonFiniteInput`, `kNoDiagonalPivot`
  (symmetric pivoting), `kOutOfStorage` (only with a storage limit),
  `kNonFiniteFactors` (finite input whose elimination overflows).
* **Solve** with `A`, `A'`, `L`, `L'`, `U`, `U'`; multiply by the same. The
  solves report the residual of a singular system (`SolveInfo::residual`).
  The `const` overloads take a `lusol::SolveWorkspace` and may run from
  several threads at once on one object.
* **Update**: replace, add or delete a column; add, replace or zero a row;
  a rank-one change `A + beta v w'`. Column updates and rank-one changes
  also take the column already solved with `L` (`lusol::LSolvedColumn`),
  as an FTRAN computes it; the object rejects one computed with other
  factors. An update whose arithmetic overflows returns
  `UpdateStatus::kNonFiniteFactors` and, as on `kOutOfStorage`, leaves the
  object without factors. A column replacement on rank-deficient factors
  that LUSOL cannot carry out correctly returns `UpdateStatus::kRefactorize`,
  also without factors (see [Differences from LUSOL](#differences-from-lusol)).
* **Read** the factors: pivot orders, entries of `L`, rows of `U`,
  statistics.

The storage is the object's own. A factorization that runs out of room is
repeated with more, and an update that runs out grows the storage and
continues; neither changes the result, which depends on the input and the
options only (the result of `lu1fac` can depend on its storage length, so
the lengths tried follow a fixed schedule rather than what was allocated
before). `reserve()` allocates in advance.

### Its own defaults

`Options` has a field for every input parameter of LUSOL (`luparm`,
`parmlu`), with LUSOL's documented typical values as defaults. The class
adds three settings of its own:

* `StorageOptions`: the storage schedule. The first length is computed from
  the number of entries and the dimensions, each retry multiplies it by
  `growth_factor` (2); `initial_length` sets the first length directly and
  `max_length` limits it.
* `RefactorizationPolicy`: when `refactorization_advice()` says a
  refactorization is due: after 100 updates, when `L` and `U` have grown to
  3 times their entries after the factorization, or after an update was
  unstable or changed the rank. The object only advises. The advice does not
  say anything about the accuracy of the solutions: the object does not keep
  `A`, so a caller who needs that should check the residual `b - A x` from
  time to time and refactorize if it is too large.
* `solve_zero_tolerance` = 0 (see [Other differences](#other-differences)).

## What is ported

| Routine | Purpose |
|---|---|
| `lu1fac` | Factorize `A = L U` with threshold partial (TPP), rook (TRP), complete (TCP) or symmetric (TSP) pivoting, including the switch to a dense LU (`lu1ful`, `lu1DPP`, `lu1DCP`) and the heap used by TCP |
| `lu6sol` | Solve with `L`, `L'`, `U`, `U'`, `A`, `A'` (modes 1–6) and the symmetric modes 7–8 |
| `lu6mul` | Multiply by `L`, `L'`, `U`, `U'`, `A`, `A'` |
| `lu8rpc` | Replace a column (Bartels–Golub update) |
| `lu8adc`, `lu8dlc` | Add / delete a column |
| `lu8adr`, `lu8dlr` | Add / delete a row |
| `lu8rpr` | Replace a row |
| `lu8mod` | Rank-one modification `A + beta v w'` |

All internal routines (`lu1fad`, `lu1gau`, `lu1mar`, `lu7for`, …) keep their
LUSOL names, and every function cites the reference routine it ports. Only
printing is left out: the port never prints, and the print-control parameters
`luparm[0]` and `luparm[1]` are ignored. The reference's Matlab interface is not
part of this port.

## Differences from LUSOL

The port follows LUSOL's arithmetic operation for operation, so on valid input
where the reference is well defined it returns bitwise the same factors and
statistics as the reference built with the same compiler. This was tested on
x86-64 (GCC and Clang with gfortran, `-O3`, no `-march`), where no fused
multiply-add is generated. The library is built with `-ffp-contract=off`
(GCC, Clang), so it never contracts `a*b + c` into a fused multiply-add; a
reference built with contraction (for example with `-march=native`, or on
arm64) can round differently. Contraction is off because LUSOL's code paths
depend on where the factors lie in storage: an expression contracted on one
path but not on another would make the result depend on the storage.
It differs where noted below. Each correction cites the reference source (`lusol.f90`,
`lusol7b.f`, `lusol8b.f` of LUSOL at commit `e35b66d`), says what goes wrong
there and what the port does instead, links the upstream report when there is
one, and has a regression test in `tests/test_lusol.cpp`.

### Interface

* The routines validate scalar arguments (dimensions, non-null pointers, mode
  values, `luparm[5]` in 0–3) and throw `std::invalid_argument` on a violation.
  Errors that LUSOL reports through `inform` are still reported through
  `inform`.
* `lu1fac` returns `inform = 11` (a code LUSOL does not use) when an entry
  `a[l]`, `l < nelem`, is NaN or Inf, before touching the entries.
* `lu1fac` and every update return `inform = 12` (a code LUSOL does not use)
  when the input is finite but a NaN or Inf arises in the factors: the
  elimination or the update overflowed (entries near the largest double).
  The factors are then unusable, as after `inform = 7`. LUSOL returns
  `inform = 0` or `1` there (`-1` to `2` from an update) with the Inf or NaN
  in `L` or `U`, which later solves and updates spread (a singular status
  can stem from an overflow, and an update can report success with a NaN in
  `U`). When one reaches the dense LU (`lu1DPP`, `lu1DCP`), `jdamax` returns
  a negative index and the reference indexes the dense matrix, and then
  `lu1ful` and `lu1fac` other arrays, outside their bounds; the port stops
  there instead. Example: `A = [M M; M -M]` with `M = 1e308` is
  nonsingular, but `U(1,1) = -M - M` overflows to `-Inf`. With partial
  pivoting the reference returns `inform = 1` (rank 2, one column flagged
  as dependent) with the `-Inf` in `U`; the port returns `inform = 12`.
  With symmetric pivoting (TSP), an overflowed entry left among the entries
  not yet eliminated can be what rejects every remaining diagonal; the port
  then returns 12 rather than 9 ("no diagonal pivot"). The factorization
  checks each new row of `U` and column of `L` once, in one pass after it is
  stored and before the elimination uses it, and the dense block once more
  after its LU; the updates check each row of `U` they
  change once after its elimination, and the new entries of `L` once at the
  end, outside the elimination loops. The arithmetic is unchanged: where no
  NaN or Inf arises, the results are bitwise the reference's. As a defence,
  `lu1fad` also stops if its pivot search finds no pivot while entries
  remain (the reference would then subscript with 0): 12 if a NaN or Inf is
  among them, else 8. No input is known to reach that path.
* Solves and products do not check for overflow, in the reference or in
  the port: with finite factors and a finite right-hand side, a solve can
  still overflow and return Inf or NaN with no status. Example: with
  `A = diag(1e-10, 1)` and `b = (1e300, 1e308)`, `solve` returns
  `x = (Inf, 1e308)` and `SolveInfo::residual` 0. This is a documented
  limitation: check the result where the data can come close to the
  overflow threshold.
* On the internal "fatal error" path of `lu7rnk`, the reference's f90 version
  stops the program; the port returns `inform = 1`, as the reference's f77
  version of the same routine does.
* `lu1fac` with TSP (`luparm[5] = 3`) and `m != n` throws
  `std::invalid_argument`. TSP is defined for symmetric matrices; on
  rectangular input `lusol.f90` can return `inform = 0` with factors that do
  not reproduce `A` or that hold an out-of-range row index. (Symmetry of a
  square matrix is the caller's responsibility, as in LUSOL.)

### Corrections

* **`lu8mod`: uninitialised variables** (`lusol8b.f`: `jrep` is read at
  `singlr = j1 .ne. jrep` but never assigned; `zero` is used for `diag` but
  never defined). The port sets `diag` to 0 and gives `jrep` the value that
  stands for no column (-1; 0 in LUSOL's 1-based numbering). Then the test
  always reports a singular diagonal, so `lu8mod` moves row `klast` to the
  last pivotal position and lets `lu7rnk` choose its pivot: one more cyclic permutation, with
  correct factors either way. `diag` is local to `lu8mod`, so the value of
  `zero` has no effect. Reported upstream:
  [#12](https://github.com/nwh/lusol/issues/12), [#13](https://github.com/nwh/lusol/issues/13).
* **`lu8mod`, `lu8adr`, `lu7bak`: `lu1rec` argument list** (`lusol8b.f:142`,
  `643`, `681`, `703` and `lusol7b.f:217` call `lu1rec` with the old
  nine-argument list, without `ilast`). The port passes `ilast`. Reported upstream: [#11](https://github.com/nwh/lusol/issues/11).
* **`lu1fac`: rows beyond the rank** (`lusol.f90:682`). After a
  rank-deficient factorization, rows in pivotal positions beyond the rank can keep
  a negative `lenr` (pivot rows of the dense phase, also counted in `lenU`) or a
  stale positive `lenr`, and `lrow` is set to `lenU` although the moved rows end
  at `lu`; `lu1rec` later attaches the stale entries in `a(lu+1:lrow)` to the
  next row moved to the end of the row file. The update routines then work on
  rows that should be empty and return wrong factors. The port empties those
  rows, removes them from `lenU`, and sets `lrow = lu`.
* **`lu1fac` with TRP or TCP: compaction of the factors** (`lusol.f90:616`,
  `ltopl = ll - lenL - lenU`). TRP and TCP keep workspace in the last `m` (TRP)
  or heap-length (TCP) entries of `a`, so the factors end at `lena2`, not
  `lena`, and `ltopl` (where the blocks still to be moved start) is too high
  by `lena - lena2`. With `lena` near `minlen` the compaction then overwrites
  blocks before moving them: `inform = 1` with a `U` that is not triangular
  and does not reproduce `A`. The port uses
  `ltopl = lm - lenL - lenU` (`lm = lena2 + 1`). Reported upstream:
  [#8](https://github.com/nwh/lusol/issues/8).
* **`lu8mod` on a rank-deficient `U`** (`lusol8b.f:592-602`). `lu8mod`
  raises `nrank` before calling `lu7elm` and lowers it again if `lu7elm`
  finds nothing, so `lu7elm` eliminates into the second position beyond the
  rank and never looks at the first one: the update is applied incompletely and `L*U`
  differs from the updated `A` by as much as the update itself. The port calls `lu7elm`
  with the current `nrank` and raises `nrank` when `lu7elm` reports a new
  pivot, as `lu8rpc` does. Reported upstream: [#9](https://github.com/nwh/lusol/issues/9); it is
  also the cause of [#7](https://github.com/nwh/lusol/issues/7) (rank lost when a row is deleted
  after dependent rows were added).
* **`lu8mod`: adding `w` to the rows of `U`** (`lusol8b.f:669`,
  `do 450 k = 1, kfirst`). `kfirst` is the pivotal position of the first
  nonzero of `w`; it can exceed `nrank`, and on a wide matrix (`m < n`) it can
  exceed `m`, so the loop reads `ip(k)` past the end of `ip` and adds `w` to
  rows that are not part of `U` (after `lu7elm`, `v` still holds the entries it
  eliminated). The port stops the loop at the last row of `U` (pivotal
  position `nrank-1`) when `kfirst` lies beyond it.
* **`lu8rpc`: column permutation on a tall matrix at full column rank**
  (`lusol.f90:6463`, `call lu7cyc( krep, klast, q )`). When `lu7elm` raises
  the rank to `n + 1` (`m > n`), `klast = n + 1` and the cyclic permutation of
  `q` reads and writes `q(n+1)`. The port cycles `q` only up to its last
  position, `n-1`.
* **`lu7bak`: markers after a compression** (`lusol7b.f:247-250`). When
  the row file is compressed in the middle of the backward sweep and the rows
  `iv` and `iw` are then swapped, the markers on the old row `iw` are cancelled
  through the bounds `lw1`, `lw2` computed before the compression. Markers
  survive in `indc` and the next sweep treats unrelated entries as matches.
  The port recomputes `lw1`, `lw2` from `locr` after a compression.
* **`lu7asv` and `lu7for`: fill-in past `lrow`** (`lusol7b.f:93-100`,
  `lusol.f90:5879` and `5905`). Both routines decide whether fill-in fits after
  a row by testing the next locations for a free slot (`indr = 0` in LUSOL,
  `-1` in the port). `lu1rec` leaves one such
  free slot for each empty row at the end of the row file, so a row followed
  only by free slots is not recognised as the last row: the fill-in is written
  past `lrow`, `lrow` is not raised, and the next row moved to the end of the
  file overwrites it. The port first lowers `lrow` past trailing free slots, so
  the row is recognised as the last one.
* **`lu8dlc` with `nrank = 0`** (`lusol8b.f:321`). With no rows in `U`,
  `lu8dlc` still calls `lu7for` and `lu7rnk`, which read `ip(0)` and set
  `nrank = -1`. The port returns `inform = 0` with `nrank = 0`.
* **`lu8rpc` and `lu8adc` with `nrank = 0`** (`lusol.f90:6430-6431`,
  `q(krep) = q(nrank)`; the same in `lusol_util.f`, which `lu8adc` calls).
  When `U` has no rows and the new column has no entry larger than `small`
  (a zero column, for example), `lu7elm` leaves `nrank = 0`, and `lu8rpc` goes
  on to swap `q(krep)` with `q(0)`, write `q(0)` and read `p(0)`. The port
  returns `inform = 0` (rank unchanged, as documented) with `U` still empty and
  `diag = vnorm = 0`.
* **`lu1fac` with TSP: no diagonal pivot** (`lusol.f90:1353`). When the
  sparse phase finds no acceptable diagonal pivot it exits normally, and
  `lu1fac` returns `inform = 0` or `1` with factors that do not reproduce `A`.
  `lusol.f90:384` documents `inform = 9` for this case, and the dense phase
  returns it. The port returns `inform = 9`.

### Other differences

* **Indexing.** The port is 0-based throughout, inside the routines as well
  as at the interface (see [The routines](#the-routines-lusolraw)); LUSOL is 1-based. The
  arithmetic is unchanged.
* **The compression limit is a 64-bit integer.** `lu1fad` (called by
  `lu1fac`; `lusol.f90:1532`, `int(Uspace*real(lfile))`) and `lu7for`
  (`lusol.f90:6020`, `int(Uspace*real(lenU))`) convert the product to an
  integer with `int()`, which in `lusol.f90` (built without
  `-fdefault-integer-8`) is a 32-bit integer. The port converts it to
  `Index` (64 bits). The two agree while the product is below 2^31; beyond
  that the Fortran conversion overflows, so the two can decide differently
  whether to compress the row or column file. (The single-precision
  `real()` is kept.)
* **`lu8rpc` and `lu8mod` call `lu6L` directly** where the reference calls
  `lu6sol` with mode 1 (`lusol.f90:6353`, `lusol8b.f:573`). `lu6sol` with
  mode 1 does nothing but call `lu6L`, so the result is the same; the port
  only skips the argument checks of its public `lu6sol`.

* **In the C++ interface** (`lusol::Factorization`; the routines are not
  affected):
  * Solves treat entries with `|x| <= Options::solve_zero_tolerance` as zero,
    default 0, so only exact zeros are skipped. LUSOL's solves use
    `parmlu[2]` (`small`, default `3.0e-13`) there, which is absolute: a
    right-hand side of size `1e-13` is then solved as zero. Set
    `solve_zero_tolerance = drop_tolerance` for LUSOL's behaviour; the result
    is then bitwise that of `lu6sol`. Factorizations and updates use
    `drop_tolerance` as LUSOL does.
  * `inform = 12` is reported as `FactorStatus::kNonFiniteFactors` and
    `UpdateStatus::kNonFiniteFactors`; the object then holds no factors and
    no pivot order (solves, views and updates throw `std::logic_error` until
    the next successful `factorize`). Scale the matrix so that its entries
    are far from the overflow threshold.
  * **`replace_column` on rank-deficient factors** (`lu8rpc`,
    `lusol.f90:6399-6463`). When the replaced column `jrep` is a pivot column
    and the new column has a significant part in the rows beyond the rank,
    `lu7elm` makes a new row of `U` whose only entry lies in column `jrep` and
    raises `nrank`; the cyclic permutation that follows pairs that row with
    another column, in which it has no entry. `U` is then no longer triangular
    in the pivot order: LUSOL continues with a rank that can be too high and
    with solves that are wrong while reporting no residual, and later updates
    can leave a row of `U` within the rank without entries. Example:
    `A = [1 0; 0 0]`, column 0 replaced by `(1, 1)`: LUSOL returns
    `inform = 1` (rank 2) for `[1 0; 1 0]`, and solving with `b = (1, 2)`
    gives `x = (1, 2)` with residual 0. The routines (`lusol::raw::lu8rpc`)
    are unchanged and reproduce this bitwise. The class checks the result
    when the rank before the update was below `min(rows, cols)`: every row
    of `U` within the rank must store its diagonal first, in its pivot
    column. If not, `replace_column` returns `UpdateStatus::kRefactorize`
    and the object holds no factors (as on `kNonFiniteFactors`): factorize
    the new matrix. At full rank this cannot occur (with rank `m <= n`,
    `lu7elm` is not called; with rank `n < m`, the new row ends in the pivot
    position of column `jrep` and the remaining row is eliminated and
    removed), and the check is skipped. A correction of `lu8rpc` itself is
    future work.
  * `FactorStatus::kOk` means the rank equals `min(rows, cols)` and no column
    within the rank is flagged. `lu1fac` returns `inform = 1` for every wide
    matrix (`m < n`), also at full row rank; the class reports that case as
    `kOk`.
  * An update that runs out of storage grows it and continues where `lu8rpc`
    and the other routines return `inform = 7` (factors lost). It gives
    bitwise the factors that the same update gives with ample storage.
    `UpdateStatus::kOutOfStorage` is reported only when
    `StorageOptions::max_length` is reached.
  * Options are validated (`std::invalid_argument`); LUSOL accepts any value.

## The routines (`lusol::raw`)

`#include <lusol/routines.hpp>`. Each function has the arguments of the LUSOL
routine of the same name, as exported by the reference's C interface
(`clusol.h`): integers are `lusol::Index` (`std::int64_t`, as in the reference
build), arrays are passed as pointers to their first element, and every index
is **0-based**: the row and column numbers in `indc`, `indr`, `p`, `q`, the
positions in `locc`, `locr`, `iploc`, `iqloc`, `ipinv`, `iqinv`, the index
arguments (`jrep`, `jdel`, `idel`, `irep`) and the index entries of `luparm`
(`luparm[11]` jsing, `luparm[18]` jumin, `luparm[24]` lrow, the last used
position of the row file). Where LUSOL uses 0 for "none" (no column, an
unmarked column, a free slot, an empty row file), the port uses -1. Counts
(lengths, rank, number of entries) are unchanged, so the last pivot is at
position `nrank-1`. Entry `k` of `luparm` and `parmlu` is LUSOL's entry `k+1`
(`luparm[5]` is LUSOL's `luparm(6)`); `include/lusol/routines.hpp` has a table of
the `luparm` entries that says which are indices and which are counts. As in
LUSOL, the caller provides arrays of the documented lengths, and the update
routines require `locc[j] = -1` for every column on entry (`lu1fac` and the
updates leave it so). The meaning of each parameter and return code is
summarized in `include/lusol/routines.hpp` and documented in full in the
reference source.

```cpp
#include <lusol/routines.hpp>

// a, indc, indr (length lena) hold the nelem entries (aij, i, j), 0-based;
// luparm/parmlu (30 each) hold the parameters (see examples/example.cpp).
lusol::Index inform = 0;
lusol::raw::lu1fac(m, n, nelem, lena, luparm, parmlu, a, indc, indr, p, q,
                   lenc, lenr, locc, locr, iploc, iqloc, ipinv, iqinv, w, inform);

// Solve A x = b: v holds b on entry, x is returned in w.
lusol::raw::lu6sol(5, m, n, v, x, lena, luparm, parmlu, a, indc, indr, p, q,
                   lenc, lenr, locc, locr, inform);
```

A complete program is in [`examples/example.cpp`](examples/example.cpp).

The signatures are meant to stay as they are; a later version may change
how the routines work inside (for speed), but not what they compute.

Some behaviour of LUSOL that the port keeps, and that callers should know
(details in `include/lusol/routines.hpp`):

* `parmlu[2]` (`small`) is an absolute drop tolerance. It is compared with
  each factor of a product, not with the product: `lu8mod` (and `lu8dlr`,
  `lu8rpr`) skips `beta*y[i]*w[j]`, `y = L\v`, when `|w[j]|` or `|y[i]|` is
  at most `small`, however large the product.
* `lu1fac` sets `w[j] <= 0` for the columns that appear dependent: those
  without a pivot and those whose diagonal is small (`Utol1`, `Utol2`). The
  latter keep their row in `U`; a pivot of the dense phase is stored even
  when it is 0.0.
* `lu8rpc` with `mode1 = 0` does not remove the old column from `U`, so `U`
  must hold no entry in column `jrep`. A zero column of `A` does not ensure
  that (see the previous point; after updates `U` can also hold the rounding
  error of a column of `A` that became zero). If in doubt, use `mode1 = 1`.

## Building

Requires CMake 3.20 or later and a C++20 compiler.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build
cmake --install build --prefix /your/prefix   # optional
```

Use it from CMake either way:

```cmake
# as a subdirectory
add_subdirectory(lusol-cpp)
target_link_libraries(app PRIVATE lusol::lusol)

# or after installing
find_package(lusol REQUIRED)
target_link_libraries(app PRIVATE lusol::lusol)
```

Options: `LUSOL_BUILD_TESTS`, `LUSOL_BUILD_EXAMPLES`, `LUSOL_INSTALL` (all on
when lusol-cpp is the top-level project, off otherwise).

## Status

**Stages 1 (a faithful port), 2 (0-based indexing throughout) and 3 (the
C++ interface) are complete.**

* The class's tests (`tests/test_factorization.cpp`) compare it with the
  routines it calls: its factorizations, solves, products and updates give
  bitwise the results of the routines on the same input, and long random
  sequences of updates started from the least storage `lu1fac` accepts, with
  the storage grown as needed, give bitwise the factors of the same
  sequences with ample storage, at each of the eight places where an update
  can run out of storage.

* Every routine listed above was compared with the reference Fortran (LUSOL
  `e35b66d`, built with gfortran) operation by operation: factorizations with
  all four pivoting options on square, tall, wide, rank-deficient, zero, badly
  scaled, dense and storage-starved matrices; solves and products in every
  mode; and long sequences of mixed updates. Against the reference with the
  corrections listed under [Differences from LUSOL](#differences-from-lusol)
  applied, the port's factors, solves, statistics and return codes were
  bitwise identical on all 2.9 million operations of six runs (three seeds,
  two problem scales; 1447 or about 2820 cases per run). A factorization
  that runs out of storage is compared as such and then, unless the case is
  about storage, repeated with more room, so that the case's solves and
  updates run on complete factors. Against the unmodified
  reference they were identical on every operation compared, that is, on
  every operation before a case first reaches one of those defects.
* Where `L*U` differs from `A` by more than `1e-8` relative to `A` (in both
  implementations alike), every instance is accounted for by a part of the
  error that was measured or bounded along the sequence: entries at most
  `parmlu[2]` dropped, products dropped by the `lu8mod` family with a factor
  at most `parmlu[2]`, rows of `U` deleted as negligible, rounding on badly
  scaled sequences (bounded by `1e3 * eps * max(m, n)` times the size of `A`
  and `U`, summed over the steps), or `lu8rpc` called with `mode1 = 0` while
  `U` held entries in column `jrep`.
* The repository's tests pass, also under AddressSanitizer and
  UndefinedBehaviorSanitizer, and the comparison runs are clean under both.
  `tests/test_nonfinite.cpp` covers matrices whose elimination overflows:
  the inputs on which the reference returns a singular or successful status
  with Inf or NaN in the factors or indexes outside its arrays, and a seeded
  randomized test of factorizations and updates with entries near the
  overflow threshold (`lusol_nonfinite_tests random <seed>...` runs it
  longer).
* Speed: see [Performance](#performance).

## Performance

Timings against the reference Fortran LUSOL (`e35b66d`, with the corrections
listed under [Differences from LUSOL](#differences-from-lusol) applied to it),
for the routines (`lusol::raw`) as of 0.3.0. The comparison harness is
not part of this repository; it was run outside it. For what changed since,
see the [release notes](#release-notes).

Setup: AMD Ryzen 7 5800X3D, Linux, GCC 16.2.1 and Clang 22.1.8 for the C++,
GFortran 16.2.1 for the reference; Release, `-O3 -DNDEBUG` (Fortran `-O3`),
no `-march`, `-ffp-contract=off` on both sides; one thread, the machine
otherwise idle. Matrices: 19, each factorized with threshold partial and
threshold rook pivoting (38 cases): 9 from the SuiteSparse Matrix Collection
(`gre_1107`, `jpwh_991`, `sherman4`, `epb1`, `memplus`, `poli_large`,
`onetone1`, `bcircuit`, `epb3`), 9 generated sparse bases of the kind that
arise in linear programming (three each of order 1000, 10000 and 50000) and
one generated matrix with heavy fill (order 10000). Each case times the
factorization, 40 solves (20 with `A`, 20 with `A'`) and 100 column
replacements, each followed by a solve. The port and the reference run in the
same process on the same input, interleaved; every time is the minimum of 7
repetitions. The cases are grouped by kind of matrix, order and pivoting (14
groups); the table gives the geometric mean over the groups of the median
over a group of (port time / reference time), so below 1 means the port is
faster. Every run first checks that the port's factors, every solve and the
state after the updates are bitwise equal to the reference's, and that the
backward errors are at most `1e-6`.

| port time / reference time | factorize | solve | update |
|----------------------------|----------:|------:|-------:|
| GCC                        |     0.967 | 0.994 |  0.992 |
| Clang                      |     0.994 | 1.001 |  0.984 |

Over the 14 groups the medians lie between 0.92 and 1.05 for factorization,
0.96 and 1.04 for solves, and 0.91 and 1.06 for updates. The weak spot is
updates on the LP-type bases of order 10000: the port is 4 to 6 % slower than
the reference there (group medians 1.057 and 1.052 with GCC, 1.062 and 1.041
with Clang). Updates on the other groups are between 0.91 and 1.02 of the
reference, with both compilers. The solves on the LP bases of order 10000 with
GCC are 2 to 4 % slower (1.018 and 1.044) and, with Clang, the solves on the
real matrices of order 10000 are 2 to 3 % slower (1.025 and 1.031); the other
solve groups are within 3 % of the reference or faster. Factorizations are
slower than the reference only with Clang, by up to 5 %: the largest are the
heavy-fill matrix with rook pivoting (1.046) and the LP bases of order 50000
(1.028 and 1.035). All timings are from one machine and one run of each case;
they say little about other machines or compilers. Repeated builds of the same
code vary by several percent on this machine (a comparison of two builds of
identical code gave 0.97 to 0.99 for updates and 0.90 to 0.95 for solves at
order 10000), so differences of a few percent are not significant.

Cost of the checks for NaN and Inf in the factors (this version against the
one before them). User-space instruction counts (Clang builds, counted per
routine; three LP bases of order 50000, the heavy-fill matrix, `memplus` and
an LP basis of order 10000, each with threshold partial and rook pivoting, 12
runs): the solve routine executes exactly the same instructions as before
(ratio 1.0000 in all 12 runs), the update routine within 0.9995 to 1.0004,
and the factorization routine 1.0005 to 1.0013 on LP bases of order 50000,
1.0005 and 1.0000 on the heavy-fill matrix, 1.004 and 1.002 on an LP basis
of order 10000, and 1.024 and 1.004 on `memplus`. The factorization checks
each new row of `U` and column of `L` in a separate pass after storing it;
the pass costs about 30 instructions for a row or column of a few entries,
so it shows where a pivot step is cheap: about 5,800 instructions per pivot
on `memplus` and 3,500 on the LP basis of order 10000. On `memplus` the passes
account for about half of the difference; the rest, like the smaller
differences elsewhere, comes from code generation: the factorization's main
routine is one large function, and Clang allocates its registers differently
after any edit (adding a single branch that is never taken to the version
before these checks changed its instruction count by up to 0.4 %).
Wall clock, factorization only (one run at a time on an otherwise idle
machine, minimum of 7 repetitions; each version built as three copies under
different file names and environment sizes, because the same binary runs up
to about 10 % differently depending on where the operating system and linker
place it, and the ratios averaged over the three placements; three LP bases
of order 50000, the heavy-fill matrix and `memplus`, each with both pivoting
rules, 10 cases): with Clang the geometric mean of this version / the version before
is 1.016 (cases 0.944 to 1.063), with GCC 0.999 (cases
0.987 to 1.023). An earlier measurement of all routines on 38 cases,
with a previous revision of these checks (the solve and update routines were
the same as now), gave with GCC 1.002 (solve) and 1.001 (update) and with
Clang 1.018 (solve) and 1.004 (update); the solve routines are not changed
by these checks, so the Clang solve difference cannot come from work done;
code placement is the likely cause.

The Clang factorization cases above 1.05 are three LP bases of order 50000
with threshold partial pivoting. Both versions execute the same instructions
there (within 0.2 %), the same branches, branch mispredictions and
data-cache misses, and about 80 % of the time of the elimination routine goes
to one 44-byte loop (the search for slack columns) whose instructions are
identical in the two versions; only the instruction-cache and micro-op-cache
misses in that loop differ. Aligning all loops to 32 or to 64 bytes brings
these three cases to 1.000 to 1.008: of the six binaries timed (two
versions, three alignments) only the unaligned version after is slow, so
the excess comes from where the linker placed that loop, not from the checks. (This
is about 0.3.0; since 0.3.2 that search does much less work.) The case below 1
(heavy-fill matrix, rook pivoting, 0.94 here and 0.97 with aligned loops) is
a real, if accidental, difference in generated code: in the column-maximum
search of the dense-stage pivoting routine the version before keeps the loop
bound in memory and the version after in a register, which removes one load
per iteration.

The class `lusol::Factorization` adds checks of its own (sizes, finiteness
of the input, overlap of vectors). Against the routines it calls, in the same
process on the same inputs, the ratio class time / routine time was measured
with GCC on the 12 cases of LP bases of order 1000 and 10000 (two pivoting
rules, three matrices each), not on all 38: every time is the minimum of 27
repetitions (3 rounds of 9). The geometric mean over the 12 cases is 1.011 for
factorization (range 0.993 to 1.032), 1.016 for solves (0.976 to 1.043) and
1.037 for updates (1.014 to 1.067). The update overhead is 1.055 at order 1000
and 1.020 at order 10000 (geometric means over 6 cases each). The solutions of
the class and of the routines were identical in every case.

Accuracy: the largest backward error over the checked solves was below
`1e-10` in 35 of the 38 cases. The others are `epb1` (9.7e-09 after the
factorization and 8.7e-09 after the updates with threshold partial pivoting;
4.7e-11 and 4.5e-10 with rook pivoting) and `epb3` with threshold partial
pivoting: 7.8e-07 after the factorization and 7.1e-07 after the updates
(3.6e-11 and 6.2e-11 with rook pivoting). The reference gives the same
factors and solves bit for bit, so these come from the matrices and the
pivoting rule, not from the port.

## Release notes

### 0.3.2

Less work in three places. The interface is unchanged, and factors,
permutations, statuses and statistics are bitwise as in 0.3.1.

* **Factorization**: the search for slack columns in the triangular part of
  the basis resumes after the last one it found, instead of starting each time
  at the first column with one entry. This matters for large bases with many
  slack columns. On three generated bases of the linear programming kind of
  order 50000 with threshold partial pivoting, a factorization runs 15 to 16 %
  of the user-space instructions of 0.3.1 with Clang (20 to 22 % with GCC) and
  took about 0.43 of the time with Clang; with rook pivoting it runs 80 to
  85 % of the instructions, and at order 10000 with threshold partial
  pivoting 35 to 37 % (Clang). Where there are few slack columns, or they
  come first, nothing is gained.
* **`Factorization`**: when a new factorization needs more storage, the old
  contents are no longer copied into it, and the number of entries of `U`
  after a factorization is taken from the factorization's own count instead of
  being summed over the rows. Both save well under 1 %.

### 0.3.1

Faster factorizations of small matrices on new objects. The interface is
unchanged, and factors, statuses and statistics are bitwise as in 0.3.0.

* **Storage**: new storage for `L` and `U` is no longer cleared (three arrays
  of at least 10000 entries). As in LUSOL, an entry has no value until it is
  written. In builds with asserts on, new storage is filled with NaN and with
  indices far out of range, so that a read of an unwritten entry shows.
* A storage length too large to be allocated at all now throws
  `std::bad_alloc` (or a class derived from it), not `std::length_error`.

### 0.3.0

NaN and Inf that arise inside a factorization or an update from finite data
(overflow near the largest double), and `replace_column` on rank-deficient
factors.

* **New enumerators** (appended; the values of the existing ones are
  unchanged): `FactorStatus::kNonFiniteFactors`,
  `UpdateStatus::kNonFiniteFactors` and `UpdateStatus::kRefactorize`. Code
  that switches over these enums without a default and builds with
  `-Werror=switch` (or treats `-Wswitch` as an error) must add the cases.
  After each of them the object holds no factors (as after `kOutOfStorage`):
  factorize again, scaled if the entries are near the overflow threshold for
  the first two.
* **The routines** (`lusol::raw`): `lu1fac` and every update return
  `inform = 12` (a code LUSOL does not use) when the data is finite but a
  NaN or Inf arises in `L` or `U`. Before, they returned what LUSOL
  returns there (`0` or `1`, `-1` to `2` from an update) with the NaN or Inf
  in the factors, and when one reached the dense LU they indexed outside
  their arrays. With symmetric pivoting `lu1fac` returns 12 rather
  than 9 when an overflowed value is left among the entries not yet
  eliminated. Where no NaN or Inf arises, factors, statuses and statistics
  are bitwise as before (and as the reference's).
* **Accessors**: `u_row(k)` and `pivot(k)` for a row of `U` within the rank
  that holds no entries return diagonal 0, empty spans and
  `column = column_order()[k]` (before: a span of about 2^64 elements). Only
  the reference's `lu8rpc` on rank-deficient factors leaves such rows; with
  `kRefactorize` the class no longer reaches them.
* **Deliberate divergences from the reference** (see
  [Differences from LUSOL](#differences-from-lusol)): `inform = 12` where the
  reference continues with a NaN or Inf in the factors or indexes outside
  its arrays; `replace_column` returns `kRefactorize` where the reference's
  `lu8rpc` leaves `U` not triangular in the pivot order (the routine
  `lusol::raw::lu8rpc` itself is unchanged and reproduces the reference).
* Solves and products still do not report overflow (a documented
  limitation, see [Interface](#interface)).

## License

Like LUSOL, lusol-cpp is available under the MIT license or the BSD license, at
your option (`SPDX-License-Identifier: MIT OR BSD-3-Clause`). See
[LICENSE](LICENSE), which reproduces LUSOL's license file verbatim.

## Credits

LUSOL: Michael Saunders (Systems Optimization Laboratory, Stanford University),
with the contributions recorded in the reference source, among them Philip
Gill, Walter Murray and Margaret Wright (co-authors of the paper above),
Michael O'Sullivan (threshold complete pivoting) and Ding Ma (rook pivoting
efficiency). Standalone distribution and Matlab interface: Nick Henderson.
C++ port: Grant Hecht.
