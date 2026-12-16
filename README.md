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
multiply-add is generated; where the compilers contract `a*b + c` into an FMA
(for example with `-march=native`, or on arm64) the two can round differently.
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
  `a[l]`, `l < nelem`, is NaN or Inf, before touching the entries. This
  checks the input only: finite entries whose elimination overflows are not
  detected, and `lu1fac` can then return `inform = 0` or `1` with Inf or NaN
  in the factors (`parmlu[11]`, `Umax`, is then Inf).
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
  as at the interface (see [Interface](#interface-1)); LUSOL is 1-based. The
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

## Interface

**The current interface is temporary and will change.** It mirrors LUSOL's
routine-level C interface so the port can be checked against the reference
bit for bit. A later version will use a conventional C++ interface (named
settings and statistics, an object that owns and grows its storage, status
enums) in place of the arrays and `luparm`/`parmlu` below.

`#include <lusol/lusol.hpp>`. Each function has the arguments of the LUSOL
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
(`luparm[5]` is LUSOL's `luparm(6)`); `include/lusol/lusol.hpp` has a table of
the `luparm` entries that says which are indices and which are counts. As in
LUSOL, the caller provides arrays of the documented lengths, and the update
routines require `locc[j] = -1` for every column on entry (`lu1fac` and the
updates leave it so). The meaning of each parameter and return code is
summarized in `include/lusol/lusol.hpp` and documented in full in the
reference source.

```cpp
#include <lusol/lusol.hpp>

// a, indc, indr (length lena) hold the nelem entries (aij, i, j), 0-based;
// luparm/parmlu (30 each) hold the parameters (see examples/example.cpp).
lusol::Index inform = 0;
lusol::lu1fac(m, n, nelem, lena, luparm, parmlu, a, indc, indr, p, q,
              lenc, lenr, locc, locr, iploc, iqloc, ipinv, iqinv, w, inform);

// Solve A x = b: v holds b on entry, x is returned in w.
lusol::lu6sol(5, m, n, v, x, lena, luparm, parmlu, a, indc, indr, p, q,
              lenc, lenr, locc, locr, inform);
```

A complete program is in [`examples/example.cpp`](examples/example.cpp).

Some behaviour of LUSOL that the port keeps, and that callers should know
(details in `include/lusol/lusol.hpp`):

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

**Stages 1 (a faithful port) and 2 (0-based indexing throughout) are
complete; the interface is still temporary (see [Interface](#interface-1)).**

* Every routine listed above was compared with the reference Fortran (LUSOL
  `e35b66d`, built with gfortran) operation by operation: factorizations with
  all four pivoting options on square, tall, wide, rank-deficient, zero, badly
  scaled, dense and storage-starved matrices; solves and products in every
  mode; and long sequences of mixed updates. Against the reference with the
  corrections listed under [Differences from LUSOL](#differences-from-lusol)
  applied, the port's factors, solves, statistics and return codes were
  bitwise identical on all 2.4 million operations of six runs (three seeds,
  two problem scales; 1402 or 2774 cases per run). Against the unmodified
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
* Speed, measured against the reference on LP-basis-like square matrices
  (factorization with TPP and TRP, solves with `A` and `A'`, and 100 column
  replacements with a solve after each), x86-64, `-O3` without `-march`,
  minimum of 9 repetitions, three matrices per size. Median time of the port
  divided by the time of the reference:

  | m | compiler | factor TPP / TRP | solve TPP / TRP | update TPP / TRP |
  |---|---|---|---|---|
  | 10000 | clang++ 22 | 0.97 / 0.94 | 0.93 / 0.90 | 0.96 / 0.98 |
  | 50000 | clang++ 22 | 0.99 / 0.98 | 0.94 / 0.95 | 0.96 / 0.97 |
  | 10000 | g++ 16 | 0.96 / 1.01 | 1.04 / 1.00 | 1.01 / 0.98 |
  | 50000 | g++ 16 | 1.00 / 1.03 | 0.99 / 1.01 | 1.00 / 0.99 |

  The reference was built with gfortran 16 in both cases. Smaller matrices
  (m = 1000) are left out: on them the unmodified reference runs into defects
  that the port corrects (the update sequences diverge, and one run stops in
  `lu7rnk`), so the two do not do the same work. These figures were taken
  before the last two corrections (`lu8rpc` at rank 0, and `lu1ful`'s
  pointers no longer declared non-overlapping); the first adds one test per
  call to `lu8rpc`, the second touches the copy and packing loops of the dense
  phase, not its elimination kernels. They were not re-timed.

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
