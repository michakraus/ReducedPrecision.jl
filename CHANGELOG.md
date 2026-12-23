# Changelog

All notable changes to ReducedPrecision.jl are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project adheres to
[Semantic Versioning](https://semver.org/spec/v2.0.0.html).

Categories: **Added**; **Changed**; **Removed**; **Bug fixes** = code defects; **Findings** =
results the experiments establish, where a change moved or superseded one; **Documentation**;
**Tests**; **Repository hygiene**.

## [Unreleased] — targeting 0.3.0

Update to GeometricIntegrators 0.18.4, GeometricIntegratorsBase 0.6.4, RungeKutta 0.6.1 and
SimpleSolvers 0.13.2 (CompactBasisFunctions 0.3.1 and QuadratureRules 0.2.1 indirect;
GenericLinearAlgebra, FastTransforms, FFTW, DSP and MKL leave the dependency graph with them).
**No source change was needed**, but the energy-error floors move, so the figures the documentation
quotes are re-measured under **Findings** below, on these versions. The floor raise under
**Changed** excludes all four, and the figures are not re-measured at the new floors
(`KNOWN_ISSUES.md` K9).

### Changed
- **GeometricSolutions 0.7 is admitted**: the bound `GeometricSolutions` `0.6.6` → `0.6.6, 0.7`.
  The one breaking change of GeometricSolutions 0.7 is a fifth type parameter of
  `EnsembleSolution`. This package does not use `EnsembleSolution` and does not re-export
  GeometricSolutions, so the change does not reach its source, its tests, its scripts or its users.
  The test and docs environments set no bound on GeometricSolutions, GeometricIntegrators,
  GeometricIntegratorsBase or GeometricProblems, and need no change. The figures are not
  re-measured on 0.7.
- **The labels `Symplectic Euler A` and `Symplectic Euler B` name the other method.** The floors
  rise to GeometricIntegrators 0.19 and GeometricIntegratorsBase 0.7, which follow the letters of
  Leimkuhler and Reich, *Simulating Hamiltonian Dynamics* (2004): A evaluates the Hamiltonian at
  `(q_{n+1}, p_n)` and B at `(q_n, p_{n+1})`. `SymplecticEulerA()` and `SymplecticEulerB()` keep
  their names and exchange their meaning, and the labels in `src/methods.jl` follow the names. The
  study runs both, so the set of results is the same; a run stored under one label before this
  change belongs under the other. The documentation quotes the two as one class, "symplectic Euler
  A/B", and no figure in it depends on which is which. The figures are not re-measured.
- **The output directory of an experiment script is a keyword.** Each of the twelve scripts puts
  its study in `run_experiment(; plotdir)`, whose default is `plots/` as before, in place of a
  `const plotdir` derived from `@__DIR__`. A caller can now send the figures elsewhere, a talk's
  figure directory or a scratch directory, without a copy of the script:
  `include("scripts/pendulum.jl"); run_experiment(; plotdir = dir)`. The script calls the function
  only when it is the program, so `julia scripts/<name>.jl` writes the same files as before and an
  `include` runs nothing. `scripts/run_all.jl` calls `run_experiment()` in each script's module.
- **The floors rise** to GeometricBase 0.15.0, which declares its stubs public, and with it to
  GeometricEquations 0.21.5, GeometricIntegrators 0.19, GeometricIntegratorsBase 0.7,
  GeometricProblems 0.10, GeometricSolutions 0.6.6, RungeKutta 0.6.4, SimpleSolvers 0.14.1 and
  Julia 1.12. The Julia floor is 1.12, not the 1.11 that GeometricBase 0.15 requires, because on
  Julia 1.11 LLVM 16 on x86_64 aborts on the vectorised Float32-to-BFloat16 conversion
  (`Cannot select … v16bf16 = X86ISD::VFPROUND`). The one breaking change of GeometricProblems
  0.10 is in `LinearWave`, which this package does not use, so no source, test or script changes
  for it.
- **CI coverage and cache**: CI uploads coverage from the `Julia 1 - ubuntu-latest` job instead of
  `Julia min`, and a test job saves the Julia cache only when it succeeds.
- **Dependency bounds**: `GeometricIntegrators` `0.17` → `0.18`, `GeometricIntegratorsBase` `0.5.1`
  → `0.6.3`, `RungeKutta` `0.5` → `0.6`, `SimpleSolvers` `0.10` → `0.12.1, 0.13`. The floor raise
  above replaces each of these four bounds.

  The `SimpleSolvers` entry was a *range* rather than `0.13`, matching what GeometricIntegrators and
  GeometricIntegratorsBase declare: SimpleSolvers 0.13.1 raises its own Julia floor to 1.11, so on
  the 1.10 LTS the resolver has to fall back to 0.12.2. Pinning `0.13` alone would have made this
  package uninstallable on the LTS, while the floor was Julia 1.10.
- **Five lower bounds are raised.** On Julia 1.10, with each other entry as written, four old
  floors do not resolve, and two admit a version on which the suite fails:

  | entry | was | is | why the old floor fails |
  |:--|:--|:--|:--|
  | `BFloat16s` | `0.5` | `0.5.1` | 0.5.0 has no `BFloat16(::BigFloat)`, and `RungeKutta` builds every tableau in `BigFloat`, so every `BFloat16` integration throws a `MethodError` |
  | `GeometricBase` | `0.14` | `0.14.8` | `RungeKutta` 0.6 needs `GeometricBase` 0.14.8 or later |
  | `GeometricIntegrators` | `0.18` | `0.18.2` | 0.18.0 needs `SimpleSolvers` 0.10 and 0.18.1 needs 0.11.0, neither of which this package admits |
  | `GeometricSolutions` | `0.6.4` | `0.6.5` | no `GeometricProblems` 0.8–0.9 admits 0.6.4 |
  | `NaNMath` | `1` | `1.1.4` | see below |

  All eleven floors together resolved on 1.10.12, while the floor was Julia 1.10. Nothing any user
  installs changes: the resolver never chose these versions, because it could not. The advisory
  `Downgrade` job in `CI.yml`, new with this change, runs the suite at the `[compat]` floors on the
  lowest Julia. The floor raise above replaces the `GeometricBase`, `GeometricIntegrators` and
  `GeometricSolutions` rows, and the `fma` fix under **Bug fixes** replaces the `BFloat16s` row;
  the `NaNMath` row stands.

  `NaNMath` 1.1.2 is the lowest version that resolves, because `SymbolicUtils` 4, which
  `Symbolics` 7 needs (through `GeometricProblems` and `EulerLagrange`), admits nothing older. But
  the BFloat16 shims fail on it, and on 1.1.3: the `Downgrade` job's first run failed
  `test/bfloat16_compat.jl`. Measured on Julia 1.10.12 with the shims alone, against each
  `BFloat16s` and `NaNMath` pair:

  | `NaNMath` | `NaNMath.acosh(2.0f0)` | `NaNMath.pow(BFloat16(-2), BFloat16(0.5))` |
  |:--|:--|:--|
  | 1.1.2 | `NaN` | `StackOverflowError` |
  | 1.1.3 | correct | `StackOverflowError` |
  | 1.1.4 | correct | `NaN`, as tested |

  1.1.2 and 1.1.3 define `pow(x::T, y::T) = pow(float(x), float(y))`, which calls itself when
  `float(x) === x`, as it is for `BFloat16`. `BFloat16s` 0.5.0 and 0.6.2 give the same results
  there. The `BFloat16s` floor shows only once a tableau is built: on Julia 1.10.12 with every other
  entry at its floor, a `BFloat16` Explicit Euler run of the harmonic oscillator throws
  `MethodError: no method matching BFloat16(::BigFloat)` at 0.5.0 and succeeds at 0.5.1 and 0.6.0.
  Raising `RungeKutta` or any other dependency instead does not clear it.
- **`SymplecticEulerA`, `SymplecticEulerB` and the Lotka–Volterra `ImplicitMidpoint` now name
  GeometricIntegratorsBase's methods unambiguously.** GeometricIntegrators 0.18.0 renamed its own
  four Runge–Kutta types to `SymplecticEulerARK`, `SymplecticEulerBRK`, `ImplicitMidpointRK` and
  `CrankNicolsonRK` precisely because both packages exported the unsuffixed names, and
  GeometricIntegrators reexports GeometricIntegratorsBase. The three bare names in `src/methods.jl`
  are unchanged and now resolve to one binding each.
- **The whole stack again precompiles on Julia 1.13.** RungeKutta 0.5.23 pulled in
  GenericLinearAlgebra 0.4.0, whose `LinearAlgebra.eigencopy_oftype` method for `UpperHessenberg`
  overwrites the one Julia 1.13 added to LinearAlgebra itself — a hard error during precompilation.
  RungeKutta 0.6 drops that dependency, having moved its quadrature to QuadratureRules. This is also
  why the pre-bump numbers below could not be re-measured on this machine for an A/B: the old
  dependency set does not load on the Julia available here.

### Findings
- **The half-precision and `Float64` energy-error floors move; the truncation-limited ones do not.**
  Mean relative energy error over the second half of the `Δt = 0.1`, `t ≤ 1000` run, before → after:

  | method / problem | BFloat16 | Float16 | Float32 | Float64 |
  |:--|:--|:--|:--|:--|
  | implicit midpoint, harmonic oscillator | `1.1e-2` → **`5.9e-2`** | `8.9e-3` → **`7.9e-3`** | `2.1e-6` → `2.1e-6` | `5.4e-15` → **`1.3e-14`** |
  | implicit midpoint, pendulum | `2.5e-1` → **`3.6e-1`** | `3.7e-2` → `3.7e-2` | `6.2e-4` → `6.3e-4` | `6.2e-4` → `6.2e-4` |
  | `SPRK Gauss(2)`, pendulum | — | — | `2.2e-5` → **`1.9e-5`** | `2.7e-7` → `2.7e-7` |

  The largest movement is a factor 5.4, on the coarsest format. The two figures that do *not* move at
  all are the pendulum's implicit-midpoint `Float32`/`Float64` pair and that rule's `Float64` value —
  exactly the ones the study identifies as truncation- rather than round-off-limited. `Float32`
  values move in the second significant digit at most. So the bump does not disturb any conclusion;
  it shifts the numbers that were always a property of the arithmetic.

  **The cause is the nonlinear solve, not the tableaux.** `Gauss(1)`'s coefficients are ½, 1, ½,
  exact in binary, so RungeKutta 0.6's more accurate quadrature cannot move them. What moved is
  SimpleSolvers: 0.13 makes `LapackLU` the default linear solver, and its `getrf` pivot order differs
  from the old scalar `LU`; 0.11 and 0.12 changed when a solve stops, through the
  `f_stall_window = 50` criterion GeometricIntegratorsBase 0.6 sets and the `all(isfinite, …)`
  direction test that replaces the bare `isnan` one.

  Re-measured with `scripts/experiments/findings_energy_floor.jl` (added, see below). The "before"
  column is the figure the documentation carried, not a re-run: the pre-bump dependency set does not
  load on this machine's Julia, so this is not an A/B of one variable.
- **The failure set is unchanged.** All 12 experiment scripts complete, and precision purity passes
  for every successful run. The per-run failures are the documented ones and only those: the
  degenerate-Lagrangian half precisions on the two Lotka–Volterra problems (`Implicit Midpoint`,
  `VPRK Gauss(1)`, `PMVI Midpoint` and `CMDVI`), plus `Implicit Euler` at `Float16` on the coarse-step
  pendulum, still the only failure among the four Hamiltonian problems.

### Added
- **`scripts/experiments/findings_energy_floor.jl`**, which reproduces the energy-error floors
  quoted in `docs/src/findings.md` — implicit midpoint and the two fourth-order Gauss(2) variants, on
  the harmonic oscillator and the pendulum, at all four precisions, as the mean relative energy
  error over the second half of the `Δt = 0.1`, `t ≤ 1000` run. It exists so that the next
  dependency bump can tell a moved figure from a stale one in one command rather than by re-running
  the full sweep and reading figures.

### Bug fixes
- **The package no longer overwrites the `fma` of BFloat16s 0.6.3.** BFloat16s 0.6.3 defines
  `fma(::BFloat16, ::BFloat16, ::BFloat16)` itself, so the package's own method in
  `src/bfloat16_compat.jl` overwrote it, and precompilation stopped with `Method overwriting is
  not permitted during Module precompilation`. The resolver picks 0.6.3 wherever it is available,
  so the package did not load at all: the Documentation job and the CI jobs on Julia `pre` and
  `nightly` failed on it. The package's method is removed, and the `BFloat16s` floor rises from
  `0.5.1` to `0.6.3`, the first release with `fma`. A test checks that `fma` on `BFloat16` comes
  from BFloat16s. The package precompiles with this on Julia 1.13.3 and on 1.14.0-alpha2.
  Where BFloat16s uses LLVM's `bf16` arithmetic, its `fma` is a fused `bf16`
  operation rather than the `Float32` round trip of the removed method, so a result can differ by
  one `BFloat16` unit in the last place; the quoted figures were not re-measured for this.
- **The package no longer overwrites `BFloat16(::Integer)` of BFloat16s.** Where LLVM has no
  `bf16` arithmetic, for example aarch64 below LLVM 19 and so Julia 1.12 on Apple silicon, BFloat16s
  defines `BFloat16(x::Integer)` itself, and the package's method for `Integer` overwrote it:
  precompilation stopped with `Method overwriting is not permitted during Module precompilation`.
  The package's method now takes `BigInt` alone, the one integer type of `Base` that the LLVM path
  of BFloat16s does not construct from, so it adds a method on both paths and overwrites none.
- **`scripts/harmonic_oscillator.jl` and `scripts/pendulum.jl` run again.** GeometricEquations
  0.21.9 and GeometricSolutions 0.7.3 count the steps of a floating-point time grid in `Float64`
  from the `T`-typed endpoints and step, where GeometricSolutions 0.7.0 built the grid as the
  range `tbegin:Δt:tend`. At `Δt = 0.1` and `t ≤ 1000` the Float16 grid now has 10 002 steps of
  `Float16(0.1)` and the BFloat16 grid 9 990, while the Float64 reference keeps 10 000. The Float16
  runs were then longer than their reference, and `solution_error` stopped with `solution and
  reference have different lengths`; the two Figures jobs and the Documenter job failed on it. Each
  script now computes its reference over the longest grid of the sweep, at the same Float64 `Δt`,
  and `solution_error` compares each run with the leading part of it, as before. The two
  scripts run with GeometricSolutions 0.7.4 and GeometricEquations 0.21.9. Their figures are not
  re-measured: the half-precision panels now end after 10 002 and 9 990 steps.

### Documentation
- **The Documentation workflow generates the figures.** The docs link the figures that the
  experiment scripts write to `plots/`, and the shared workflow never ran the scripts, so every
  build failed on 84 missing images. `Documenter.yml` is now this repository's own: one job per
  script in `scripts/` (twelve) runs it and uploads its figures, and one `documenter` job
  collects them into `plots/`, builds the site, and deploys it only when every script job
  succeeded. The figures change with the solver packages, so they are not committed.
  `docs/make.jl` stops with an error that names each missing figure and its page, or a missing
  `plots/` directory, before `makedocs` runs; it only warned before. Locally, each script took
  one to two minutes and the docs build a few seconds.
- The re-measured floors are carried into `docs/src/findings.md`, `docs/src/index.md`,
  `docs/src/harmonic_oscillator.md` and `docs/src/pendulum.md`. The findings table now says which of
  its entries are expected to move with a dependency release and which are not, and names the script
  that reproduces it.
- **`Implicit Euler` at `Float16` on the coarse pendulum now fails with a different message.**
  `docs/src/pendulum.md` said it "throws a `NaN` in the Newton direction"; it throws
  `NonlinearSolverException`, *"non-finite direction₁ vector"*. SimpleSolvers 0.11 widened that guard
  from `isnan` to `all(isfinite, …)`, so an overflowed direction is now caught as well as a NaN one.
  Same failure, at the same place, reported more precisely.

### Tests
- **`capped_final_time(BFloat16, 1000.0, 0.1)` is 16.375 on Julia 1.14 and 16.25 before**, and
  the test now expects each. The function mirrors the `Base` float range `0:Δt:t`, whose length
  comes from `fld`; for `BFloat16` that is Base's generic `AbstractFloat` `div`. Before 1.14 it
  rounds `(x - rem(x, y)) / y` twice in `BFloat16`, so `fld(16.375, 0.1)` is 164, one too many,
  and the grid `0:0.1:16.375` repeats its last point. Julia 1.14 computes
  `x / y - rem(x, y) / y`, which gives the correct 163. The same change shortens one grid of the
  sweep: the `BFloat16` grid `0:0.1:10` of `scripts/double_pendulum_longtime.jl` has 101 points
  before 1.14 and 100 from 1.14 on. The docs build runs on Julia `1`, which is 1.13 now.
- The suite passes unedited: 296 of 296, with `--check-bounds=auto`.
- **The suite follows the shared test layout.** The testsets of the single `test/runtests.jl` move,
  unchanged, into one file per source file (`bfloat16_compat.jl`, `methods.jl`, `initial_guess.jl`,
  `study.jl`, `diagnostics.jl`, `plotting.jl`), with the shared problem in `test/helpers/`.
  `runtests.jl` runs them as `@safetestset`s in the `core` group. The test dependencies move from
  `[extras]`/`[targets]` into `test/Project.toml`. The 296 tests stay 296.
- **Aqua runs, in `test/quality/aqua.jl`.** Two of its checks fail and are marked broken: the type
  piracy of the BFloat16 shims and of `initial_guess!`, and `GeometricProblems` as a stale
  dependency of the package. The `persistent_tasks` check is off: on Julia 1.10, and on aarch64
  with Julia 1.11 and 1.12, the package cannot precompile, because `BFloat16(::Integer)` in
  `src/bfloat16_compat.jl` overwrites the method of BFloat16s.
- **`test/Project.toml` no longer bounds the package's own dependencies.** Its `[compat]` entries
  for `GeometricBase`, `GeometricIntegrators`, `GeometricIntegratorsBase`, `GeometricProblems`,
  `NaNMath` and `SimpleSolvers` are removed, so the tests resolve against the root `Project.toml`'s
  bounds only. The old `SimpleSolvers = "0.12.1, 0.13"` hid that the root also admits 0.14; the
  suite now runs on what the package claims. Test-only bounds (`Aqua`, `SafeTestsets`) stay.
- **ExplicitImports runs in `test/quality/explicit_imports.jl`.** `test_explicit_imports` checks
  stale imports, owner imports, public explicit imports, public qualified accesses and
  self-qualified accesses in the `core` group, with `no_implicit_imports = false` and ignore lists
  for non-public upstream names (`GeometricIntegratorsBase`, `RungeKutta`, `NaNMath`).
  `src/ReducedPrecision.jl` imports `eachstage` from its owner `RungeKutta` instead of
  `GeometricIntegrators.Integrators`.

### Repository hygiene
- **`.gitignore` ignores the whole `plots/` directory**, not only `plots/*.pdf` and `plots/*.png`,
  so any other file a script writes there stays out of `git status`.

## [0.2.0] — 2026-08-08

Update to GeometricIntegrators 0.17, GeometricIntegratorsBase 0.5.1, SimpleSolvers 0.10.1 and
GeometricProblems 0.8.2 (EulerLagrange 0.5.1 indirect). Two workarounds this package carried are
deleted, those releases having taken both upstream, and a third upstream change makes a wider
`BFloat16` compatibility shim necessary. Measured results are unchanged wherever the generated code
is unchanged.

**Breaking**, hence the minor bump: `solver_tolerances` and `reference_solution` are removed from the
exported API.

### Changed
- **Dependency bounds**: `GeometricIntegrators` `0.16.5` → `0.17`, `GeometricIntegratorsBase`
  `0.4.2` → `0.5.1`, `GeometricProblems` `0.7` → `0.8`, `SimpleSolvers` `0.9` → `0.10`.
- **`default_options(method)` → `default_options(method, problem)`.** GeometricIntegratorsBase 0.5.1
  standardises `default_options`, `solversize` and `nullvectorsize` to a `(method, problem)`
  argument order. `integrate_bounded` and `reference_solution` called the one-argument form.
- **Caller options are merged into `default_options` upstream rather than replacing it**, so
  `integrate_bounded` no longer splices `default_options(...)...` in by hand to preserve
  `min_iterations = 1`.
- **Toda lattice scripts use `hamiltonian(t, q, p, params)` directly.** GeometricProblems 0.8.1
  hand-writes the Toda vector fields and adds the four-argument method that recovers the lattice
  size from the state, so the size-fixing closure is dropped. Verified bit-identical to the
  five-argument form on this lattice.

### Removed
- **`solver_tolerances` and `reference_solution`.** GeometricIntegratorsBase 0.5.1 defaults
  `f_abstol` to `max(8, solversize(method, problem)) · eps(datatype(problem))` — precision- *and*
  size-scaled at once, which is exactly what the two overrides supplied separately. This sweep's
  partitioned problems report `solversize = 0` and so land on the `max(8, …)` floor at exactly
  `8eps(T)`, bit-for-bit what `solver_tolerances(T)` gave; the `Gauss(8)` reference on the
  degenerate 4D Lotka–Volterra system reports 32, giving `32eps ≈ 7.1e-15` and converging without
  capping. Retaining the local overrides would have fought the new default. The scripts call plain
  `integrate(problem, Gauss(8))` for their references, and `solveropts` now defaults to empty.

### Bug fixes
- **`NaNMath.cos(::BFloat16)` and nine siblings.** GeometricProblems 0.8.0 passes `nanmath = true`
  to all 25 of its symbolic-generation call sites, so an EulerLagrange-generated vector field reaches
  the NaNMath variant of *every* elementary function it contains, not only the `log` in the
  Lotka–Volterra one-form ϑ. NaNMath defines its domain-guarded variants for
  `Union{Float16,Float32,Float64}` alone, so the whole `BFloat16` column of both double-pendulum
  studies (24 runs) threw `MethodError`. `src/bfloat16_compat.jl` now shims all eleven —
  `sin cos tan asin acos acosh atanh log log2 log10 log1p` — mirroring NaNMath's own guards and
  delegating to `Base`. `NaNMath.sqrt`/`pow`/`max`/`min` need no shim, being generic over
  `AbstractFloat`/`Real`; `lgamma` is omitted, `Base` having none to delegate to.

### Findings
- **The Lotka–Volterra half-precision breakdown is reported differently, and diagnosed the same.**
  Where the `VPRK`/`PMVI` solves used to abort with `DomainError: log was called with a negative
  real argument`, `nanmath = true` makes the model return `NaN` instead, so the same breakdown
  surfaces one level up as `NaN detected in direction₁ vector!`. The iterate still leaves the
  positive orthant; the same five runs still fail.
- **The upstream gap this project had recorded is closed.** `assess_convergence` had no stagnation
  exit, so a solve that had converged as far as its arithmetic allowed could only stop by exhausting
  `max_iterations`. SimpleSolvers 0.10 stops a stalled solve after `max_stalls = 2` steps with one
  actionable message, bounds a line search by its own `linesearch_max_iterations`, and lets a line
  search share its solver's `Options` — so `verbosity = 0` silences one. Over the full suite that
  takes the solver warnings from **27 871 to 3 796** and the log from **5.4 MB to 0.77 MB**, with
  "Solver took 1000 iterations" going 665 → 0. There is no `muffle`/`QuietLogger` scaffolding in
  this repository to retire; that helper lived in GeometricIntegrators' own tests.
- **Benchmarks rerun over all twelve scripts and compared against the previous resolution.** Total
  wall clock 397.1 s → 377.3 s; the same 18 runs fail and no new ones do; 367 of 422 energy-error
  and 366 of 422 solution-error maxima agree to within 1 %. The differences are confined to the
  double pendulum and the 4D Lotka–Volterra system, the two problems whose vector fields
  EulerLagrange 0.5 generates differently (`simplify = false` by default plus common-subexpression
  elimination, so results can move in the last bit, which chaos and degeneracy amplify at reduced
  precision), plus two `Implicit Euler` `BFloat16` entries where `max_stalls` stops a stalling solve
  earlier. The Toda lattice, whose vector fields were rewritten upstream wholesale, agrees
  everywhere to better than 1 % — a useful cross-check that the codegen change is the cause.

### Documentation
- Comments and prose throughout `src/`, `scripts/`, `test/`, `README.md` and `docs/src/` describe
  the current state rather than the sequence of changes that produced it. The methodology page's
  "Solver tolerances" section is restructured around the two scaling factors and the evidence for
  each, instead of a before/after narrative.
- `README.md` gains a **Development** section: dev-linking the sibling `Geometric*` checkouts, the
  signature-drift heuristic, and what the two CI workflows do.
- `memory.md` became this file.

### Tests
- New `BFloat16 compatibility shims` testset covering all eleven NaNMath functions (value agreement
  with `Float32` and the `NaN` domain guards) and the four `Base` gaps.
- The solver-tolerance testset now pins the *upstream* scaling as a tripwire — `8eps(T)` at every
  precision on the floor, `16eps` for a 16-unknown stage system — and asserts that a `solveropts`
  override reaches the solver and is merged into `default_options` rather than replacing it.

## [0.1.0] — 2026-07-29

Initial development, from the first commit on 2026-07-11 to the BFloat16 work on 2026-07-29. The
package settles into a reusable `make_problem(T)`-driven sweep over methods × precisions, six
problems, a Documenter site, and CI.

### Added
- **The package and its sweep.** `run_study(make_problem; methods, precisions, …)` builds the
  problem once per precision and runs every method against it, catching per-run failures so one
  failure never aborts a sweep. `Run` records the method, precision, problem, solution, error
  message and divergence step.
- **Four precisions.** `Float16`/`Float32`/`Float64` from the start; `BFloat16` on 2026-07-29,
  ordered first in `PRECISIONS` as the coarsest (8 significand bits against `Float16`'s 11).
- **Six problems**: harmonic oscillator, pendulum, double pendulum, Toda lattice (added
  2026-07-11 as the fourth Hamiltonian case, at `N = 16` rather than the default 200 to keep the
  sweep tractable), and the degenerate-Lagrangian Lotka–Volterra 2D (`LotkaVolterra2dSingular`) and
  4D (`LotkaVolterra4dLagrangian`, quasi-canonical reduced gauge `A` plus the exact one-form `B`;
  the default `B = 0` makes that `A` singular). Each has a short-step and a coarse-step scenario.
- **Twelve methods on the Hamiltonian problems**, in three plotting groups. Geometric: symplectic
  Euler A/B, implicit midpoint (`Gauss(1)`), implicit RK4 (`Gauss(2)`). Non-geometric: explicit and
  implicit Euler, explicit midpoint, `RK4`. Plus four partitioned `Gauss(2)` variants
  (`GAUSS2_METHODS`, added 2026-07-11): duplicated versus symplectic-conjugate tableau, each with
  and without the rounding-compensation coefficients `â, b̂, ĉ`, all built at the run precision
  through a `tableau(method, T)` accessor.
- **A separate variational comparison for the Lotka–Volterra problems** (`LV2D_METHODS`,
  `LV4D_METHODS`), on which the explicit, symplectic-Euler and DIRK methods are undefined: implicit
  midpoint, `VPRK(Gauss(1))`, `PMVImidpoint`, and — 2D only — `CMDVI`. The `GaussVPRK` wrapper
  rebuilds `VPRK(Gauss(1))` at the run precision, its own `initmethod` otherwise baking in
  `Float64`.
- **A divergence guard** (2026-07-11). `integrate_bounded` replicates GeometricIntegrators' own
  stepping loop and stops as soon as the state goes non-finite or exceeds `bound` (default `1e3`),
  filling the tail with `NaN` so the metrics and plots break cleanly at the blow-up.
  `Run.diverged` records the step.
- **The type-purity gate.** `assert_precision` / `verify_precision` check that `datatype`,
  `timetype` and the stored `q`/`p` element types all equal the requested precision, for the
  problem and the solution, on every successful run.
- **Local-frame stepping** (2026-07-29). `reset_local!` relabels the solution step's clock after
  each history shift so every step looks like the second one — history at `0, Δt`, target at
  `nhistory · Δt`. Legitimate because the integrators take `Δt` from the problem and never from a
  clock difference, and all six problems are autonomous.
- **A tableau-driven initial guess** (2026-07-29). `src/initial_guess.jl` overrides `initial_guess!`
  for `IPRK` on `PODE`/`HODE` to pass the tableau node `c[i]` straight to `extrapolate!` with
  `NormalizedHermiteExtrapolation`, so no clock value enters the guess at all.
- **`capped_final_time`**, the diagnostic that measures where a `T`-typed grid stops advancing.
- **`src/bfloat16_compat.jl`** (2026-07-29) — the `Base` methods BFloat16s.jl lacks. `rem` is the
  one that cannot be done without: `fld`/`div`/`mod`/`cld`/`divrem` route through it and a float
  range's length is `fld(stop - start, step) + 1`, which is how `GeometricSolutions.TimeSeries`
  builds a time grid, so without it no `BFloat16` problem can be allocated at all. Plus
  `Integer(::BFloat16)` (the other half of that expression), `BFloat16(::BigInt)` (how RungeKutta's
  exact-rational tableau coefficients arrive), `sincos` (which otherwise recurses into itself and
  overflows the stack), `atan`, `fma`, and `NaNMath.log`.
- **Three plotting routines**, all on a shared grid layout of one panel per precision:
  `plot_energy_error`, `plot_solution_error` and `plot_solution` (phase space for a one-degree-of-
  freedom system, configuration space otherwise, overridable through `coords`/`xlabel`/`ylabel`).
  Each writes one file per method group.
- **`scripts/run_all.jl`** (2026-07-12, replacing a shell runner): discovers `scripts/*.jl`
  automatically and includes each into its own throwaway module in a *single* Julia session, so the
  shared packages compile once instead of once per script. Per-script failures are collected and
  reported at the end with a non-zero exit.
- **A Documenter site** (2026-07-11): Home, Methodology, a page per problem, and Findings.
- **CI**, split by concern (2026-07-11): `CI.yml` runs only the tests, on Julia LTS (`1.10`) and
  latest stable (`1`) across Linux, macOS and Windows, reporting coverage to Codecov;
  `Documenter.yml` regenerates `plots/` by running all twelve scripts, then builds and deploys the
  site. Figures are never committed.

### Changed
- **Dependency bounds over the development period**: `GeometricProblems` `0.6.24` → `0.6.25`
  (2026-07-11) → `0.7` (2026-07-13); `GeometricIntegrators` `0.16.4` → `0.16.5` and
  `GeometricIntegratorsBase` `0.3.2` → `0.4` (2026-07-14) → `0.4.2` (2026-07-29, the release adding
  `NormalizedHermiteExtrapolation`); `RungeKutta 0.5` and `SimpleSolvers 0.9` added 2026-07-11;
  `BFloat16s` and `NaNMath` added 2026-07-29.
- **From path dependencies to the registry** (2026-07-11). The initial `[sources]` block pointed at
  sibling checkouts, which meant CI resolved something different from local work. Replaced by
  `[compat]` bounds on registered versions.
- **A single problem form runs the whole method set.** The literal method list cannot: the special
  `ExplicitEuler`/`ImplicitEuler` are ODE-only while `SymplecticEulerA`/`B` are PODE/HODE-only. The
  studies use the partitioned form (`PODE` for oscillator and pendulum, `HODE` for double pendulum
  and Toda lattice) together with the numerically identical RK twins `ExplicitEulerRK` /
  `ImplicitEulerRK`, which auto-promote to partitioned RK.
- **The `other` plotting group became a 2 × 2** (explicit versus implicit at order 2, then at order
  4). Crank–Nicolson was dropped as not fitting it, and `ImplicitMidpoint()` was replaced by
  `Gauss(1)` so both implicit rules sit on the Runge–Kutta code path and share the tableau-driven
  initial guess. On a partitioned problem `Gauss(2)` reduces to `PRK Gauss(2)`: `Implicit
  Runge-Kutta 4` and `PRK Gauss(2)` are the *same* integrator, verified bit-identical at every
  precision.
- **`DogLeg` is the default nonlinear solver** (2026-07-11), the trust-region iteration being more
  robust in reduced precision than a line-search Newton. The double-pendulum scripts opt back into
  `Newton()` with a `Backtracking` line search and `max_iterations = 100`.
- **Figure filenames encode the timestep** (`…_dt_<Δt>_<group>.png`) rather than carrying a
  "longtime" label, so a problem's two scenarios are distinguished by `Δt`. Titles carry the run
  parameters. The `=` character was dropped from filenames to unbreak the Documenter build
  (2026-07-11).
- **Coarse-step scenarios reference a fine-step integration.** For the non-analytic problems the
  coarse run computes its `Gauss(8)` reference at the short scenario's `Δt` through a
  `make_reference(T)` closure, and `solution_error` subsamples it onto the coarse grid, so the
  reference is trustworthy independent of the coarse step. The refinement factor is taken from the
  two timesteps rather than from the length ratio, which is only equal when both grids span the same
  horizon.
- **Both scenarios of the double pendulum and the Toda lattice share a horizon**, differing only in
  `Δt` (2026-07-12).
- **`timevalues` uses the nominal grid `t₀ + n·Δt`** rather than the stored clock, which saturates
  at long horizons in half precision.

### Bug fixes
- **Pendulum energy error on CI but not locally** (2026-07-11). The registered
  `GeometricProblems ≤ 0.6.24` had only a parameter-free `hamiltonian(t, q, p)`, while
  `energy_error` passes `params` through `compute_invariant_error` — so the script failed against
  the registry and passed against the dev-linked checkout. Fixed upstream in `GeometricProblems`
  0.6.25, which restores the `(t, q, p, params)` method; the local workaround is dropped and the
  compat bound raised.
- **Overflow-safe shared y-limits.** Non-geometric energy errors reach ~`1e308` while still finite,
  which overflows Makie's log autolimit padding to `Inf` and dwarfs the scale. All panels of a figure
  share one range computed from the finite data, capped at `1e5`, with runaway lines clipped.
- **Exact x-limits** taken from the problem's `timespan` rather than the accumulated grid endpoint,
  which rounds slightly short or long at low precision and would drop the final tick.

### Findings
- **Precision purity holds throughout.** No library in the stack — GeometricIntegrators,
  GeometricIntegratorsBase, GeometricSolutions, GeometricEquations, GeometricBase, SimpleSolvers —
  silently promotes to `Float64`, for any method, problem or precision, including the hand-built
  half-precision constructions of the double pendulum and Toda lattice.
- **Most of what looked like a half-precision limit was a bookkeeping limit** (2026-07-29). Three
  quantities were being carried or compared at the working precision without needing to be, and each
  produced failures that read as hardware limits:
  1. **The clock.** A `T`-typed time variable stops advancing once `ulp(t) ≥ Δt`, after which the
     Hermite guess fails with `t₀ == t₁`. Onsets, at `Δt = 0.01 / 0.1 / 1.0`: `BFloat16` `t ≈ 2 /
     16 / 256`, `Float16` `t ≈ 16 / 128 / 2048`. Local-frame stepping removes the limit; explicit
     methods are bit-identical to global-clock runs and implicit ones differ only at solver
     tolerance.
  2. **The initial guess.** The stage node is a tableau constant `c[i]`, but upstream reconstructed
     it as `history[1].t + Δt·c[i]` and differenced it back down. Feeding the constant directly
     makes the partitioned RK methods *completely* clock-independent: past the `BFloat16` saturation
     point, `localclock = true` and `false` give bit-identical results.
  3. **The solver tolerance.** `f_abstol` was pinned to `8eps(Float64)` at every precision, which a
     half-precision residual can never satisfy — so every implicit solve burnt all 1000 iterations
     per step, silently. Scaling it to the run's own precision left `Float64` bit-identical and the
     rest unchanged to round-off while running 2.6–40× faster and taking a full `run_all.jl` log
     from **900 MB** to a few MB. The same floor was unreachable for the *`Float64`* `Gauss(8)`
     reference on the 4D Lotka–Volterra system — from conditioning, not precision — which capped out
     on every step for a solution the study treats as ground truth; loosening it by the stage size
     gave a **563× speedup** (36.9 s → 0.066 s over 500 steps, 270 capped solves → 0) with the two
     references agreeing to `1.4e-12`.
- **Consequently the `MidpointExtrapolation` workaround was removed** (2026-07-29). It had been
  introduced on 2026-07-14 to rescue the `Float16` double-pendulum solves from a `NaN` in the Newton
  direction. With the clock out of the way `HermiteExtrapolation` converges for every Gauss-family
  method at every precision on every Hamiltonian problem, and Midpoint is now the *worse* choice —
  five failures at `Float16` and one at `BFloat16` where Hermite has none. The option remains
  available through `run_study(…; initialguess = …)`.
- **The reduced-precision horizon caps were removed** (2026-07-29). `Float16` horizons had been
  capped at `t = 2000` (2026-07-14), then made `Δt`-aware (2026-07-14), to keep the time grid
  resolvable. Local-frame stepping makes them unnecessary; `capped_final_time` remains as the
  diagnostic that measures the onset.
- **What is genuinely precision-limited.** The round-off floor on the achievable energy error — the
  cost the study is actually about. For implicit midpoint at `Δt = 0.1`, across
  `BFloat16`/`Float16`/`Float32`/`Float64`: harmonic oscillator `1.1e-2` / `8.9e-3` / `2.1e-6` /
  `5.4e-15`, pendulum `2.5e-1` / `3.7e-2` / `6.2e-4` / `6.2e-4`. The pendulum's equal `Float32` and
  `Float64` figures show that rule is truncation-limited there, so which floor a curve sits on is
  method-dependent. `BFloat16` is a factor ≈ 8 worse than `Float16`, exactly the ratio of their
  `eps`: its wider exponent range buys nothing for these bounded Hamiltonian systems.
- **The degenerate-Lagrangian variational integrators break down in half precision, and genuinely
  so.** These are singular systems whose one-form involves `log(q)`, so the iterate must stay in the
  positive orthant, and 8–11 significand bits are not enough to keep it there. This is the one
  family whose half-precision failures are not a clock or tolerance artefact, and it is not a clean
  `BFloat16`-versus-`Float16` story: the two formats fail on overlapping but not identical sets.
  `CMDVI` integrates the 2D singular-gauge system but fails on the 4D Lagrangian — its Jacobian is
  singular under `A_quasicanonical_reduced` and it diverges under other gauge matrices — so the 4D
  comparison drops it.
- **Robustness is problem-dependent.** The Toda lattice, whose bump initial data keeps the state
  bounded, runs every method at every precision.
- **The partitioned `Gauss(2)` variants coincide on the linear oscillator and separate on the
  nonlinear problems**, where the symplectic-versus-duplicated tableau construction and the
  compensation coefficients `â, b̂, ĉ` leave a visible imprint on the energy-error fine structure —
  most so at `Float64`, since in half precision the round-off floor swamps the difference.

### Tests
- Unit tests covering the method registry and its plotting groups, `run_study` plus the purity gate
  at every precision, the `capped_final_time` onsets, the tableau-driven guess (including that
  `Gauss(2)` and `PRK Gauss(2)` agree exactly), long horizons past clock saturation, the error
  metrics, per-run failure capture, the divergence guard, and that the plotting routines write one
  figure per group including a script-supplied custom group set.

### Repository hygiene
- `.JuliaFormatter.toml`, `.gitignore` (excluding `Manifest.toml`, `plots/*.png` and
  `docs/src/figures/`), the MIT `LICENSE`, and `.github/dependabot.yml` keeping the GitHub Actions
  current.
- `scripts/experiments/` holds two one-off investigations kept for reference:
  `iguess_extrapolation.jl` (Hermite versus Midpoint initial guess) and `verify_reset_fix.jl`
  (local-frame versus global-clock stepping).
