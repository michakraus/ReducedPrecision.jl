# Reduced-precision study: mathematical pendulum.
#
# Same pipeline as the harmonic oscillator, using the partitioned (PODE) form. The pendulum
# has no closed-form solution, so the solution error is measured against a high-precision
# Float64 reference computed with the high-order symplectic Gauss(8) method on the same grid.

using ReducedPrecision
using GeometricBase: ntime
using GeometricIntegrators: Gauss, integrate
using GeometricProblems.Pendulum: podeproblem, hamiltonian
import GeometricProblems.Pendulum as PD

# Horizon t = 1000 (nt = 10_000) at Δt = 0.1, at every precision — the local-frame stepping of
# `integrate_bounded` keeps the half precisions on a resolvable grid; see harmonic_oscillator.jl.
const t₀ = 0.0
const Δt = 0.1
const nt = 10_000
const t₁ = nt * Δt

# GeometricProblems has no `podeproblem(::Type{T})` precision constructor, so the T-typed initial
# conditions are built here from the module defaults. `n` sets the horizon `t₀ + n·Δt`; the sweep
# uses `n = nt`.
function make_problem(::Type{T}; n = nt) where {T}
    podeproblem(T.(PD.q₀), T.(PD.p₀); timespan = (T(t₀), T(t₀ + n * Δt)), timestep = T(Δt))
end

# Run the study and write its figures to `plotdir`.
function run_experiment(; plotdir = normpath(joinpath(@__DIR__, "..", "plots")))
    runs = run_study(make_problem)

    verify_precision(runs)

    # High-precision reference (Float64, high-order symplectic, same Δt) over the longest grid of
    # the sweep: Float16 takes 10_002 steps to fill t ≤ 1000; see harmonic_oscillator.jl.
    nref = maximum(ntime(run.sol) for run in runs if run.sol !== nothing)
    reference = integrate(make_problem(Float64; n = nref), Gauss(8))

    plot_energy_error(runs, hamiltonian;
        path = joinpath(plotdir, "pendulum_energy_error_dt_$(Δt).png"),
        title = "Pendulum — Relative Energy Error (Δt = 0.1, t ≤ 1000)")

    plot_solution_error(runs, reference;
        path = joinpath(plotdir, "pendulum_solution_error_dt_$(Δt).png"),
        title = "Pendulum — Solution Error (Δt = 0.1, t ≤ 1000, vs. Float64 Gauss(8))")

    plot_solution(runs; reference = reference,
        path = joinpath(plotdir, "pendulum_solution_dt_$(Δt).png"),
        title = "Pendulum — Phase-Space Trajectory (Δt = 0.1, t ≤ 1000)",
        xlabel = "q", ylabel = "p")
end

# `julia scripts/<name>.jl` runs the study; an `include` only defines `run_experiment`.
if abspath(PROGRAM_FILE) == @__FILE__
    run_experiment()
end
