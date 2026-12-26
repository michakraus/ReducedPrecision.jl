using ReducedPrecision
using Test

using GeometricBase: timestep
using GeometricIntegrators: Gauss
using GeometricIntegratorsBase: GeometricIntegratorsBase, GeometricIntegrator, cache,
                                nlsolution, tableau
using GeometricProblems.HarmonicOscillator: hamiltonian

include("helpers/problems.jl")

@testset "Gauss(2) and PRK Gauss(2) equivalence" begin
    # The Gauss rules must still reproduce the methods they are equivalent to. Gauss(1) *is* the
    # implicit midpoint rule, and on a partitioned problem Gauss(2) reduces to the duplicated
    # partitioned Gauss(2) tableau — so those two must agree exactly, at every precision.
    for T in PRECISIONS
        runs = run_study(make_ho; precisions = (T,))
        a, b = runof(runs, "Implicit Runge-Kutta 4"), runof(runs, "PRK Gauss(2)")
        @test Array(a.sol.q) == Array(b.sol.q)
        @test Array(a.sol.p) == Array(b.sol.p)
    end

    # Both Gauss rules are symplectic and should sit at the round-off floor on the oscillator.
    runs = run_study(make_ho; methods = OTHER_METHODS, precisions = (Float64,))
    for name in ("Implicit Midpoint", "Implicit Runge-Kutta 4")
        @test energy_error(runof(runs, name).sol, hamiltonian)[end] < 1e-13
    end
end

@testset "initial_guess! unscales stage derivatives and fills nlsolution" begin
    int = GeometricIntegrator(make_ho(Float64), Gauss(2))
    Δt = timestep(int)
    tab = tableau(int)

    # Cubic Hermite extrapolation is exact for cubic polynomials, so evaluating at the stage
    # nodes `c[i] * Δt` recovers the exact states and unscaled derivatives.
    q_poly(t) = 1.2 + 0.7 * t - 0.5 * t^2 + 0.3 * t^3
    v_poly(t) = 0.7 - 1.0 * t + 0.9 * t^2
    p_poly(t) = -0.8 + 1.5 * t + 0.4 * t^2 - 0.6 * t^3
    f_poly(t) = 1.5 + 0.8 * t - 1.8 * t^2

    history = (
        (q = [q_poly(0.0)], p = [p_poly(0.0)], q̇ = [v_poly(0.0)], ṗ = [f_poly(0.0)]),
        (q = [q_poly(-Δt)], p = [p_poly(-Δt)], q̇ = [v_poly(-Δt)], ṗ = [f_poly(-Δt)])
    )

    GeometricIntegratorsBase.initial_guess!(nothing, history, nothing, int)

    C = cache(int)
    x = nlsolution(int)
    @test length(C.V[1]) == 1

    V_expected = [v_poly(tab.q.c[i] * Δt) for i in eachindex(tab.q.c)]
    F_expected = [f_poly(tab.p.c[i] * Δt) for i in eachindex(tab.p.c)]

    for i in eachindex(tab.q.c)
        @test isapprox(C.Q[i], [q_poly(tab.q.c[i] * Δt)]; rtol = 1e-12)
        @test isapprox(C.P[i], [p_poly(tab.p.c[i] * Δt)]; rtol = 1e-12)
        @test isapprox(C.V[i], [V_expected[i]]; rtol = 1e-12)
        @test isapprox(C.F[i], [F_expected[i]]; rtol = 1e-12)

        xq = sum(tab.q.a[i, j] * V_expected[j] for j in eachindex(tab.q.c))
        xp = sum(tab.p.a[i, j] * F_expected[j] for j in eachindex(tab.p.c))
        @test isapprox(x[2 * (i - 1) + 1], xq; rtol = 1e-12)
        @test isapprox(x[2 * (i - 1) + 2], xp; rtol = 1e-12)
    end
end
