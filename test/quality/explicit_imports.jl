using ExplicitImports
using ReducedPrecision
using Test

# Each name in an ignore tuple carries its owner in a comment.
const NON_PUBLIC_IMPORTS = (
    :Solution,      # GeometricIntegratorsBase
    :eachstage,     # RungeKutta
    :nhistory,      # GeometricIntegratorsBase
    :solutionstep  # GeometricIntegratorsBase
)

const NON_PUBLIC_QUALIFIED = (
    :acosh,          # NaNMath
    :initial_guess!, # GeometricIntegratorsBase
    :log1p          # NaNMath
)

test_explicit_imports(ReducedPrecision;
    # src/ReducedPrecision.jl uses implicit imports from GeometricIntegrators,
    # GeometricSolutions, GeometricBase and CairoMakie.
    no_implicit_imports = false,
    all_explicit_imports_are_public = (; ignore = NON_PUBLIC_IMPORTS),
    all_qualified_accesses_are_public = (; ignore = NON_PUBLIC_QUALIFIED))
