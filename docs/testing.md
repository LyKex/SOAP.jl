# Testing Guide

## Test Structure

```
test/
├── runtests.jl                    # Main test runner
├── test_spherical_harmonics.jl    # Y_lm evaluation & orthonormality
├── test_radial_basis.jl           # GTO basis & orthonormalization
├── test_neighbors.jl              # Neighbor finding & PBC
└── test_soap_integration.jl       # End-to-end SOAP tests
```

## Running Tests

### Full test suite
```julia
using Pkg
Pkg.activate(".")
Pkg.test()
```

### Individual test files
```julia
using Pkg; Pkg.activate(".")
include("test/test_spherical_harmonics.jl")
```

## Test Coverage

### 1. Spherical Harmonics (`test_spherical_harmonics.jl`)
- ✅ Coordinate conversions (spherical ↔ cartesian)
- ✅ Edge cases (origin, poles)
- ✅ Y₀⁰ normalization (constant 1/√4π)
- ✅ Orthonormality via Monte Carlo integration
- ✅ Known values (Y₁⁰, etc.)
- ✅ Input validation (m bounds)

### 2. Radial Basis (`test_radial_basis.jl`)
- ✅ Overlap matrix symmetry & positive definiteness
- ✅ Orthonormalization: W'SW = I
- ✅ GTO radial cutoff behavior
- ✅ Polynomial basis properties

### 3. Neighbor Finding (`test_neighbors.jl`)
- ✅ Simple molecules without PBC
- ✅ Cutoff filtering
- ✅ Periodic boundary conditions
- ✅ Max images computation

### 4. Integration Tests (`test_soap_integration.jl`)
- ✅ Water molecule - basic computation
- ✅ Descriptor length validation
- ✅ **Rotational invariance** (critical!)
- ✅ Different centers → different descriptors
- ✅ Empty environment handling
- ✅ Symmetry: equivalent atoms → same descriptor

## Validation Against dscribe

### TODO: Add reference tests

Once Julia is installed, add tests comparing to dscribe:

```julia
@testset "Validation against dscribe" begin
    # Use PyCall.jl to call dscribe
    # Compare SOAP outputs to <1e-6 tolerance
    
    # Test molecules: H2, H2O, CO2, small proteins
    # Test parameters: various r_cut, n_max, l_max
end
```

## Key Properties Tested

### Mathematical Correctness
1. **Orthonormality of spherical harmonics**
   - Monte Carlo integration: ∫ Y_lm Y_l'm' dΩ = δ_ll' δ_mm'

2. **Radial basis orthonormalization**
   - W' S W = I where S is overlap matrix

3. **Rotational invariance** ⭐
   - Most important: SOAP(molecule) = SOAP(rotated molecule)

### Physical Correctness
1. **Cutoff behavior**
   - Zero contribution beyond r_cut

2. **Symmetry preservation**
   - Equivalent atoms → identical descriptors

3. **Non-negativity**
   - Power spectrum p ≥ 0 everywhere

## Known Issues / Limitations

1. **No dscribe comparison yet** - requires Julia + PyCall setup
2. **GTO exponents simplified** - using n as exponent instead of optimized values
3. **LegendrePolynomials not verified** - need to confirm API compatibility

## Next Steps

1. Install Julia and run full test suite
2. Fix any failing tests
3. Add dscribe validation tests
4. Benchmark performance vs dscribe
5. Profile and optimize hot paths
