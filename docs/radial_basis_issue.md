# Radial Basis Implementation Issue

## Status

Core algorithm structure is correct, but values are 10-100x too small compared to dscribe.

## What We Got Right

✅ **Alpha computation** - matches dscribe exactly:
```julia
alphas[0] = [6.907755, 0.767528]  # Ours
alphas[0] = [6.907755, 0.767528]  # dscribe
```

✅ **Beta (orthonormalization)** - matches dscribe:
```julia
betas[0] = [[12.12258, -0.92641],   # Ours
            [-0.92641,  2.14858]]
betas[0] = [[12.12258, -0.92641],   # dscribe  
            [-0.92641,  2.14858]]
```

✅ **Algorithm structure:**
- Analytical spherical expansion
- Cross-species power spectrum
- Löwdin orthonormalization

## What's Wrong

❌ **Spherical expansion coefficients are ~100-200x too small**

### Test case: H2 molecule
- dscribe values: [1.99, 5.03, 12.71, 0.041, 0.232, 1.33]
- Our values: [0.0088, -0.037, 0.153, 0.0065, 0.034, 0.178]
- Ratios: [0.004, -0.007, 0.012, 0.16, 0.15, 0.13]

### Pattern
- l=0 terms: ~0.004-0.012 of dscribe (99% error)
- l=1 terms: ~0.13-0.16 of dscribe (84% error)
- Ratio varies with l → **l-dependent prefactor missing**

## Root Cause

**Missing l and η-dependent prefactors in Gaussian density expansion.**

### dscribe C++ code uses:
```cpp
// For l=0
preExponentArray[shift] = weights[i] * 1.5707963267948966 * exp(aOa[k]*r2[i]);
// 1.5708 = π/2

// For l=1  
preExponentArray[shift] = weights[i] * 2.7206990463849543 * exp(aOa[LNs+k]*r2[i]);
// 2.7207 ≈ sqrt(π³) ≈ (π/2)^1.5 * 2√2

// where aOa[k] = -α_k / (1 + η*α_k)
```

### What we're doing:
```julia
c_nlm = Σ_j exp(-r²/2σ²) * g_n(r) * Y_lm(θ, φ)
```

### What dscribe does:
```julia
c_nlm = prefactor(l, η) * Σ_j exp(modified_exponent(α, η, r²)) * g_n(r) * Y_lm
```

The Gaussian `exp(-r²/2σ²)` gets **analytically combined with the GTO basis** `r^l exp(-α r²)`, producing:
1. Modified exponents: `aOa[k] = -α/(1 + η*α)` where `η = 1/(2σ²)`
2. L-dependent prefactors from the integration
3. The result is NOT just `exp(-r²/2σ²) * exp(-α r²)`!

## Next Steps

Need to port dscribe's exact expansion formula from `soapGTO.cpp`:

1. **Line ~2040-2090**: Analytical Gaussian-GTO convolution
2. **`aOa` and `bOa` arrays**: Modified exponents and coefficients from `getAlphaBetaD`
3. **L-dependent prefactors**: π/2 for l=0, sqrt(π³) for l=1, etc.
4. **Spherical harmonic pre-coefficients**: The `preCoef` arrays

This is not a simple Gaussian * GTO product - it's an analytical convolution integral that has been worked out and optimized in dscribe's C++ code.

## Conclusion

Our high-level algorithm is correct, but the **detailed numerics** require porting dscribe's C++ implementation more faithfully. The spherical expansion coefficients need the analytically-derived formulas from the Gaussian-GTO convolution, not naive pointwise multiplication.

This is why dscribe needed ~2,800 lines of C++ - the devil is in the numerical details!
