# Real Spherical Harmonics - Implementation Notes

## Current Issue

Orthonormality test failing: getting ~0.64 instead of 1.0 for ∫ Y₂₁² dΩ.

## Real vs Complex Spherical Harmonics

**Complex (standard) spherical harmonics:**
```
Y_lm(θ, φ) = N_lm * P_l^|m|(cos θ) * e^(im φ)
where N_lm = sqrt((2l+1)/(4π) * (l-|m|)!/(l+|m|)!)
```

**Real (tesseral) spherical harmonics:**  
Two conventions exist:

### Convention 1 (quantum mechanics):
```
Y_l^m = {
    sqrt(2) * (-1)^m * Im(Y_lm)  for m < 0
    Y_l0                          for m = 0  
    sqrt(2) * (-1)^m * Re(Y_lm)  for m > 0
}
```

### Convention 2 (geophysics):
```
Y_l^m = {
    (1/i) * (Y_l^|m| - (-1)^m * Y_l^(-|m|)) / sqrt(2)  for m < 0
    Y_l^0                                                for m = 0
    (Y_l^m + (-1)^m * Y_l^(-m)) / sqrt(2)              for m > 0
}
```

## Current Implementation

We're using Convention 1 (which dscribe likely uses):
```julia
if m < 0
    return sqrt(2) * imag(ylm_complex)
elseif m == 0
    return real(ylm_complex)
else  # m > 0
    return sqrt(2) * real(ylm_complex)
end
```

## Debugging Steps

1. ✅ Verified Y_00 is correct (1/√(4π))
2. ❌ Y_21 orthonorm failing - getting 0.64 instead of 1.0
3. Need to check if issue is:
   - Normalization factor
   - Real harmonic conversion
   - Integration method
   - LegendrePolynomials.jl phase convention

## Next: Check Against Known Values

Compare against analytical Y_lm values:
- Y_10 = √(3/4π) * cos(θ)
- Y_11 = -√(3/8π) * sin(θ) * e^(iφ)
- Real Y_11 = -√(3/4π) * sin(θ) * cos(φ)

## Reference

Need to check dscribe's actual implementation in soapGTO.cpp for their real harmonic convention.
