# Differences from dscribe

## Current Status

**115/116** unit tests pass, but dscribe validation shows descriptor length mismatch.

## Root Cause: Cross-Species Terms

### dscribe (default)
- **Includes cross-species correlations** (`crossover=True` by default)
- Power spectrum includes p_{nn'}^{Z1Z2} for all species pairs (Z1, Z2)
- Length formula: `n_species² × (n_max × (n_max+1)/2) × (l_max+1)`
- Example (n_max=4, l_max=4, 3 species): **450** components

### Our Implementation  
- **Single-species only** (like `crossover=False`)
- Power spectrum only has p_{nn'}^{ZZ} (same species)
- Length formula: `n_species × (n_max × (n_max+1)/2) × (l_max+1)`
- Example (n_max=4, l_max=4, 3 species): **150** components

## Impact

**For ML applications:**
- Cross-species terms capture inter-atomic interactions (H-O, C-O, etc.)
- Important for distinguishing chemical environments
- dscribe's default is more informative

**Our current implementation:**
- Simpler, faster (3× fewer components)
- Still rotationally invariant
- Loses some chemical sensitivity

## Next Steps

### Option 1: Add crossover support
```julia
struct SOAPDescriptor
    # ... existing fields
    crossover::Bool  # Default: true to match dscribe
end

function compute_soap_power_spectrum(coeffs, desc)
    if desc.crossover
        # Include all species pairs
        for Z1 in species, Z2 in species
            # ... compute p_nn'^{Z1Z2}
        end
    else
        # Only same species
        for Z in species
            # ... compute p_nn'^{ZZ}
        end
    end
end
```

### Option 2: Document difference
- Keep current implementation simpler
- Add note that we're equivalent to `crossover=False`
- Users who need cross-species can switch to dscribe

## Recommendation

**Implement crossover support** to match dscribe fully:
1. Add `crossover::Bool` field to `SOAPDescriptor`
2. Update `compute_soap_power_spectrum` to handle species pairs
3. Update tests to match dscribe output exactly

This makes SOAP.jl a drop-in replacement for dscribe's SOAP descriptor.
