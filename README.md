# SOAP.jl

Smooth Overlap of Atomic Positions (SOAP) descriptor implementation in Julia.

## Status

🚧 **Early development** - Core implementation pending

## Goal

Efficient, native Julia implementation of SOAP descriptors for machine learning on atomic structures, based on the proven algorithms from [dscribe](https://github.com/SINGROUP/dscribe) with modern software architecture inspired by [featomic](https://github.com/Luthaf/featomic).

## Features (Planned)

- [x] Basic package structure
- [ ] GTO (Gaussian Type Orbitals) radial basis
- [ ] Spherical harmonics evaluation
- [ ] SOAP power spectrum computation
- [ ] Analytical gradients
- [ ] Multi-threading support
- [ ] SIMD optimizations
- [ ] Automatic differentiation compatibility

## Installation

```julia
# Local development (from package directory)
] dev .

# Or add from URL (once published)
] add https://github.com/LyKex/SOAP.jl
```

## Quick Example (Future API)

```julia
using SOAP

# Define descriptor
descriptor = SOAPDescriptor(
    r_cut=5.0,    # Cutoff radius (Å)
    n_max=8,      # Radial basis functions
    l_max=6,      # Spherical harmonics degree
    sigma=1.0,    # Gaussian width
    species=[1, 6, 7, 8]  # H, C, N, O
)

# Compute for molecule
positions = [0.0 0.0 0.0;
             0.0 0.0 1.0;
             1.0 0.0 0.0]'
atomic_numbers = [8, 1, 1]  # Water molecule

soap_vector = compute_soap(descriptor, positions, atomic_numbers, 1)
```

## Implementation Strategy

See `docs/comparison.md` for detailed comparison of reference implementations.

**Core approach:**
1. Port numerical kernels from dscribe's C++ (`soapGTO.cpp`)
2. Use Julia's native linear algebra (no Eigen dependency)
3. Adopt modular architecture patterns from featomic
4. Leverage Julia's type system and multiple dispatch
5. Validate against dscribe output

**Performance targets:**
- Match or exceed C++ implementation
- Full SIMD utilization via `LoopVectorization.jl`
- Multi-threading with `ThreadsX.jl`
- Static array optimizations for small molecules

## Development Roadmap

1. **Phase 1**: Core SOAP algorithm
   - [ ] Radial basis function setup (`getAlphaBetaD` equivalent)
   - [ ] Neighbor finding with cutoff
   - [ ] Spherical harmonics evaluation
   - [ ] Power spectrum computation

2. **Phase 2**: Validation & testing
   - [ ] Test against dscribe outputs (H2O, CO2, etc.)
   - [ ] Numerical gradient validation
   - [ ] Performance benchmarks

3. **Phase 3**: Optimization
   - [ ] SIMD kernels for tight loops
   - [ ] Thread-parallel descriptor computation
   - [ ] Memory pooling for large systems

4. **Phase 4**: Advanced features
   - [ ] Analytical gradients
   - [ ] Weighting functions
   - [ ] Alternative radial bases (polynomial)
   - [ ] ChainRules.jl integration for AD

## References

- **dscribe**: Himanen et al., "DScribe: Library of descriptors for machine learning in materials science", Computer Physics Communications (2020)
- **SOAP**: Bartók et al., "On representing chemical environments", Physical Review B (2013)

## License

MIT (to be confirmed)
