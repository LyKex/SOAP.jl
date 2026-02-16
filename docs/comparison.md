# SOAP Implementation Comparison: dscribe vs featomic

## Executive Summary

**Recommendation: Use dscribe as the primary reference for Julia implementation**

**Rationale:**
- Production-ready, well-maintained, mature codebase
- Clear separation of Python API and C++ compute kernels
- Simpler architecture easier to port to Julia
- Better documentation and examples

## Detailed Comparison

### 1. **Maturity & Maintenance**

| Aspect | dscribe | featomic |
|--------|---------|----------|
| Status | Production-ready | **Proof of concept (self-described)** |
| Recent commits (2024+) | Active (1 in shallow clone) | Active (1 in shallow clone) |
| Documentation | Comprehensive with tutorials | Basic |
| Warning level | None | **"Should not use for anything important"** |

### 2. **Architecture**

**dscribe:**
- **Language:** Python + C++ (via pybind11)
- **Compute core:** ~2,800 lines of optimized C++ (soapGTO.cpp/h)
- **Dependencies:** Eigen (C++ linear algebra), NumPy, SciPy
- **Structure:** Simple Python wrapper → C++ extension
- **Build system:** setuptools + pybind11

**featomic:**
- **Language:** Rust + Python + C bindings
- **Compute core:** ~4,400 lines of Rust across modular calculators
- **Dependencies:** Rust crates, metatensor ecosystem
- **Structure:** Rust core → C API → Python bindings → PyTorch bindings
- **Build system:** Cargo workspace with multiple members

### 3. **Code Organization**

**dscribe:**
```
dscribe/
├── descriptors/       # Python API layer
│   └── soap.py       # ~1,200 lines of parameter handling
└── ext/              # C++ compute kernels
    ├── soapGTO.cpp   # ~2,755 lines
    └── soapGTO.h     # ~67 lines
```

**featomic:**
```
featomic/
├── src/
│   └── calculators/
│       └── soap/     # Multiple Rust modules
│           ├── mod.rs
│           ├── radial_integral.rs
│           ├── spherical_expansion.rs
│           ├── power_spectrum.rs
│           └── ... (modular design)
```

### 4. **SOAP Implementation Details**

**dscribe:**
- Direct GTO (Gaussian Type Orbitals) implementation
- Analytical derivatives available
- Tesseral spherical harmonics
- Both GTO and polynomial radial basis
- Inline optimizations for various l_max values
- Weighting functions (poly, pow, exp)

**featomic:**
- More abstract calculator framework
- Generic radial integral interface
- Modular basis functions (GTO + tabulated)
- Spherical expansion → power spectrum pipeline
- Designed for extensibility

### 5. **Julia Port Considerations**

**For dscribe:**
✅ **Pros:**
- Direct C++ → Julia port feasible (use Eigen.jl or native Julia arrays)
- Clear computational kernels without excessive abstraction
- Proven numerical accuracy
- Well-documented parameter meanings

❌ **Cons:**
- Some C++ pointer arithmetic to translate
- Eigen dependency (but Julia has excellent native linear algebra)

**For featomic:**
✅ **Pros:**
- Modern architecture with clear separation of concerns
- Type-safe Rust code easier to reason about
- Gradient computation built into architecture

❌ **Cons:**
- **Not production-ready per authors**
- More layers of abstraction to understand
- Rust → Julia is less common path than C++ → Julia
- Part of larger metatensor ecosystem (extra complexity)

## Recommendation for Julia Implementation

### Primary approach: Use dscribe as reference

1. **Start with dscribe's SOAP algorithm**
   - Port `soapGTO.cpp` logic to native Julia
   - Use Julia's built-in linear algebra (faster than wrapping Eigen)
   - Replicate the parameter interface from `soap.py`

2. **Borrow architectural ideas from featomic**
   - Adopt the modular calculator pattern
   - Consider the generic radial basis interface
   - Use type system for compile-time optimizations

3. **Implementation strategy**
   ```julia
   # Port dscribe's core loop structures
   # Use Julia's multiple dispatch for different l_max, radial basis
   # Leverage SIMD, threading for performance
   # Consider ChainRules.jl for automatic differentiation
   ```

### Why this hybrid approach works

- **dscribe** provides the battle-tested numerics
- **featomic** shows how to design a clean, extensible API
- Julia's strengths (multiple dispatch, performance, AD) naturally align with the best of both

## Key Implementation Notes

1. **Critical sections to port from dscribe:**
   - `getRsZsD()`: Precompute powers of x, y, z, r
   - `getAlphaBetaD()`: Radial basis function setup
   - Spherical harmonics evaluation
   - Power spectrum computation loops

2. **Testing strategy:**
   - Use dscribe's output as ground truth
   - Start with simple molecules (H2O, CO2)
   - Validate gradients numerically before analytical implementation

3. **Performance targets:**
   - Julia should match or exceed C++ speed
   - Leverage StaticArrays.jl for small molecules
   - LoopVectorization.jl for tight kernels
   - ThreadsX.jl for parallelization

## Conclusion

**Start with dscribe, reference featomic for design patterns.**

The proof is in production use: dscribe is trusted in published research, while featomic explicitly warns against production use. For a Julia implementation, you want proven numerics first, then layer on modern software engineering.
