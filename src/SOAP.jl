module SOAP

using LinearAlgebra
using StaticArrays

export SOAPDescriptor, compute_soap

"""
    SOAPDescriptor

Smooth Overlap of Atomic Positions (SOAP) descriptor for atomic environments.

Based on dscribe's analytical approach with GTO radial basis.

# Fields
- `r_cut::Float64`: Cutoff radius in Angstroms
- `n_max::Int`: Number of radial basis functions
- `l_max::Int`: Maximum degree of spherical harmonics
- `sigma::Float64`: Width of Gaussian atomic density
- `species::Vector{Int}`: Atomic numbers of species to consider
- `crossover::Bool`: Include cross-species terms (default: true, matching dscribe)

# Reference
Bartók et al., "On representing chemical environments", Phys. Rev. B 87, 184115 (2013)
"""
struct SOAPDescriptor{T<:Real}
    r_cut::T
    n_max::Int
    l_max::Int
    sigma::T
    species::Vector{Int}
    crossover::Bool
end

"""
    SOAPDescriptor(; r_cut=5.0, n_max=8, l_max=6, sigma=1.0, species=[1, 6, 7, 8], crossover=true)

Construct a SOAP descriptor with specified parameters.

# Arguments
- `crossover::Bool=true`: Include cross-species power spectrum terms (Z1-Z2 pairs).
  When true (default), matches dscribe behavior and gives descriptor length:
  `n_species² × (n_max×(n_max+1)/2) × (l_max+1)`.
  When false, only same-species terms, length: `n_species × (n_max×(n_max+1)/2) × (l_max+1)`.

# Example
```julia
# Full cross-species (default, matches dscribe)
desc = SOAPDescriptor(r_cut=5.0, n_max=8, l_max=6, sigma=1.0, species=[1, 8])

# Single-species only (faster, smaller descriptor)
desc = SOAPDescriptor(r_cut=5.0, n_max=8, l_max=6, species=[1, 8], crossover=false)
```
"""
function SOAPDescriptor(; 
    r_cut::Real=5.0, 
    n_max::Int=8, 
    l_max::Int=6, 
    sigma::Real=1.0, 
    species::Vector{Int}=[1, 6, 7, 8],
    crossover::Bool=true
)
    r_cut_promoted, sigma_promoted = promote(r_cut, sigma)
    SOAPDescriptor(r_cut_promoted, n_max, l_max, sigma_promoted, species, crossover)
end

# Include core implementation
include("soap_core.jl")

"""
    compute_soap(descriptor::SOAPDescriptor, 
                 positions::Matrix{Float64}, 
                 atomic_numbers::Vector{Int}, 
                 center_idx::Int;
                 cell=nothing,
                 pbc=false)

Compute SOAP power spectrum for atom at `center_idx`.

# Arguments
- `descriptor`: SOAP descriptor configuration
- `positions`: Nx3 matrix of atomic positions in Angstroms
- `atomic_numbers`: Vector of atomic numbers (length N)
- `center_idx`: Index of center atom (1-based)
- `cell`: Optional 3x3 lattice matrix for periodic boundaries
- `pbc`: Use periodic boundary conditions

# Returns
- Vector of SOAP power spectrum values

# Algorithm
1. Find neighbors within r_cut + 3σ
2. Compute spherical expansion coefficients c_nlm
3. Compute power spectrum p_nn' = Σ_m c_nlm c*_n'lm
4. Return rotationally invariant descriptor

# Example
```julia
# Water molecule
positions = [0.0 0.0 0.0; 0.0 0.0 1.0; 1.0 0.0 0.0]
atomic_numbers = [8, 1, 1]

desc = SOAPDescriptor(r_cut=5.0, n_max=4, l_max=4, species=[1, 8])
soap = compute_soap(desc, positions, atomic_numbers, 1)
```
"""
function compute_soap(
    descriptor::SOAPDescriptor,
    positions::Matrix{Float64},
    atomic_numbers::Vector{Int},
    center_idx::Int;
    cell=nothing,
    pbc=false
)
    # Step 1: Compute spherical expansion coefficients
    coefficients = compute_spherical_expansion(
        positions, atomic_numbers, center_idx, descriptor;
        cell=cell, pbc=pbc
    )
    
    # Step 2: Compute power spectrum
    spectrum = compute_soap_power_spectrum(coefficients, descriptor)
    
    return spectrum
end

end # module
