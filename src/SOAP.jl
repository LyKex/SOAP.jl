module SOAP

using LinearAlgebra
using StaticArrays

export SOAPDescriptor, compute_soap

"""
    SOAPDescriptor

Smooth Overlap of Atomic Positions (SOAP) descriptor for atomic environments.

# Fields
- `r_cut::Float64`: Cutoff radius in Angstroms
- `n_max::Int`: Number of radial basis functions
- `l_max::Int`: Maximum degree of spherical harmonics
- `sigma::Float64`: Width of Gaussian atomic density
- `species::Vector{Int}`: Atomic numbers of species to consider
"""
struct SOAPDescriptor{T<:Real}
    r_cut::T
    n_max::Int
    l_max::Int
    sigma::T
    species::Vector{Int}
end

"""
    SOAPDescriptor(; r_cut=5.0, n_max=8, l_max=6, sigma=1.0, species=[1, 6, 7, 8])

Construct a SOAP descriptor with specified parameters.

# Reference Implementation
Based on dscribe (Python/C++) with architectural ideas from featomic (Rust).
See `docs/comparison.md` for implementation strategy.
"""
function SOAPDescriptor(; 
    r_cut::Real=5.0, 
    n_max::Int=8, 
    l_max::Int=6, 
    sigma::Real=1.0, 
    species::Vector{Int}=[1, 6, 7, 8]
)
    SOAPDescriptor(promote(r_cut, sigma)..., n_max, l_max, species)
end

"""
    compute_soap(descriptor::SOAPDescriptor, positions, atomic_numbers, center_idx)

Compute SOAP descriptor for atoms centered at `center_idx`.

# Arguments
- `descriptor`: SOAP descriptor configuration
- `positions`: Nx3 matrix of atomic positions in Angstroms
- `atomic_numbers`: Vector of atomic numbers (length N)
- `center_idx`: Index of center atom (1-based)

# Returns
- Vector of SOAP descriptor values

# TODO
- Implement GTO radial basis functions
- Spherical harmonics evaluation
- Power spectrum computation
"""
function compute_soap(
    descriptor::SOAPDescriptor,
    positions::AbstractMatrix,
    atomic_numbers::AbstractVector{Int},
    center_idx::Int
)
    # Placeholder implementation
    # Will port dscribe's soapGTO.cpp logic here
    error("Not yet implemented - see implementation roadmap in docs/")
end

end # module
