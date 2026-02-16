"""
Core SOAP algorithm: spherical expansion and power spectrum.
"""

using LinearAlgebra
using StaticArrays

include("radial_basis.jl")
include("spherical_harmonics.jl")
include("neighbors.jl")

"""
    compute_spherical_expansion(
        positions::Matrix{Float64},
        atomic_numbers::Vector{Int},
        center_idx::Int,
        descriptor::SOAPDescriptor;
        cell=nothing,
        pbc=false
    )

Compute spherical expansion coefficients c_nlm for a center atom.

This is the core SOAP computation following dscribe's analytical approach:
    c_nlm = ∫ ρ(r) g_n(r) Y_lm(θ,φ) d³r

where ρ(r) is the Gaussian atomic density.

# Returns
- `coefficients`: Dict with keys (species, n, l, m) → complex coefficient
"""
function compute_spherical_expansion(
    positions::Matrix{Float64},
    atomic_numbers::Vector{Int},
    center_idx::Int,
    descriptor::SOAPDescriptor;
    cell=nothing,
    pbc=false
)
    # Get GTO exponents and orthonormalization matrices
    alphas_dict, betas_dict = orthonormalize_gto(descriptor.n_max, descriptor.l_max, descriptor.r_cut)
    
    # Find neighbors within cutoff
    neighbor_indices, neighbor_vectors, neighbor_distances = find_neighbors(
        positions, center_idx, descriptor.r_cut + 3*descriptor.sigma;
        cell=cell, pbc=pbc
    )
    
    # Initialize coefficients
    coefficients = Dict{Tuple{Int, Int, Int, Int}, ComplexF64}()
    
    # Group neighbors by species
    for species in descriptor.species
        neighbor_mask = atomic_numbers[neighbor_indices] .== species
        species_neighbors = neighbor_indices[neighbor_mask]
        species_vectors = neighbor_vectors[neighbor_mask]
        species_distances = neighbor_distances[neighbor_mask]
        
        # Compute c_nlm for this species
        for l in 0:descriptor.l_max
            for m in -l:l
                for n in 1:descriptor.n_max
                    c = compute_coefficient_nlm(
                        species_vectors,
                        species_distances,
                        n, l, m,
                        descriptor,
                        alphas_dict[l],
                        betas_dict[l]
                    )
                    
                    coefficients[(species, n, l, m)] = c
                end
            end
        end
    end
    
    return coefficients
end

"""
    compute_coefficient_nlm(
        neighbor_vectors::Vector{SVector{3, Float64}},
        neighbor_distances::Vector{Float64},
        n::Int, l::Int, m::Int,
        descriptor::SOAPDescriptor,
        alphas::Vector{Float64},
        betas::Matrix{Float64}
    )

Compute single coefficient c_nlm using Gaussian atomic density.

Analytical formula (from Bartók et al. 2013):
    c_nlm = Σ_j g_n(r_j) Y_lm(θ_j, φ_j) exp(-r_j²/2σ²)

Where the sum is over neighbor atoms within the cutoff.
"""
function compute_coefficient_nlm(
    neighbor_vectors::Vector{SVector{3, Float64}},
    neighbor_distances::Vector{Float64},
    n::Int, l::Int, m::Int,
    descriptor::SOAPDescriptor,
    alphas::Vector{Float64},
    betas::Matrix{Float64}
)
    c = 0.0 + 0.0im
    
    for (vec, dist) in zip(neighbor_vectors, neighbor_distances)
        if dist < 1e-8
            continue  # Skip self
        end
        
        # Convert to spherical coordinates
        r, θ, φ = cartesian_to_spherical(vec[1], vec[2], vec[3])
        
        # Gaussian decay
        gaussian = exp(-r^2 / (2 * descriptor.sigma^2))
        
        # Radial basis function
        g_n = gto_radial(r, n, l, alphas, betas)
        
        # Spherical harmonic
        Y_lm = real_spherical_harmonic(l, m, θ, φ)
        
        c += gaussian * g_n * Y_lm
    end
    
    return c
end

"""
    compute_soap_power_spectrum(coefficients::Dict, descriptor::SOAPDescriptor)

Compute SOAP power spectrum from spherical expansion coefficients.

Power spectrum (rotationally invariant):
    p_{nn'}^{Z1Z2} = Σ_m c_nlm^{Z1} * conj(c_n'lm^{Z2})

When `crossover=true` (default), includes all species pairs (Z1, Z2).
When `crossover=false`, only same-species terms (Z, Z).

# Returns
- Vector of power spectrum values
- Order: (species1, species2, l, n, n') with species2 >= species1 (upper triangle)
"""
function compute_soap_power_spectrum(
    coefficients::Dict{Tuple{Int, Int, Int, Int}, ComplexF64},
    descriptor::SOAPDescriptor
)
    spectrum = Float64[]
    
    if descriptor.crossover
        # Cross-species power spectrum (matches dscribe default)
        # dscribe ordering: species pairs (Z1, Z2) with Z2 >= Z1
        # - Same species (Z, Z): uses triangular n >= n' (symmetry)
        # - Cross species (Z1, Z2): uses full n × n' grid (no symmetry)
        
        for (idx1, species1) in enumerate(descriptor.species)
            for (idx2, species2) in enumerate(descriptor.species)
                # Only upper triangle of species pairs
                if idx2 < idx1
                    continue
                end
                
                for l in 0:descriptor.l_max
                    for n in 1:descriptor.n_max
                        # Key difference from our earlier version:
                        # - Same species: n' >= n (triangular, 10 elements for n_max=4)
                        # - Cross species: all n' (full grid, 16 elements for n_max=4)
                        n_start = (species1 == species2) ? n : 1
                        
                        for np in n_start:descriptor.n_max
                            p = 0.0
                            
                            # Sum over m projections
                            for m in -l:l
                                c_nlm_Z1 = get(coefficients, (species1, n, l, m), 0.0 + 0.0im)
                                c_nplm_Z2 = get(coefficients, (species2, np, l, m), 0.0 + 0.0im)
                                
                                p += real(c_nlm_Z1 * conj(c_nplm_Z2))
                            end
                            
                            # Normalization factor
                            p *= π * sqrt(8 / (2l + 1))
                            
                            push!(spectrum, p)
                        end
                    end
                end
            end
        end
    else
        # Single-species only (crossover=false)
        for species in descriptor.species
            for l in 0:descriptor.l_max
                for n in 1:descriptor.n_max
                    for np in n:descriptor.n_max  # Exploit symmetry p_nn' = p_n'n
                        p = 0.0
                        
                        # Sum over m projections
                        for m in -l:l
                            c_nlm = get(coefficients, (species, n, l, m), 0.0 + 0.0im)
                            c_nplm = get(coefficients, (species, np, l, m), 0.0 + 0.0im)
                            
                            p += real(c_nlm * conj(c_nplm))
                        end
                        
                        # Normalization factor
                        p *= π * sqrt(8 / (2l + 1))
                        
                        push!(spectrum, p)
                    end
                end
            end
        end
    end
    
    return spectrum
end
