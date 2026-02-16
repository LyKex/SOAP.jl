"""
Radial basis functions for SOAP descriptor.

Implements GTO (Gaussian Type Orbitals) basis following dscribe's approach.
"""

using LinearAlgebra
using SpecialFunctions: gamma

"""
    compute_gto_alphas(n_max::Int, l::Int, r_cut::Float64; threshold::Float64=1e-3)

Compute GTO exponents α such that each basis decays to threshold at its cutoff.

Following dscribe's approach: GTOs are placed at evenly spaced cutoffs from 1Å to r_cut,
and their exponents are chosen so they decay to threshold at those points.

# Arguments
- `n_max`: Number of radial basis functions
- `l`: Angular momentum quantum number
- `r_cut`: Radial cutoff
- `threshold`: Decay threshold (default: 1e-3)

# Returns
- `alphas`: Vector of n_max exponents
"""
function compute_gto_alphas(n_max::Int, l::Int, r_cut::Float64; threshold::Float64=1e-3)
    # Evenly spaced cutoff points from 1Å to r_cut
    a = range(1.0, r_cut, length=n_max)
    
    # Calculate αₙ so that r^l exp(-αₙ r²) = threshold at r = aₙ
    # threshold = aₙ^l * exp(-αₙ * aₙ²)
    # αₙ = -log(threshold / aₙ^l) / aₙ²
    alphas = -log.(threshold ./ (a .^ l)) ./ (a .^ 2)
    
    return alphas
end

"""
    gto_overlap_matrix(alphas::Vector{Float64}, l::Int)

Compute overlap matrix S for GTO radial basis with given exponents.

The overlap integral for two GTOs with exponents α and β at angular momentum l:
    S[n,n'] = ∫ r^(l+2) exp(-α r²) exp(-β r²) dr
            = 0.5 * Γ(l + 3/2) * (α + β)^(-l - 3/2)

# Arguments
- `alphas`: Exponents for each radial basis function
- `l`: Angular momentum quantum number

# Returns
- `S`: n_max × n_max overlap matrix
"""
function gto_overlap_matrix(alphas::Vector{Float64}, l::Int)
    n_max = length(alphas)
    S = zeros(Float64, n_max, n_max)
    
    # Gamma function for normalization
    gamma_factor = 0.5 * gamma(l + 1.5)
    
    # Overlap integral: ⟨r^l exp(-α r²) | r^l exp(-β r²)⟩
    for n in 1:n_max, np in 1:n_max
        α = alphas[n]
        β = alphas[np]
        
        # Analytical overlap: 0.5 * Γ(l + 3/2) * (α + β)^(-l - 3/2)
        S[n, np] = gamma_factor * (α + β)^(-l - 1.5)
    end
    
    return S
end

"""
    orthonormalize_gto(n_max::Int, l_max::Int, r_cut::Float64; threshold::Float64=1e-3)

Compute GTO exponents and orthonormalization matrices for all angular channels.

Returns dictionaries mapping l → (alphas, betas) where:
- alphas: Exponents for primitive GTOs
- betas: Orthonormalization matrix (W in Löwdin orthonormalization)

# Arguments
- `n_max`: Number of radial basis functions
- `l_max`: Maximum angular momentum
- `r_cut`: Cutoff radius
- `threshold`: GTO decay threshold (default: 1e-3)

# Returns
- `(alphas_dict, betas_dict)`: Tuple of dictionaries mapping l → alphas/betas
"""
function orthonormalize_gto(n_max::Int, l_max::Int, r_cut::Float64; threshold::Float64=1e-3)
    alphas_dict = Dict{Int, Vector{Float64}}()
    betas_dict = Dict{Int, Matrix{Float64}}()
    
    for l in 0:l_max
        # Compute GTO exponents for this l
        alphas = compute_gto_alphas(n_max, l, r_cut; threshold=threshold)
        
        # Compute overlap matrix
        S = gto_overlap_matrix(alphas, l)
        
        # Löwdin orthonormalization: β = S^(-1/2)
        # Use eigendecomposition for numerical stability
        eigendecomp = eigen(Symmetric(S))
        λ = eigendecomp.values
        V = eigendecomp.vectors
        
        # Check for numerical issues
        if any(λ .< 0)
            error("Negative eigenvalues in overlap matrix for l=$l. Try reducing n_max or increasing r_cut.")
        end
        
        # S^(-1/2) = V * Λ^(-1/2) * V'
        betas = V * Diagonal(1 ./ sqrt.(λ)) * V'
        
        alphas_dict[l] = alphas
        betas_dict[l] = betas
    end
    
    return alphas_dict, betas_dict
end

"""
    gto_radial(r::Float64, n::Int, l::Int, alphas::Vector{Float64}, betas::Matrix{Float64})

Evaluate orthonormalized GTO radial basis function.

Following dscribe's implementation:
    g̃_n(r) = Σ_n' β[n,n'] * r^l * exp(-α_n' * r²)

# Arguments
- `r`: Radial distance
- `n`: Radial basis index (1-based)
- `l`: Angular momentum
- `alphas`: GTO exponents for this l
- `betas`: Orthonormalization matrix for this l

# Returns
- Value of g̃_n^l(r)
"""
function gto_radial(r::Float64, n::Int, l::Int, alphas::Vector{Float64}, betas::Matrix{Float64})
    n_max = length(alphas)
    result = 0.0
    
    # Orthonormalized basis: g̃_n = Σ_n' β[n,n'] * g_n'(r)
    # where primitive GTO: g_n'(r) = r^l * exp(-α_n' r²)
    for np in 1:n_max
        α = alphas[np]
        primitive = r^l * exp(-α * r^2)
        result += betas[n, np] * primitive
    end
    
    return result
end

"""
    polynomial_radial(r::Float64, n::Int, r_cut::Float64)

Alternative polynomial radial basis (simpler than GTO).

# Arguments
- `r`: Radial distance  
- `n`: Radial basis index (1-based)
- `r_cut`: Cutoff radius

# Returns
- Value of polynomial basis function
"""
function polynomial_radial(r::Float64, n::Int, r_cut::Float64)
    if r >= r_cut
        return 0.0
    end
    
    # Normalization factor
    N = sqrt(r_cut^(2n + 5) / (2n + 5))
    
    return (r_cut - r)^(n + 2) / N
end
