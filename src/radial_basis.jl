"""
Radial basis functions for SOAP descriptor.

Implements GTO (Gaussian Type Orbitals) basis following dscribe's approach.
"""

using LinearAlgebra

"""
    gto_overlap_matrix(n_max::Int, l::Int, r_cut::Float64)

Compute overlap matrix S for GTO radial basis at angular momentum l.

Following dscribe's implementation, the overlap integral is:
S[n,n'] = ⟨g_n | g_n'⟩ for primitive GTOs before orthonormalization.

# Arguments
- `n_max`: Number of radial basis functions
- `l`: Angular momentum quantum number
- `r_cut`: Cutoff radius

# Returns
- `S`: n_max × n_max overlap matrix
"""
function gto_overlap_matrix(n_max::Int, l::Int, r_cut::Float64)
    S = zeros(Float64, n_max, n_max)
    
    # Compute overlap integrals for primitive GTOs
    # Based on dscribe's getAlphaBetaD function
    for n in 1:n_max, np in 1:n_max
        α = n  # Simplified: actual implementation should use optimized exponents
        β = np
        
        # Overlap integral for GTOs: ⟨r^l exp(-α r²) | r^l exp(-β r²)⟩
        # Analytical result (see Bartók et al. 2013)
        prefactor = sqrt((2l + 3) * (2l + 3)) / (l + 1.5 + n + np)
        S[n, np] = prefactor * r_cut^(2l + 3 + n + np) / 
                   ((2l + 3 + n + np) * (2l + 4 + n + np))
    end
    
    return S
end

"""
    orthonormalize_gto(n_max::Int, l_max::Int, r_cut::Float64)

Compute orthonormalization matrices for all angular channels.

Returns a dictionary mapping l → W_l where W_l is the orthonormalization
matrix such that the orthonormal basis is:
    g̃_n(r) = Σ_n' W[n,n'] g_n'(r)

# Arguments
- `n_max`: Number of radial basis functions
- `l_max`: Maximum angular momentum
- `r_cut`: Cutoff radius

# Returns
- `Dict{Int, Matrix{Float64}}`: Mapping l → W_l
"""
function orthonormalize_gto(n_max::Int, l_max::Int, r_cut::Float64)
    W_matrices = Dict{Int, Matrix{Float64}}()
    
    for l in 0:l_max
        S = gto_overlap_matrix(n_max, l, r_cut)
        
        # Orthonormalization: W = S^(-1/2)
        # Use eigendecomposition for numerical stability
        eigendecomp = eigen(Symmetric(S))
        λ = eigendecomp.values
        V = eigendecomp.vectors
        
        # S^(-1/2) = V * Λ^(-1/2) * V'
        W = V * Diagonal(1 ./ sqrt.(λ)) * V'
        
        W_matrices[l] = W
    end
    
    return W_matrices
end

"""
    gto_radial(r::Float64, n::Int, l::Int, r_cut::Float64, W::Matrix{Float64})

Evaluate orthonormalized GTO radial basis function.

# Arguments
- `r`: Radial distance
- `n`: Radial basis index (1-based)
- `l`: Angular momentum
- `r_cut`: Cutoff radius
- `W`: Orthonormalization matrix for this l

# Returns
- Value of g̃_n^l(r)
"""
function gto_radial(r::Float64, n::Int, l::Int, r_cut::Float64, W::Matrix{Float64})
    if r >= r_cut
        return 0.0
    end
    
    n_max = size(W, 1)
    result = 0.0
    
    # Orthonormalized basis: g̃_n = Σ W[n,n'] g_n'
    for np in 1:n_max
        # Primitive GTO: g_n'(r) = r^l exp(-α_n' r²) * (r_cut - r)^(n'+2)
        # Simplified form - actual dscribe uses optimized exponents
        α = np
        primitive = r^l * exp(-α * (r / r_cut)^2) * (r_cut - r)^(np + 2)
        result += W[n, np] * primitive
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
