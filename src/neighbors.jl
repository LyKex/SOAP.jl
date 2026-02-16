"""
Neighbor finding with periodic boundary conditions.
"""

using StaticArrays
using LinearAlgebra

"""
    find_neighbors(positions::Matrix{Float64}, 
                   center_idx::Int, 
                   r_cut::Float64;
                   cell::Union{Nothing, SMatrix{3,3,Float64}}=nothing,
                   pbc::Bool=false)

Find all atoms within r_cut of the center atom.

# Arguments
- `positions`: Nx3 matrix of atomic positions
- `center_idx`: Index of center atom (1-based)
- `r_cut`: Cutoff radius
- `cell`: 3x3 lattice matrix (column vectors are lattice vectors)
- `pbc`: Use periodic boundary conditions

# Returns
- `neighbor_indices`: Vector of neighbor atom indices
- `neighbor_vectors`: Vector of displacement vectors (SVector{3})
- `neighbor_distances`: Vector of distances
"""
function find_neighbors(
    positions::Matrix{Float64},
    center_idx::Int,
    r_cut::Float64;
    cell::Union{Nothing, SMatrix{3,3,Float64}}=nothing,
    pbc::Bool=false
)
    center = @view positions[center_idx, :]
    n_atoms = size(positions, 1)
    
    neighbor_indices = Int[]
    neighbor_vectors = SVector{3, Float64}[]
    neighbor_distances = Float64[]
    
    if !pbc
        # Simple case: no periodic boundaries
        for i in 1:n_atoms
            if i == center_idx
                continue
            end
            
            vec = SVector{3}(positions[i, :] .- center)
            dist = norm(vec)
            
            if dist < r_cut
                push!(neighbor_indices, i)
                push!(neighbor_vectors, vec)
                push!(neighbor_distances, dist)
            end
        end
    else
        # Periodic boundary conditions
        if cell === nothing
            error("Cell matrix required for periodic boundaries")
        end
        
        # Determine how many periodic images to check
        cell_inv = inv(cell)
        max_images = compute_max_images(cell, r_cut)
        
        for i in 1:n_atoms
            atom_pos = SVector{3}(positions[i, :])
            
            # Loop over periodic images
            for ix in -max_images[1]:max_images[1]
                for iy in -max_images[2]:max_images[2]
                    for iz in -max_images[3]:max_images[3]
                        # Skip self-image of center atom
                        if i == center_idx && ix == 0 && iy == 0 && iz == 0
                            continue
                        end
                        
                        # Image position
                        image_shift = cell * SVector{3}(ix, iy, iz)
                        image_pos = atom_pos + image_shift
                        
                        vec = image_pos - SVector{3}(center)
                        dist = norm(vec)
                        
                        if dist < r_cut && dist > 1e-8  # Avoid self-interaction
                            push!(neighbor_indices, i)
                            push!(neighbor_vectors, vec)
                            push!(neighbor_distances, dist)
                        end
                    end
                end
            end
        end
    end
    
    return neighbor_indices, neighbor_vectors, neighbor_distances
end

"""
    compute_max_images(cell::SMatrix{3,3,Float64}, r_cut::Float64)

Compute how many periodic images to check in each direction.
"""
function compute_max_images(cell::SMatrix{3,3,Float64}, r_cut::Float64)
    # Compute reciprocal lattice vectors to find minimum cell dimensions
    # b1 = 2π * (a2 × a3) / (a1 · (a2 × a3))
    
    a1 = cell[:, 1]
    a2 = cell[:, 2]
    a3 = cell[:, 3]
    
    volume = abs(dot(a1, cross(a2, a3)))
    
    b1 = 2π * cross(a2, a3) / volume
    b2 = 2π * cross(a3, a1) / volume
    b3 = 2π * cross(a1, a2) / volume
    
    # Minimum separation between parallel planes
    d1 = 2π / norm(b1)
    d2 = 2π / norm(b2)
    d3 = 2π / norm(b3)
    
    # Number of images needed
    n1 = ceil(Int, r_cut / d1)
    n2 = ceil(Int, r_cut / d2)
    n3 = ceil(Int, r_cut / d3)
    
    return SVector{3, Int}(n1, n2, n3)
end
