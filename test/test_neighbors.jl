using Test
using StaticArrays
using LinearAlgebra

@testset "Neighbor Finding" begin
    include("../src/neighbors.jl")
    
    @testset "Simple molecule (no PBC)" begin
        # Water molecule
        positions = [
            0.0 0.0 0.0;
            0.0 0.0 1.0;
            1.0 0.0 0.0
        ]
        
        center_idx = 1
        r_cut = 1.5
        
        neighbors, vectors, distances = find_neighbors(
            positions, center_idx, r_cut; pbc=false
        )
        
        # Should find 2 neighbors (H atoms)
        @test length(neighbors) == 2
        @test length(vectors) == 2
        @test length(distances) == 2
        
        # Distances should be 1.0
        @test all(distances .≈ 1.0)
        
        # Vectors should point to neighbors
        @test vectors[1] ≈ SVector{3}(0.0, 0.0, 1.0) atol=1e-10
        @test vectors[2] ≈ SVector{3}(1.0, 0.0, 0.0) atol=1e-10
    end
    
    @testset "Cutoff filtering" begin
        positions = [
            0.0 0.0 0.0;
            0.0 0.0 1.0;
            0.0 0.0 3.0;
            0.0 0.0 5.0
        ]
        
        center_idx = 1
        
        # Small cutoff: only nearest
        r_cut = 1.5
        neighbors, _, distances = find_neighbors(positions, center_idx, r_cut; pbc=false)
        @test length(neighbors) == 1
        @test distances[1] ≈ 1.0
        
        # Medium cutoff: two neighbors
        r_cut = 3.5
        neighbors, _, distances = find_neighbors(positions, center_idx, r_cut; pbc=false)
        @test length(neighbors) == 2
        @test sort(distances) ≈ [1.0, 3.0]
        
        # Large cutoff: all neighbors
        r_cut = 6.0
        neighbors, _, distances = find_neighbors(positions, center_idx, r_cut; pbc=false)
        @test length(neighbors) == 3
        @test sort(distances) ≈ [1.0, 3.0, 5.0]
    end
    
    @testset "Periodic boundaries" begin
        # Simple cubic cell
        cell = SMatrix{3,3,Float64}(I(3) * 3.0)  # 3Å cubic cell
        
        positions = [
            0.0 0.0 0.0;
            2.9 0.0 0.0  # Near cell edge
        ]
        
        center_idx = 1
        r_cut = 1.0
        
        # Without PBC: no neighbors
        neighbors_nopbc, _, _ = find_neighbors(positions, center_idx, r_cut; pbc=false)
        @test length(neighbors_nopbc) == 0
        
        # With PBC: should find periodic image at distance ~0.1Å
        neighbors_pbc, vectors_pbc, distances_pbc = find_neighbors(
            positions, center_idx, r_cut; cell=cell, pbc=true
        )
        
        # Should find the periodic image
        @test length(neighbors_pbc) >= 1
        # Closest periodic image is at -0.1Å in x direction
        @test any(abs.(distances_pbc .- 0.1) .< 0.01)
    end
    
    @testset "Max images computation" begin
        # Cubic cell
        cell = SMatrix{3,3,Float64}(I(3) * 5.0)
        r_cut = 6.0
        
        max_images = compute_max_images(cell, r_cut)
        
        # Should need at least 1 image in each direction for r_cut > cell/2
        @test all(max_images .>= 1)
        
        # Larger cutoff should need more images
        r_cut_large = 12.0
        max_images_large = compute_max_images(cell, r_cut_large)
        @test all(max_images_large .>= max_images)
    end
end
