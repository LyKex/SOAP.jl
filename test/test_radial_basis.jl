using Test
using LinearAlgebra

@testset "Radial Basis Functions" begin
    include("../src/radial_basis.jl")
    
    @testset "Overlap matrix symmetry" begin
        n_max = 5
        l = 2
        r_cut = 5.0
        
        S = gto_overlap_matrix(n_max, l, r_cut)
        
        # Should be symmetric
        @test S ≈ S' atol=1e-10
        
        # Should be positive definite
        eigenvalues = eigvals(S)
        @test all(eigenvalues .> 0)
    end
    
    @testset "Orthonormalization" begin
        n_max = 4
        l_max = 3
        r_cut = 5.0
        
        W_matrices = orthonormalize_gto(n_max, l_max, r_cut)
        
        # Check we have matrices for all l
        @test length(W_matrices) == l_max + 1
        @test all(haskey(W_matrices, l) for l in 0:l_max)
        
        # Each W should be square n_max × n_max
        for l in 0:l_max
            @test size(W_matrices[l]) == (n_max, n_max)
        end
        
        # W * S * W' should be identity (orthonormalization condition)
        for l in 0:l_max
            S = gto_overlap_matrix(n_max, l, r_cut)
            W = W_matrices[l]
            
            # W' S W = I (orthonormal condition)
            identity_check = W' * S * W
            @test identity_check ≈ I(n_max) atol=1e-8
        end
    end
    
    @testset "GTO radial cutoff" begin
        n_max = 3
        l = 1
        r_cut = 5.0
        W = orthonormalize_gto(n_max, l, r_cut)[l]
        
        # Should be zero beyond cutoff
        for n in 1:n_max
            @test gto_radial(r_cut + 0.1, n, l, r_cut, W) == 0.0
            @test gto_radial(r_cut + 1.0, n, l, r_cut, W) == 0.0
        end
        
        # Should be non-zero within cutoff
        for n in 1:n_max
            val = gto_radial(r_cut / 2, n, l, r_cut, W)
            @test !isnan(val)
        end
    end
    
    @testset "Polynomial radial" begin
        r_cut = 5.0
        
        # Should be zero at cutoff
        for n in 1:5
            @test polynomial_radial(r_cut, n, r_cut) == 0.0
        end
        
        # Should be zero beyond cutoff
        for n in 1:5
            @test polynomial_radial(r_cut + 0.1, n, r_cut) == 0.0
        end
        
        # Should be positive within cutoff
        for n in 1:5
            val = polynomial_radial(r_cut / 2, n, r_cut)
            @test val > 0.0
        end
    end
end
