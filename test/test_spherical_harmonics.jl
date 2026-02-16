using Test
using SOAP

@testset "Spherical Harmonics" begin
    include("../src/spherical_harmonics.jl")
    
    @testset "Coordinate conversion" begin
        # Test spherical → cartesian → spherical
        r, θ, φ = 2.0, π/4, π/3
        x, y, z = spherical_to_cartesian(r, θ, φ)
        r2, θ2, φ2 = cartesian_to_spherical(x, y, z)
        
        @test r ≈ r2 atol=1e-10
        @test θ ≈ θ2 atol=1e-10
        @test φ ≈ φ2 atol=1e-10
    end
    
    @testset "Cartesian → Spherical edge cases" begin
        # Origin
        r, θ, φ = cartesian_to_spherical(0.0, 0.0, 0.0)
        @test r ≈ 0.0
        
        # Along z-axis
        r, θ, φ = cartesian_to_spherical(0.0, 0.0, 1.0)
        @test r ≈ 1.0
        @test θ ≈ 0.0 atol=1e-10
        
        # Along -z-axis
        r, θ, φ = cartesian_to_spherical(0.0, 0.0, -1.0)
        @test r ≈ 1.0
        @test θ ≈ π atol=1e-10
    end
    
    @testset "Y_00 normalization" begin
        # Y_0^0 = 1/√(4π) everywhere
        expected = 1.0 / sqrt(4π)
        
        for θ in [0.0, π/4, π/2, 3π/4, π]
            for φ in [0.0, π/4, π/2, π, 3π/2, 2π]
                @test real_spherical_harmonic(0, 0, θ, φ) ≈ expected atol=1e-10
            end
        end
    end
    
    @testset "Orthonormality (Monte Carlo)" begin
        # Test ∫ Y_lm Y_l'm' dΩ = δ_ll' δ_mm'
        # Using Monte Carlo integration
        
        l1, m1 = 2, 1
        l2, m2 = 2, 1
        
        n_samples = 10000
        integral = 0.0
        
        for _ in 1:n_samples
            θ = rand() * π
            φ = rand() * 2π
            
            Y1 = real_spherical_harmonic(l1, m1, θ, φ)
            Y2 = real_spherical_harmonic(l2, m2, θ, φ)
            
            # dΩ = sin(θ) dθ dφ, volume element is 4π
            integral += Y1 * Y2 * sin(θ)
        end
        
        integral *= 4π / n_samples
        
        # Should be 1 for same (l, m)
        @test integral ≈ 1.0 atol=0.05
    end
    
    @testset "Known Y_lm values" begin
        # Y_1^0(θ, φ) = √(3/4π) cos(θ)
        θ = π/3
        expected = sqrt(3 / 4π) * cos(θ)
        @test real_spherical_harmonic(1, 0, θ, 0.0) ≈ expected atol=1e-10
        
        # Y_1^0 should be independent of φ
        for φ in [0.0, π/4, π/2, π]
            @test real_spherical_harmonic(1, 0, θ, φ) ≈ expected atol=1e-10
        end
    end
    
    @testset "m bounds validation" begin
        @test_throws ErrorException real_spherical_harmonic(2, 3, π/4, 0.0)
        @test_throws ErrorException real_spherical_harmonic(2, -3, π/4, 0.0)
    end
end
