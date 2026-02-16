using Test
using SOAP
using LinearAlgebra

@testset "SOAP Integration Tests" begin
    
    @testset "Water molecule - basic computation" begin
        # H2O geometry (Angstroms)
        positions = [
            0.000  0.000  0.119;   # O
            0.000  0.763 -0.474;   # H
            0.000 -0.763 -0.474    # H
        ]
        atomic_numbers = [8, 1, 1]
        
        # Simple descriptor
        desc = SOAPDescriptor(
            r_cut=3.0,
            n_max=3,
            l_max=2,
            sigma=0.5,
            species=[1, 8]
        )
        
        # Compute SOAP for oxygen (center)
        soap = compute_soap(desc, positions, atomic_numbers, 1)
        
        # Basic sanity checks
        @test length(soap) > 0
        @test all(isfinite.(soap))
        @test all(soap .>= 0.0)  # Power spectrum is non-negative
        
        # Descriptor should not be all zeros
        @test any(soap .> 0.0)
    end
    
    @testset "Descriptor properties" begin
        positions = [
            0.0 0.0 0.0;
            0.0 0.0 1.0;
            1.0 0.0 0.0
        ]
        atomic_numbers = [8, 1, 1]
        
        # Test with crossover=true (default)
        desc_cross = SOAPDescriptor(r_cut=2.0, n_max=2, l_max=1, species=[1, 8], crossover=true)
        soap_cross = compute_soap(desc_cross, positions, atomic_numbers, 1)
        
        # With crossover: n_species * (n_species+1)/2 species pairs
        n_species = length(desc_cross.species)
        n_species_pairs = n_species * (n_species + 1) ÷ 2
        n_radial_pairs = desc_cross.n_max * (desc_cross.n_max + 1) ÷ 2
        n_l = desc_cross.l_max + 1
        expected_length_cross = n_species_pairs * n_l * n_radial_pairs
        
        @test length(soap_cross) == expected_length_cross
        
        # Test with crossover=false
        desc_nocross = SOAPDescriptor(r_cut=2.0, n_max=2, l_max=1, species=[1, 8], crossover=false)
        soap_nocross = compute_soap(desc_nocross, positions, atomic_numbers, 1)
        
        # Without crossover: only same-species
        expected_length_nocross = n_species * n_l * n_radial_pairs
        
        @test length(soap_nocross) == expected_length_nocross
        @test length(soap_cross) > length(soap_nocross)  # Crossover has more components
    end
    
    @testset "Rotational invariance" begin
        # Original molecule
        positions = [
            0.0 0.0 0.0;
            0.0 0.0 1.0;
            1.0 0.0 0.0
        ]
        atomic_numbers = [8, 1, 1]
        
        desc = SOAPDescriptor(r_cut=2.0, n_max=2, l_max=2, species=[1, 8])
        soap_original = compute_soap(desc, positions, atomic_numbers, 1)
        
        # Rotation matrix (90° around z-axis)
        R = [0.0 -1.0 0.0;
             1.0  0.0 0.0;
             0.0  0.0 1.0]
        
        positions_rotated = Matrix((R * positions')')
        soap_rotated = compute_soap(desc, positions_rotated, atomic_numbers, 1)
        
        # Power spectrum should be rotationally invariant
        # (May have small numerical differences)
        @test soap_original ≈ soap_rotated rtol=0.01
    end
    
    @testset "Different centers give different descriptors" begin
        # Asymmetric molecule
        positions = [
            0.0 0.0 0.0;    # O
            0.0 0.0 1.0;    # H
            1.0 0.0 0.0;    # H
            2.0 0.0 0.0     # C
        ]
        atomic_numbers = [8, 1, 1, 6]
        
        desc = SOAPDescriptor(r_cut=2.5, n_max=3, l_max=2, species=[1, 6, 8])
        
        soap_center1 = compute_soap(desc, positions, atomic_numbers, 1)
        soap_center4 = compute_soap(desc, positions, atomic_numbers, 4)
        
        # Different environments should give different descriptors
        @test soap_center1 != soap_center4
    end
    
    @testset "Empty environment" begin
        # Single isolated atom (no neighbors within cutoff)
        positions = [0.0 0.0 0.0; 10.0 0.0 0.0]
        atomic_numbers = [8, 8]
        
        desc = SOAPDescriptor(r_cut=2.0, n_max=2, l_max=1, species=[8])
        
        # Should not crash, descriptor should be zero
        soap = compute_soap(desc, positions, atomic_numbers, 1)
        
        @test length(soap) > 0
        @test all(isfinite.(soap))
        # May be all zeros or near-zero
        @test maximum(abs.(soap)) < 1e-6
    end
    
    @testset "Symmetry - equivalent atoms" begin
        # CO2 linear molecule (symmetric)
        positions = [
            -1.0 0.0 0.0;   # O
             0.0 0.0 0.0;   # C
             1.0 0.0 0.0    # O
        ]
        atomic_numbers = [8, 6, 8]
        
        desc = SOAPDescriptor(r_cut=2.0, n_max=2, l_max=2, species=[6, 8])
        
        soap_o1 = compute_soap(desc, positions, atomic_numbers, 1)
        soap_o3 = compute_soap(desc, positions, atomic_numbers, 3)
        
        # Both oxygens have same environment → same descriptor
        @test soap_o1 ≈ soap_o3 atol=1e-10
    end
end
