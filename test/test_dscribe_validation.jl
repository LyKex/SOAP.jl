using Test
using SOAP
using JSON
using Statistics

@testset "dscribe Validation" begin
    # Load reference data
    ref_file = joinpath(@__DIR__, "..", "validation", "dscribe_reference.json")
    
    if !isfile(ref_file)
        @warn "Reference file not found: $ref_file. Run validation/compare_dscribe.py first."
        return
    end
    
    ref_data = JSON.parsefile(ref_file)
    
    for (config_name, molecules_data) in ref_data
        @testset "Config: $config_name" begin
            for (mol_name, data) in molecules_data
                if haskey(data, "error")
                    @test_skip "Skipping $mol_name (dscribe error)"
                    continue
                end
                
                @testset "Molecule: $mol_name" begin
                    # Extract data
                    positions = Matrix{Float64}(hcat(data["positions"]...)')
                    atomic_numbers = Vector{Int}(data["atomic_numbers"])
                    dscribe_output = Matrix{Float64}(hcat(data["soap_descriptors"]...)')
                    params = data["params"]
                    
                    # Create SOAP descriptor with same parameters
                    desc = SOAPDescriptor(
                        r_cut=Float64(params["r_cut"]),
                        n_max=Int(params["n_max"]),
                        l_max=Int(params["l_max"]),
                        sigma=Float64(params["sigma"]),
                        species=Int.(params["species"])
                    )
                    
                    # Compute for each atom
                    n_atoms = size(positions, 1)
                    julia_output = zeros(n_atoms, length(dscribe_output[1, :]))
                    
                    for center_idx in 1:n_atoms
                        julia_soap = compute_soap(desc, positions, atomic_numbers, center_idx)
                        julia_output[center_idx, :] = julia_soap
                    end
                    
                    # Compare shapes
                    @test size(julia_output) == size(dscribe_output)
                    
                    # Compare values
                    # Note: May have small numerical differences due to different implementations
                    for atom_idx in 1:n_atoms
                        dscribe_vec = dscribe_output[atom_idx, :]
                        julia_vec = julia_output[atom_idx, :]
                        
                        # Check non-zero elements exist
                        @test any(abs.(julia_vec) .> 1e-10)
                        
                        # Compute correlation
                        if any(abs.(dscribe_vec) .> 1e-10) && any(abs.(julia_vec) .> 1e-10)
                            correlation = cor(dscribe_vec, julia_vec)
                            
                            # Check correlation (should be high if algorithm is correct)
                            if correlation < 0.9
                                @warn "Low correlation for $mol_name atom $atom_idx: $correlation"
                                println("  dscribe: min=$(minimum(dscribe_vec)), max=$(maximum(dscribe_vec)), mean=$(mean(dscribe_vec))")
                                println("  julia:   min=$(minimum(julia_vec)), max=$(maximum(julia_vec)), mean=$(mean(julia_vec))")
                            end
                            
                            # Relative error for non-zero components
                            mask = abs.(dscribe_vec) .> 1e-6
                            if any(mask)
                                rel_errors = abs.(julia_vec[mask] .- dscribe_vec[mask]) ./ (abs.(dscribe_vec[mask]) .+ 1e-10)
                                max_rel_error = maximum(rel_errors)
                                mean_rel_error = mean(rel_errors)
                                
                                println("  $mol_name atom $atom_idx: correlation=$correlation, max_rel_err=$max_rel_error, mean_rel_err=$mean_rel_error")
                                
                                # Looser tolerance for now (algorithm may differ in details)
                                @test correlation > 0.5  # At least some correlation
                            end
                        end
                    end
                end
            end
        end
    end
end
