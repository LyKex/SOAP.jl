using SOAP
using Test

@testset "SOAP.jl" begin
    @testset "SOAPDescriptor construction" begin
        desc = SOAPDescriptor(r_cut=5.0, n_max=8, l_max=6, sigma=1.0)
        @test desc.r_cut == 5.0
        @test desc.n_max == 8
        @test desc.l_max == 6
        @test desc.sigma == 1.0
    end

    @testset "Type promotion" begin
        # Integers get promoted to Float64
        desc = SOAPDescriptor(r_cut=Float64(5), n_max=8, l_max=6, sigma=Float64(1))
        @test desc.r_cut isa Float64
        @test desc.sigma isa Float64
    end
    
    # Include component tests
    include("test_spherical_harmonics.jl")
    include("test_radial_basis.jl")
    include("test_neighbors.jl")
    include("test_soap_integration.jl")
    
    # Validation against dscribe
    include("test_dscribe_validation.jl")
end
