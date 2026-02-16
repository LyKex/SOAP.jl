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
        desc = SOAPDescriptor(r_cut=5, n_max=8, l_max=6, sigma=1)
        @test desc.r_cut isa Float64
        @test desc.sigma isa Float64
    end
end
