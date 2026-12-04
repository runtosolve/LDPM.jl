using LDPM
using Test

@testset "LDPM.jl" begin
    @test startswith(LDPM.greet(), "LDPM.jl")
end
