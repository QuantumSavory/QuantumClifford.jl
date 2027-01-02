@testset "Cyclic 2BGA codes from Table I of arXiv:2306.16400" begin
    import Hecke, HiGHS, JuMP
    using QuantumClifford.ECC: generalized_bicycle_code_as_2bga, distance, DistanceMIPAlgorithm

    cases = include("../../general/ecc/lin_bicycle_cases.jl")
    @testset "[[$n, $k, $d]]" for (n, k, d, a, b) in cases
        c = generalized_bicycle_code_as_2bga(a, b, n ÷ 2)
        @test distance(c, DistanceMIPAlgorithm(solver=HiGHS)) == d
    end
end
