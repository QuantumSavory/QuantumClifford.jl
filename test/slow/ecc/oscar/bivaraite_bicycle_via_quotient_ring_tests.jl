include("../../../general/ecc/oscar/bivariate_bicycle_cases.jl")

@testset "Bivariate bicycle distances" begin
    using Oscar
    using Hecke
    using HiGHS
    using JuMP
    using QuantumClifford.ECC: BivariateBicycleViaPoly, distance, DistanceMIPAlgorithm

    # [[90, 8, 10]]
    c = BivariateBicycleViaPoly(bravyi_90()...)
    @test distance(c, DistanceMIPAlgorithm(solver=HiGHS)) == 10

    # [[98, 6, 12]]
    c = BivariateBicycleViaPoly(wang_98()...)
    @test distance(c, DistanceMIPAlgorithm(solver=HiGHS, time_limit=180.0)) == 12
end
