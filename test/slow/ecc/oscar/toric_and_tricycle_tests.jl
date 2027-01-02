include("../../../general/ecc/slow_distance_cases.jl")

@testset "Generalized toric and tricycle distances" begin
    using Oscar
    using Nemo: GF
    import HiGHS, JuMP
    using QuantumClifford.ECC: GeneralizedToric, TrivariateTricycle, distance, DistanceMIPAlgorithm

    @testset "Generalized toric codes from Table I of arXiv:2503.03827" begin
        R, (x, y) = laurent_polynomial_ring(GF(2), [:x, :y])
        @testset "[[$n, $k, 8]]" for (n, k, f, g, α1, α2) in slow_toric_cases(x, y)
            c = GeneralizedToric(f, g, α1, α2)
            @test distance(c, DistanceMIPAlgorithm(solver=HiGHS)) == 8
        end
    end

    @testset "[[72, 6, 6]] tricycle from Tables I and V of arXiv:2508.08191v1" begin
        R, (x, y, z) = polynomial_ring(GF(2), [:x, :y, :z])
        _, _, _, l, m, p, A, B, C = tricycle_72(x, y, z)
        S, _ = quo(R, ideal(R, [x^l - 1, y^m - 1, z^p - 1]))
        c = TrivariateTricycle(l, m, p, S(A), S(B), S(C))
        @test distance(c, DistanceMIPAlgorithm(solver=HiGHS)) == 6
    end
end
