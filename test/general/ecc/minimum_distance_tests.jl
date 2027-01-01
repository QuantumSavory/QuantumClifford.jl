@testset "ECC QLDPC minimum distance" begin
    using Hecke
    using JuMP
    using HiGHS
    using Hecke: group_algebra, GF, abelian_group, gens
    using QuantumClifford.ECC: two_block_group_algebra_code, generalized_bicycle_code_as_2bga,
        Steane7, Surface, Toric, code_k, code_n, distance, DistanceMIPAlgorithm

    @testset "MIP solution summaries" begin
        alg = DistanceMIPAlgorithm(solver=HiGHS, opt_summary=true)
        # Equal X/Z distances, both orders of unequal distances, and multiple logical qubits.
        for c in (Steane7(), Surface(3, 4), Surface(4, 3), Toric(2, 3))
            d, summary = distance(c, alg)
            @test d == distance(c)
            @test summary.objective_value ≈ d
        end
    end

    @testset "minimum distance properties: GB" begin
        # [[48, 6, 8]] GB code
        l = 24
        c = generalized_bicycle_code_as_2bga([0, 2, 8, 15], [0, 2, 12, 17], l)
        dx = distance(c, DistanceMIPAlgorithm(solver=HiGHS, logical_operator_type=:X))
        dz = distance(c, DistanceMIPAlgorithm(solver=HiGHS, logical_operator_type=:Z))
        @test dx == dz == 8
        @test distance(c, DistanceMIPAlgorithm(solver=HiGHS)) == min(dx, dz)
    end

    @testset "minimum distance properties: Weight-7 MB" begin
        # [[30, 4, 5]] MB code from Table 1 of [voss2024multivariatebicyclecodes](@cite)
        l=5; m=3
        GA = group_algebra(GF(2), abelian_group([l, m]))
        x, y = gens(GA)
        z = x*y
        A = x^4 + x^2
        B = x + x^2 + y + z^2 + z^3
        c = two_block_group_algebra_code(A, B)
        @test code_n(c) == 30 && code_k(c) == 4
        dx = distance(c, DistanceMIPAlgorithm(solver=HiGHS, logical_operator_type=:X))
        dz = distance(c, DistanceMIPAlgorithm(solver=HiGHS, logical_operator_type=:Z))
        @test dx == dz == 5
        @test distance(c, DistanceMIPAlgorithm(solver=HiGHS, logical_operator_type=:minXZ)) == min(dx, dz)
    end

end
