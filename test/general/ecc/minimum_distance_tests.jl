@testset "ECC QLDPC minimum distance" begin
    using Hecke
    using JuMP
    using HiGHS
    using Hecke: group_algebra, GF, abelian_group, gens
    using QECCore: Shor9, QuantumReedMuller, Perfect5, Cleve8, Gottesman, DelfosseReichardt823
    using QuantumClifford: comm
    using QuantumClifford.ECC: two_block_group_algebra_code, generalized_bicycle_code_as_2bga,
        Steane7, Surface, Toric, code_k, code_n, distance, DistanceMIPAlgorithm,
        parity_checks, isdegenerate, faults_matrix

    @testset "Distance-three CSS codes" for c in (Shor9(), QuantumReedMuller(4))
        @test distance(c, DistanceMIPAlgorithm(solver=HiGHS)) == 3
    end

    @testset "Distance-three non-CSS codes" for (c, logical) in (
        (Perfect5(), P"XX_Z_"),
        (Cleve8(), P"XY_Z____"),
        (Gottesman(4), P"XY_Z____________"),
        (DelfosseReichardt823(1), P"XYZ_____"),
        (DelfosseReichardt823(2), P"XYZ_____________"),
    )
        n = code_n(c)
        checks = parity_checks(c)
        # Distinct syndromes, including the identity, rule out weights one and two.
        errors = [op(n, i) for op in (single_x, single_y, single_z) for i in 1:n]
        push!(errors, zero(PauliOperator, n))
        @test !isdegenerate(checks, errors)
        # Each weight-three witness has zero syndrome and flips a logical observable.
        @test count(xbit(logical) .| zbit(logical)) == 3
        @test iszero(comm(checks, logical))
        @test any(isodd, faults_matrix(checks) * stab_to_gf2(logical))
    end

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
