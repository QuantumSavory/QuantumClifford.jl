@testitem "Random Tillich-Zemor column weights" begin
    using Random: MersenneTwister
    using QECCore: _create_matrix_M_random

    for (m, n, r) in ((4, 6, 3), (8, 11, 4), (5, 6, 5), (39, 52, 3))
        M = _create_matrix_M_random(MersenneTwister(17), m, n, r)
        @test M == _create_matrix_M_random(MersenneTwister(17), m, n, r)
        @test all(==(r), sum(M; dims=1))
        @test all(>(0), sum(M; dims=2))
        if (n - m) * r == m
            @test all(==(1), sum(M; dims=2))
        end
    end

    # Each column omits one of four rows with equal probability, even after repair.
    rng = MersenneTwister(17)
    samples = 4096
    counts = zeros(Int, 4, 2)
    for _ in 1:samples
        counts .+= _create_matrix_M_random(rng, 4, 6, 3)
    end
    @test all(p -> abs(p - 0.75) < 0.05, counts ./ samples)
end

@testitem "Quantum Tillich-Zemor" begin

    using QuantumClifford
    using QuantumClifford: stab_looks_good
    using QuantumClifford.ECC
    using Nemo: matrix, GF
    using QECCore.LinearAlgebra
    using QECCore
    using QECCore: _create_circulant_matrix, _create_matrix_M_deterministic, random_TillichZemor_code
    using Random
    using Random: AbstractRNG

    function _theoretical_code_k(c::TillichZemor)
        C = _create_circulant_matrix(c.m)
        M = _create_matrix_M_deterministic(c.m, c.n, c.r)
        H = hcat(C, M)
        H_gf2 = matrix(GF(2), H)
        Ht_gf2 = transpose(H_gf2)
        k = c.n - rank(H_gf2)
        kT = c.m - rank(Ht_gf2) # c.m == size(H, 1)
        k_q = k^2 + kT^2
        return k_q
    end

    @testset "Testing Quantum Tillich-Zemor properties" begin
        for n in 4:2:20
            for m in 3:10
                for r in 3:5
                    if m ≥ r && (n - m)*r ≥ m
                        c = TillichZemor(n, m, r)
                        stab = parity_checks(c)
                        nₛ, kₛ = code_n(stab), code_k(stab)
                        H = stab_to_gf2(stab)
                        mat = matrix(GF(2), H)
                        computed_rank = rank(mat)
                        @test computed_rank == nₛ - kₛ
                        @test stab_looks_good(stab, remove_redundant_rows=true)
                        # test the derivation of [[N, K, _ ]] formules for these novel codes.
                        @test code_n(c) == nₛ && code_k(c) == kₛ == _theoretical_code_k(c)
                    end
                end
            end
        end
    end

    rng = MersenneTwister()
    @testset "Testing random Quantum Tillich-Zemor properties" begin
        for n in 4:2:20
            for m in 3:10
                for r in 3:5
                    if m ≥ r && (n - m)*r ≥ m
                        c = random_TillichZemor_code(rng, n, m, r)
                        stab = parity_checks(c)
                        nₛ, kₛ = code_n(stab), code_k(stab)
                        H = stab_to_gf2(stab)
                        mat = matrix(GF(2), H)
                        computed_rank = rank(mat)
                        @test computed_rank == nₛ - kₛ
                        @test stab_looks_good(stab, remove_redundant_rows=true)
                        @test code_n(c) == nₛ && code_k(c) == kₛ
                    end
                end
            end
        end
    end
end
