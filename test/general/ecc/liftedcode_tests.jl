@testset "ECC LiftedCode" begin
    using Hecke
    using Hecke: group_algebra, GF, abelian_group, gens, one, representation_matrix
    using QuantumClifford.ECC: LiftedCode, code_k, code_n, code_s, parity_matrix

    l = 12; GA = group_algebra(GF(2), abelian_group(l)); x = gens(GA)[]
    B = reshape([1 + x + x^3 + x^6], (1, 1))
    c = LiftedCode(B, repr = representation_matrix)
    @test_nowarn parity_matrix(c)
    @test_nowarn code_n(c)
    @test_nowarn code_k(c)
    @test_nowarn code_s(c)

    shifts = [0 0 0 0; 0 1 2 5; 0 6 3 1]
    l = 3
    G = abelian_group(l)
    GA = group_algebra(GF(2), G)
    g = only(gens(G))
    a = only(gens(GA))

    from_shifts = LiftedCode(shifts, l)
    from_group = LiftedCode(map(i -> i * g, shifts); GA)
    from_algebra = LiftedCode(map(i -> a^i, shifts))
    H = @test_nowarn parity_matrix(from_shifts)
    @test H == parity_matrix(from_group) == parity_matrix(from_algebra)
    @test_nowarn code_n(from_shifts)
    @test_nowarn code_k(from_shifts)
    @test_nowarn code_s(from_shifts)
end
