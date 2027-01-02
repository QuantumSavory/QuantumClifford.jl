@testset "ECC 2BGA from a small group and its presentation" begin
    import Hecke, Oscar
    using Hecke: GF, basis, gens, group_algebra, order
    using QuantumClifford.ECC: code_k, code_n, parity_matrix_x, parity_matrix_z,
        two_block_group_algebra_code, twobga_from_fp_group

    function ordered_checks(G, s, r, A, code)
        @test (order(G), order(s), order(r)) == (36, 4, 9)
        @test s^-1*r*s == r^-1
        @test (code_n(code), code_k(code)) == (72, 8)
        X, Z = parity_matrix_x(code), parity_matrix_z(code)
        @test size(X) == size(Z) == (36, 72)
        @test iszero(mod.(X * Z', 2))

        # Use the same normal forms for the rows and both blocks of qubits.
        elements = basis(A)
        p = [findfirst(==(A(s^i*r^j)), elements) for i in 0:3 for j in 0:8]
        @test isperm(p)
        cols = [p; p .+ 36]
        return X[p, cols], Z[p, cols]
    end

    # Lin and Pryadko, Table I, fourth block, [[72, 8, 9]].
    G = Hecke.small_group(36, 1; DB=Hecke.DefaultSmallGroupDB())
    s, r = gens(G)
    A = group_algebra(GF(2), G)
    x, y = A(s), A(r)
    c = two_block_group_algebra_code(1 + x + y + x*y^6, 1 + x^2*y + x^2*y^6 + y^2)
    Xdb, Zdb = ordered_checks(G, s, r, A, c)

    F = Oscar.free_group(["s", "r"])
    s, r = gens(F)
    H, = Oscar.quo(F, [s^4, r^9, s^-1*r*s*r])
    s, r = gens(H)
    B = group_algebra(GF(2), H)
    a = [one(H), s, r, s*r^6]
    b = [one(H), s^2*r, s^2*r^6, r^2]
    d = twobga_from_fp_group(a, b, B)
    Xfp, Zfp = ordered_checks(H, s, r, B, d)

    @test Xdb == Xfp
    @test Zdb == Zfp
end
