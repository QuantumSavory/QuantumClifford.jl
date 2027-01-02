@testset "ECC 2BGA codes from Hecke's small groups (Lin and Pryadko, Table I)" begin
    import Hecke
    using Hecke: GF, gens, group_algebra, order
    using QuantumClifford: check_allrowscommute
    using QuantumClifford.ECC: code_n, code_k, parity_checks, two_block_group_algebra_code

    function check_code(a, b, n, k)
        c = two_block_group_algebra_code(a, b)
        @test (code_n(c), code_k(c)) == (n, k)
        @test check_allrowscommute(parity_checks(c))
    end

    function small_group_algebra(n, id)
        G = Hecke.small_group(n, id; DB=Hecke.DefaultSmallGroupDB())
        @test order(G) == n
        return group_algebra(GF(2), G), gens(G)
    end

    @testset "Cyclic groups" begin
        for (n, id, a, b, k) in [
            (36, 2, [0, 28], [0, 9, 18, 12, 29, 14], 8),
            (27, 1, [0, 1, 3, 7], [0, 1, 12, 19], 6),
            (30, 4, [0, 10, 6, 13], [0, 25, 16, 12], 6),
            (35, 1, [0, 15, 16, 18], [0, 1, 24, 27], 8),
            (36, 2, [0, 9, 28, 31], [0, 1, 21, 34], 8),
            (36, 2, [0, 9, 28, 13], [0, 1, 3, 22], 10),
        ]
            A, generators = small_group_algebra(n, id)
            r = prod(generators)
            @test order(r) == n
            check_code(sum(A(r^i) for i in a), sum(A(r^i) for i in b), 2n, k)
        end
    end

    @testset "Nonabelian groups" begin
        A, (s, r) = small_group_algebra(36, 1)
        @test (order(s), order(r)) == (4, 9)
        @test s^-1*r*s == r^-1
        s, r = A(s), A(r)
        check_code(1 + s + r + s*r^6, 1 + s^2*r + s^2*r^6 + r^2, 72, 8)

        A, (r, s) = small_group_algebra(40, 1)
        @test (order(s), order(r)) == (5, 8)
        @test r^-1*s*r == s^-1
        s, r = A(s), A(r)
        check_code(1 + r + s + s^3*r^5, 1 + r^2 + s*r^4 + s^3*r^2, 80, 8)

        A, (s, x, y) = small_group_algebra(48, 13)
        r = x*y
        @test (order(s), order(r)) == (4, 12)
        @test s^-1*r*s == r^-1
        s, r = A(s), A(r)
        check_code(1 + s + r^9 + s*r, 1 + s^2*r^9 + r^7 + r^2, 96, 10)

        A, (s, x, y) = small_group_algebra(48, 5)
        r = x*y
        @test (order(s), order(r)) == (2, 24)
        @test order(r*s) == 8
        s, r = A(s), A(r)
        check_code(1 + s + r^9 + s*r^13, 1 + r^9 + s*r^18 + r^7, 96, 11)

        A, (r, x, y) = small_group_algebra(48, 9)
        s = x*y
        @test (order(s), order(r)) == (6, 8)
        @test r^-1*s*r == s^-1
        s, r = A(s), A(r)
        check_code(1 + r + s^3*r^2 + s^2*r^3, 1 + r + s^4*r^6 + s^5*r^3, 96, 12)
    end
end
