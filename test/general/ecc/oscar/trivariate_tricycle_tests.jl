@testset "ECC Trivariate Tricycle Code" begin
    using Oscar
    using QECCore
    import HiGHS
    import JuMP
    using Nemo: matrix, GF
    using QuantumClifford: stab_looks_good, stab_to_gf2
    using QuantumClifford.ECC

    @testset "Trivariate Tricycle Codes" begin
        F2 = GF(2)
        R, (x, y, z) = polynomial_ring(F2, [:x, :y, :z])
        # Tables III–VI of https://arxiv.org/abs/2508.08191v1. The three
        # Table I codes (72, 180 and 432 qubits) also appear in Table V.
        # A missing distance skips the MIP for that row.
        table_iii = [
            # n , k , d, l, m, p, A         , B        ,   C
            (36 , 3 , 3, 3, 2, 2, 1 + x*y*z , 1 + x^2*z, 1 + x^2*y    ),
            (48 , 3 , 4, 4, 2, 2, 1 + x     , 1 + x*z  , 1 + x*y      ),
            (54 , 3 , 4, 3, 3, 2, 1 + y*z   , 1 + x*z  , 1 + x*y*z    ),
            (60 , 3 , 4, 5, 2, 2, 1 + x*z   , 1 + x*y  , 1 + x*y*z    ),
            (90 , 3 , 5, 5, 3, 2, 1 + x     , 1 + x*y  , 1 + x^2*y^2*z),
        ]

        table_iv = [
            # n  , k  , d, l, m, p, A                             , B             , C
            (36  , 6  , 2, 3, 2, 2, (1 +       z)*(1 + x        ) , 1 + x         , 1 + x*y*z       ),
            (48  , 6  , 2, 4, 2, 2, (1 + x^2*y*z)*(1 + x*z      ) , 1 + x^3       , 1 + x^3*y*z     ),
            (54  , 9  , 2, 3, 3, 2, (1 +       z)*(1 + y        ) , 1 + x*y*z     , 1 + x^2*y^2     ),
            (108 , 6  , 2, 4, 3, 3, (1 + x^2    )*(1 + x*z      ) , 1 + x^2*y^2   , 1 + x^2*y^2*z^2 ),
            (108 , 18 , 2, 4, 3, 3, (1 + x^2    )*(1 + x*y^2*z^2) , 1 + x^2*y^2*z , 1 + x^2*y^2*z   ),
        ]

        table_v = [
            # n  , k , d      ,  l, m, p, A                          , B                          ,   C
            (36  , 6 , 4      ,  3, 2, 2, 1 + x         + x^2*z      , 1 + x*y       + x^2*y      , 1 + x*y*z       + x^2        ),
            (72  , 6 , 6      ,  4, 3, 2, 1 + y         + x*y^2      , 1 + y*z       + x^2*y^2    , 1 + x*y^2*z     + x^2*y      ),
            # This 81-qubit example uses 1 + z + z*x, unlike the printed 1 + z + x.
            (81  , 6 , nothing,  3, 3, 3, 1 + x         + x*y        , 1 + y         + y*z        , 1 + z           + z*x        ),
            (126 , 6 , nothing,  7, 3, 2, 1 + y^2       + x^4*y      , 1 + x*y       + x^4*y^2*z  , 1 + x^2*y*z     + x^2*y^2    ),
            (135 , 12, nothing,  5, 3, 3, 1 + x         + x^3*y^2    , 1 + x*z^2     + x^2*y*z    , 1 + x*y^2*z     + x^2*y*z    ),
            (180 , 12, nothing,  5, 4, 3, 1 + x^2*y^3*z + x^4*y      , 1 + x^3       + x^4*z^2    , 1 + x^3*y^3     + x^4*y*z^2  ),
            (288 , 6 , nothing,  8, 4, 3, 1 + y*z       + x^7*y*z^2  , 1 + x^2*y*z   + x^5*z^2    , 1 + x^2*y^3*z   + x^6*y^2*z^2),
            (432 , 12, nothing,  6, 6, 4, 1 + x*y*z^3   + x^3*y^4*z^2, 1 + x^3*y*z^2 + x^3*y^2*z^3, 1 + x^4*y^3*z^3 + x^5*z^2    ),
            (588 , 9 , nothing,  7, 7, 4, 1 + y*z       + x^3*y^2*z  , 1 + x*y^4*z   + x^4*y^4*z^2, 1 + x^2*y^2*z   + x^2*y^4    ),
            (648 , 6 , nothing,  6, 6, 6, 1 + x*z^4     + x^3*y*z^4  , 1 + x*y^4*z   + x^5*y*z^5  , 1 + x^2*y*z^2   + x^2*y^2*z^3),
            (648 , 12, nothing,  6, 6, 6, 1 + x         + x^4*z      , 1 + y         + x*y*z^4    , 1 + z           + x^3*y^2*z  ),
            (735 , 18, nothing,  7, 7, 5, 1 + y^2       + x^6*y^5    , 1 + x^2*y*z   + x^2*y^4*z^3, 1 + x^4*y^5*z^2 + x^5*y      ),
            (840 , 9 , nothing,  8, 7, 5, 1 + y^3*z     + x*y*z^2    , 1 + y^5*z     + x^3*y^4*z  , 1 + x*y^3*z^4   + x^7*y*z    ),
            (1029, 18, nothing,  7, 7, 7, 1 + y^2*z^3   + x^5*y^5*z  , 1 + x^2*y^5*z + x^4*z^5    , 1 + x^4*y^6     + x^5*y^4*z^6),
        ]

        table_vi = [
            # n   , k  , d,  l, m, p, A                       , B                         ,   C
            (108  , 18 , 2,  4, 3, 3, (1 + x^2)*(1 + x*y*z^2) , (1 + x^2)*(1 + x^3*y^2*z) ,  1  + x^2*y^2*z^2      ),
            (108  , 60 , 2,  4, 3, 3, (1 + x^2)*(1 +       z) , (1 + x^2)*(1 + x^2*y*z^2) , (1  + x^2)*(1 + z^2)   )
        ]

        for (n, k, d, l, m, p, A_poly, B_poly, C_poly) in vcat(table_iii, table_iv, table_v, table_vi)
            F2 = GF(2)
            R, (x, y, z) = polynomial_ring(F2, [:x, :y, :z])
            I = ideal(R, [x^l - 1, y^m - 1, z^p - 1])
            S, _ = quo(R, I)
            A = S(A_poly)
            B = S(B_poly)
            C = S(C_poly)
            c = TrivariateTricycle(l, m, p, A, B, C)
            stab = parity_checks(c)
            mat = matrix(GF(2), stab_to_gf2(stab))
            computed_rank = rank(mat)
            @test computed_rank == code_n(c) - code_k(c)
            # A TT code is defined on n = 3*l*m*p data qubits.
            @test code_n(c) == n == code_n(stab) == 3*l*m*p
            @test code_k(c) == k == code_k(stab)
            if !isnothing(d)
                @test distance(c, DistanceMIPAlgorithm(solver=HiGHS)) == d
            end
            @test stab_looks_good(stab, remove_redundant_rows=true) == true
            @test iszero(mod.(metacheck_matrix_z(c)*parity_matrix_z(c), 2))
            Hx = parity_matrix_x(c)
            Hz = parity_matrix_z(c)
            Mz = metacheck_matrix_z(c)
            @test Hz != Mz
            @test Hx != Mz
            @test Hx != Hz
            c = MultivariateMulticycle([l,m, p], [A, B, C])
            stab = parity_checks(c)
            mat = matrix(GF(2), stab_to_gf2(stab))
            computed_rank = rank(mat)
            @test computed_rank == code_n(c) - code_k(c)
            # A TT code is defined on n = 3*l*m*p data qubits.
            @test code_n(c) == n == code_n(stab) == 3*l*m*p
            @test code_k(c) == k == code_k(stab)
            @test stab_looks_good(stab, remove_redundant_rows=true) == true
            @test iszero(mod.(metacheck_matrix_z(c)*parity_matrix_z(c), 2))
            Hx = parity_matrix_x(c)
            Hz = parity_matrix_z(c)
            Mz = metacheck_matrix_z(c)
            @test Hz != Mz
            @test Hx != Mz
            @test Hx != Hz
        end
    end

    @testset "Test novel MM code" begin
        l, m, p, r = 4, 3, 3, 3
        R, (w, x, y, z) = polynomial_ring(Native.GF(2), [:w, :x, :y, :z])
        I = ideal(R, [w^l - 1, x^m - 1, y^p - 1, z^r - 1])
        S, _ = quo(R, I)
        A = S((1 + x^2 )*(1 + w*x*y*z^2))
        B = S((1 + x^2)*(1 + w*x^3*y^2*z))
        C = S(1 + w^2*x^2*y^2*z^2)
        D = S(1 + w^3*x^3*y^3*z^3)
        c = MultivariateMulticycle([l, m, p, r], [A, B, C, D])
        stab = parity_checks(c)
        mat = matrix(GF(2), stab_to_gf2(stab))
        computed_rank = rank(mat)
        @test computed_rank == code_n(c) - code_k(c)
        # A MM code is defined on n = 6*l*m*p*r data qubits.
        @test code_n(c) == code_n(stab) == 6*l*m*p*r
        @test code_k(c) == code_k(stab)
        @test stab_looks_good(stab, remove_redundant_rows=true) == true
        Hx = parity_matrix_x(c)
        Hz = parity_matrix_z(c)
        Mx = metacheck_matrix_x(c)
        Mz = metacheck_matrix_z(c)
        @test iszero(mod.(Mz*Hz, 2))
        @test iszero(mod.(Mx*Hx, 2))
        @test Mz != Mx
        @test Hz != Mz
        @test Hx != Mz
        @test Hx != Mx
        @test Hz != Mx
        @test Hx != Hz

        # Haah's cubic code from Appendix B code D of https://arxiv.org/pdf/1904.02703
        # [[1024, 30, 13 ≤ d ≤ 32]]
        L = 8
        R, (x,y,z) = polynomial_ring(Native.GF(2), [:x,:y,:z])
        I = ideal(R, [x^L-1, y^L-1, z^L-1])
        S, _ = quo(R, I)
        A = S(1 + x + y + z)
        B = S(1 + x*y + x*z + y*z)
        c = MultivariateMulticycle([L,L,L], [A,B])
        stab = parity_checks(c)
        mat = matrix(GF(2), stab_to_gf2(stab))
        computed_rank = rank(mat)
        @test computed_rank == code_n(c) - code_k(c)
        @test code_n(c) == code_n(stab) == 1024
        @test code_k(c) == code_k(stab) == 30
        @test stab_looks_good(stab, remove_redundant_rows=true) == true
        # This code is weight-8 limited.
        @test all(sum(parity_matrix_z(c), dims=2) .== 8)
        @test all(sum(parity_matrix_x(c), dims=2) .== 8)
    end
end
