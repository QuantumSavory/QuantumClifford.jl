@testset "Concatenated CSS parity matrices" begin
    using QuantumClifford.ECC: Concat, CSS, CSSTableDecoder, Shor9, Steane7, Toric,
        code_n, decode, iscss, parity_checks, parity_matrix, parity_matrix_x, parity_matrix_z

    @test iscss(Concat(Steane7(), Steane7())) === true

    cases = (
        (Concat(Shor9(), Steane7()), (17, 63), (45, 63)),
        (Concat(Toric(2, 2), Shor9()), (31, 72), (39, 72)),
        (Concat(CSS(falses(0, 2), Bool[1 1]), Steane7()), (3, 14), (10, 14)),
    )
    for (code, xsize, zsize) in cases
        Hx = parity_matrix_x(code)
        Hz = parity_matrix_z(code)

        @test size(Hx) == xsize
        @test size(Hz) == zsize
        @test eltype(Hx) === Bool
        @test eltype(Hz) === Bool
        @test parity_matrix(code) == parity_matrix(CSS(Hx, Hz))
    end

    @testset "Single-qubit errors in $code" for code in (
        Concat(Steane7(), Steane7()),
        Concat(Shor9(), Steane7()),
        Concat(Toric(2, 2), Shor9()),
    )
        decoder = CSSTableDecoder(code)
        H = parity_checks(decoder)
        generators = canonicalize!(copy(H))
        n = code_n(code)
        for i in 1:n, pauli in (single_x, single_y, single_z)
            err = pauli(n, i)
            guess = decode(decoder, comm(err, H))
            # A degenerate code can have several corrections differing by a stabilizer.
            @test guess !== nothing && generate!(err * PauliOperator(guess), generators) !== nothing
        end
    end
end
