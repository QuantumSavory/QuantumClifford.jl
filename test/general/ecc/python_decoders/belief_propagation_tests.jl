@testset "Python belief propagation with integer parity checks" begin
    using QuantumClifford.ECC
    using QuantumClifford.ECC: decode
    import PyQDecoders, PythonCall

    bb72 = BivariateBicycleViaCirculantMat(6, 6,
        [(:x, 3), (:y, 1), (:y, 2)], [(:y, 3), (:x, 1), (:x, 2)])
    Hx, Hz = parity_matrix_x(bb72), parity_matrix_z(bb72)
    css = CSS(Bool.(Hx), Bool.(Hz))
    @test parity_checks(bb72) == parity_checks(css)

    # A single Y error exercises both the X and Z checks.
    n = code_n(bb72)
    syndrome = comm(parity_checks(bb72), single_y(n, 1))
    @test !iszero(syndrome)

    @testset "$Decoder" for Decoder in (PyBeliefPropDecoder, PyBeliefPropOSDecoder)
        decoder = Decoder(bb72; errorrate=0.01)
        reference = Decoder(css; errorrate=0.01)
        @test decoder.Hx == reference.Hx == Hx
        @test decoder.Hz == reference.Hz == Hz
        @test decoder.nx + decoder.nz == length(syndrome) == 72

        correction = decode(decoder, syndrome)
        @test length(correction) == 2n
        @test correction == decode(reference, syndrome)
        @test isfinite(evaluate_decoder(decoder, CommutationCheckECCSetup(0.01), 100))
    end
end
