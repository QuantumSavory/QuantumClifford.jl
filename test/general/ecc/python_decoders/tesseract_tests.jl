using QuantumClifford.ECC
using QuantumClifford.ECC: decode, batchdecode
import PyTesseractDecoder

@testset "Tesseract correction columns" begin
    for (code, priors) in (
        (Surface(3, 3), fill(0.02, 26)),
        (Surface(3, 3), [0.0; fill(0.02, 25)]), # first error removed
        (Shor9(), fill(0.02, 18)),             # equivalent Z errors merged
        (S"XI IZ", [0.0, 0.02, 0.02, 0.0]),    # X₁ and Z₂ have no DEM targets
    )
        H = parity_checks(code)
        n = size(H, 2)
        faults = faults_matrix(H)
        decoder = TesseractDecoder(code; priors)
        errors = [op(n, i) for op in (single_x, single_z) for i in 1:n]
        columns = findall(>(0), priors)
        syndromes = stack(e -> comm(e, H), errors[columns]; dims=1)
        @test all(!iszero, eachrow(syndromes))
        guesses = batchdecode(decoder, syndromes)
        for (i, col) in enumerate(columns)
            syndrome = syndromes[i, :]
            guess = decode(decoder, syndrome)
            # Degenerate single-qubit errors can have different physical corrections.
            @test comm(PauliOperator(guess), H) == syndrome
            @test isodd.(faults * guess) == faults[:, col]
            @test guesses[i, :] == guess
        end
    end
end
