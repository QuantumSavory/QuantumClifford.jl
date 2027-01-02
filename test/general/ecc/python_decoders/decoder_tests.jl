@testset "ECC Python decoders" begin
    using Test
    using QuantumClifford
    using QuantumClifford.ECC

    import PyQDecoders
    import PyTesseractDecoder

    include("../generic/test_ecc_base.jl")

    @testset "Specialized batch decoding" begin
        using QuantumClifford.ECC: batchdecode, batchdecode!, decode, decode!

        code = Surface(3, 3)
        samples = zeros(Bool, 2, code_s(code))
        samples[2, :] = comm(single_y(code_n(code), 1), parity_checks(code))
        for decoder in (PyMatchingDecoder(code), TesseractDecoder(code))
            @test which(batchdecode, (typeof(decoder), typeof(samples))).module === parentmodule(typeof(decoder))
            expected = batchdecode(decoder, samples)
            results = trues(2, 2code_n(code))
            @test batchdecode!(results, decoder, samples) === results
            @test results == expected
            @test decode!(trues(2code_n(code)), decoder, samples[2, :]) == decode(decoder, samples[2, :])
        end
    end

    @testset "belief prop decoders, good for sparse codes" begin
        codes = vcat(LP04, LP118, test_gb_codes, other_lifted_product_codes)

        noise = 0.001

        setups = [
            CommutationCheckECCSetup(noise),
            NaiveSyndromeECCSetup(noise, 0),
            ShorSyndromeECCSetup(noise, 0),
        ]

        for c in codes
            for s in setups
                for d in [c -> PyBeliefPropOSDecoder(c, maxiter=2)]
                    nsamples = 10000
                    if true
                        @test_broken false # TODO these are too slow to test in CI
                        continue
                    end
                    e = evaluate_decoder(d(c), s, nsamples)
                    # @show c
                    # @show s
                    # @show e
                    @test max(e...) <= noise
                end
            end
        end
    end

    @testset "Batched Python decoding" begin
        using QuantumClifford.ECC: decode, batchdecode
        code = Surface(3, 4)
        syndromes = Matrix{Bool}(permutedims(QuantumClifford.stab_to_gf2(parity_checks(code))))
        function allocations(d, input)
            batchdecode(d, input)
            minimum((@allocations batchdecode(d, input)) for _ in 1:3)
        end
        for decoder in (PyBeliefPropDecoder, PyBeliefPropOSDecoder, PyMatchingDecoder)
            matching = decoder === PyMatchingDecoder
            d = matching ? decoder(code) : decoder(code; errorrate=0.01)
            expected = stack(row -> decode(d, row), eachrow(syndromes); dims=1)
            @test !iszero(expected)
            guesses = batchdecode(d, syndromes)
            @test guesses isa (matching ? Matrix{UInt8} : BitMatrix)
            @test guesses == expected
            @test batchdecode(d, BitMatrix(syndromes)) == expected
            @test batchdecode(d, UInt8.(syndromes)) == expected
            rows = [3, 1, 2]
            @test batchdecode(d, view(syndromes, rows, :)) == expected[rows, :]
            @test batchdecode(d, syndromes[1:0, :]) == expected[1:0, :]
            if !matching
                @test_throws ArgumentError batchdecode(d, syndromes[:, 1:end-1])
            end

            # Allow for small variations in PythonCall bookkeeping between batches.
            small = allocations(d, syndromes)
            large = allocations(d, repeat(syndromes, 8, 1))
            @test large <= small + size(syndromes, 1)
        end
    end

    @testset "matching decoder, good as long as column weight of the code is limited" begin
        codes = [
                 Toric(8,8),
                 Toric(9,9),
                 Surface(8,8),
                 Surface(9,9)
                ]

        noise = 0.01

        setups = [
                  CommutationCheckECCSetup(noise),
                  NaiveSyndromeECCSetup(noise, 0),
                  ShorSyndromeECCSetup(noise, 0),
                 ]

        for c in codes
            for s in setups
                e = evaluate_decoder(PyMatchingDecoder(c), s, 10000)
                #@show c
                #@show s
                #@show e
                @test max(e...) < noise/5
            end
        end
    end

    @testset "tesseract decoder (tesseract-decoder via PyTesseractDecoder)" begin
        codes = [
            Surface(8, 8),
            Toric(8, 8),
        ]

        noise = 0.02
        setups = [
            CommutationCheckECCSetup(noise),
        ]

        for c in codes
            Hstab = parity_checks(c)
            stab = QuantumClifford.stab_to_gf2(Hstab) # [X | Z]
            s, n2 = size(stab)
            n = n2 ÷ 2
            check_dense = hcat(@view(stab[:, n+1:end]), @view(stab[:, 1:n])) # [Z | X]

            d = TesseractDecoder(c; errorrate=noise, det_beam=50)

            # Basic consistency: the returned error guess matches the input syndrome.
            for col in 1:min(20, 2n)
                syndrome = @view check_dense[:, col]
                guess = QuantumClifford.ECC.decode(d, syndrome)
                predicted_syndrome = falses(s)
                for j in findall(guess)
                    predicted_syndrome .⊻= @view check_dense[:, j]
                end
                @test predicted_syndrome == syndrome
            end

            for setup in setups
                e = evaluate_decoder(d, setup, 2000)
                @test max(e...) <= 0.2/20
            end
        end
    end
end
