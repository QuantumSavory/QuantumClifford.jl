@testset "LDPC decoders support concurrent reuse" begin
    import LDPCDecoders
    using Random: Xoshiro, rand
    using QuantumClifford.ECC: BeliefPropDecoder, BitFlipDecoder, Steane7, batchdecode, decode

    syndromes = [rand(Xoshiro(i), Bool, 6) for i in 1:32]
    for decoder_type in (BeliefPropDecoder, BitFlipDecoder)
        decoder = decoder_type(Steane7(); errorrate=0.1, maxiter=10)
        # Qubit 7 participates in all three checks of each kind. A nonzero
        # Z syndrome calls for an X correction, and conversely for X checks.
        x = decode(decoder, Bool[0, 0, 0, 1, 1, 1])
        z = decode(decoder, Bool[1, 1, 1, 0, 0, 0])
        @test any(!iszero, x[1:7]) && iszero(x[8:14])
        @test iszero(z[1:7]) && any(!iszero, z[8:14])

        expected = decode.(Ref(decoder), syndromes)
        results = Matrix{Any}(undef, 32, length(syndromes))
        @sync for repetition in axes(results, 1), i in eachindex(syndromes)
            Threads.@spawn results[repetition, i] = decode(decoder, syndromes[i])
        end
        @test all(results[repetition, i] == expected[i]
                  for repetition in axes(results, 1), i in eachindex(syndromes))

        batch = stack(syndromes; dims=1)
        guesses = stack(expected; dims=1)
        @test_throws ArgumentError batchdecode(decoder, batch[:, 1:end-1])
        empty_batch = batchdecode(decoder, batch[1:0, :])
        @test empty_batch isa BitMatrix && size(empty_batch) == (0, 14)
        batches = [Threads.@spawn batchdecode(decoder, batch) for _ in 1:32]
        @test all(task -> fetch(task) == guesses, batches)
    end
end
