using Test
using QuantumClifford
using QuantumClifford.ECC
using QuantumClifford.ECC: decode, batchdecode
import PyQDecoders
import PyTesseractDecoder
import PythonCall

code = Surface(8, 8)
# Combine single-qubit syndromes to exercise both halves of the CSS decoder.
singles = Matrix{Bool}(permutedims(QuantumClifford.stab_to_gf2(parity_checks(code))))
syndromes = singles[1:2:end, :] .⊻ singles[2:2:end, :]
syndromes .⊻= circshift(syndromes, (11, 0))
vectors = [syndromes[i, :] for i in 1:12]
batches = [syndromes[mod1.(i .+ (1:4), 12), :] for i in eachindex(vectors)]
@test allunique(vectors)

@testset "Concurrent calls to $Decoder" for Decoder in (PyMatchingDecoder, TesseractDecoder, PyBeliefPropDecoder, PyBeliefPropOSDecoder)
    bp = Decoder in (PyBeliefPropDecoder, PyBeliefPropOSDecoder)
    make_decoder() = bp ? Decoder(code; maxiter=1, errorrate=0.015) : Decoder(code)
    reference = make_decoder()
    expected = [copy(decode(reference, v)) for v in vectors]
    expected_batches = [copy(batchdecode(reference, b)) for b in batches]

    decoders = Vector{typeof(reference)}(undef, Threads.nthreads())
    PythonCall.GIL.@unlock begin
        Threads.@threads :static for w in eachindex(decoders)
            decoders[w] = make_decoder()
        end
        @testset "shared = $shared" for shared in (true, false)
            correct = Matrix{Bool}(undef, length(decoders), 30)
            Threads.@threads :static for w in eachindex(decoders)
                decoder = shared ? first(decoders) : decoders[w]
                for j in axes(correct, 2)
                    i = mod1(5w + j, length(vectors))
                    correct[w, j] = if j % 5 == 0
                        batchdecode(decoder, batches[i]) == expected_batches[i]
                    else
                        decode(decoder, vectors[i]) == expected[i]
                    end
                end
            end
            @test all(correct)
        end
    end
end
