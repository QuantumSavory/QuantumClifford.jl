using QuantumClifford.ECC: PyMatchingDecoder, TesseractDecoder, Surface, decode, parity_checks
import PyQDecoders
import PyTesseractDecoder
import PythonCall

@testset "Concurrent reuse of $Decoder" for Decoder in (PyMatchingDecoder, TesseractDecoder)
    code = Surface(3, 3)
    syndrome = zeros(Bool, size(parity_checks(code), 1))

    # The main thread must release the GIL while waiting for Python calls on other threads.
    PythonCall.GIL.@unlock begin
        decoders = Vector{Any}(undef, 4)
        @sync for i in eachindex(decoders)
            Threads.@spawn decoders[i] = Decoder(code)
        end

        decoder = first(decoders)
        expected = decode(decoder, syndrome)
        results = Vector{typeof(expected)}(undef, 32)
        @sync for i in eachindex(results)
            Threads.@spawn results[i] = decode(decoder, syndrome)
        end
        @test all(==(expected), results)
    end
end
