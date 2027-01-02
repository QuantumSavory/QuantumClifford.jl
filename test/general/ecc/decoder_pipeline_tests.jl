import QuantumClifford.ECC as E

# Exercise the fallback for a decoder that only implements the original interface.
struct GenericFallbackDecoder{H} <: E.AbstractSyndromeDecoder
    H::H
end
E.parity_checks(d::GenericFallbackDecoder) = d.H
E.decode(d::GenericFallbackDecoder, syndrome) = first(syndrome) ? nothing : falses(2size(d.H, 2))

@testset "Decoder buffers" begin
    H = Bool[1 0 0 0; 0 1 0 0; 0 0 1 0; 0 0 0 1; 1 1 1 1]
    classical = E.ClassicalTableDecoder(H)
    @test E.decode!(trues(4), classical, H[:, 1]) == Bool[1,0,0,0]
    @test E.decode!(trues(4), classical, H[:, 4]) == Bool[0,0,0,1]

    @test E.decode(classical, Tuple(H[:, 1])) == Bool[1,0,0,0]
    @test E.decode(classical, UInt8.(H[:, 1])) == Bool[1,0,0,0]
    @test_throws InexactError E.decode(classical, [0,0,0,0,2])
    @test_throws ArgumentError E.decode(classical, [true])

    shared = trues(5)
    @test_throws ArgumentError E.decode!(view(shared, 1:4), classical, shared)
    shared_batch = trues(2, 5)
    @test_throws ArgumentError E.batchdecode!(view(shared_batch, :, 1:4), classical, shared_batch)

    # The X checks have a nonzero correction, but the Z checks miss.
    css = E.CSSTableDecoder(E.Shor9())
    @test E.decode(css, falses(8, 1)) == falses(18)
    partial = Bool[1,0,1,0,1,0,0,0]
    @test any(E.decode(css.tabledecoderx, partial[1:css.cx]))
    @test isnothing(E.decode(css.tabledecoderz, partial[css.cx+1:end]))

    for (decoder, width, missing) in (
        (classical, 4, Bool[0,0,0,0,1]),
        (E.TableDecoder(E.Steane7()), 14, Bool[0,1,0,1,0,0]),
        (css, 18, partial),
        (GenericFallbackDecoder(E.parity_checks(E.Steane7())), 14, Bool[1,0,0,0,0,0]),
    )
        s = length(missing)
        zero_syndrome = falses(s)
        out = trues(width)
        @test isnothing(E.decode(decoder, missing))
        @test isnothing(E.decode!(out, decoder, missing))
        @test all(out)
        @test E.decode!(out, decoder, zero_syndrome) === out
        @test iszero(out)

        syndromes = stack([zero_syndrome, missing], dims=1)
        @test E.batchdecode(decoder, syndromes) == falses(2, width)
        @test size(E.batchdecode(decoder, falses(0, s))) == (0, width)
        for threaded in (false, true)
            results = fill(true, 2, width)
            @test E.batchdecode!(results, decoder, syndromes; threaded) === results
            @test iszero(results)
            empty_results = falses(0, width)
            @test E.batchdecode!(empty_results, decoder, falses(0, s); threaded) === empty_results
        end

        for bad in (0, 1, s+1)
            @test_throws ArgumentError E.decode!(out, decoder, falses(bad))
            @test_throws ArgumentError E.batchdecode(decoder, falses(2, bad))
            @test_throws ArgumentError E.batchdecode!(trues(2, width), decoder, falses(2, bad))
        end
        @test_throws ArgumentError E.decode!(trues(1), decoder, missing)
        @test_throws ArgumentError E.batchdecode!(trues(1, width), decoder, syndromes)
        @test_throws ArgumentError E.batchdecode!(trues(2, 1), decoder, syndromes)
    end
end

function check_allocations(decoder, syndrome, width)
    out = zeros(Bool, width)
    samples = repeat(permutedims(syndrome), 128, 1)
    results = zeros(Bool, 128, width)
    E.decode!(out, decoder, syndrome)
    E.batchdecode!(results, decoder, samples)
    @test (@allocations E.decode!(out, decoder, syndrome)) == 0
    @test (@allocations E.batchdecode!(results, decoder, samples)) == 0
end

@testset "Concurrent table decoding" begin
    code = E.Shor9()
    H = Matrix{Bool}(E.parity_matrix_z(code))
    for (make_decoder, width) in (
        (() -> E.TableDecoder(code), 18),
        (() -> E.CSSTableDecoder(code), 18),
        (() -> E.ClassicalTableDecoder(H), 9),
    )
        reference = make_decoder()
        decoder = make_decoder()
        # Enumerate every syndrome, including misses, on a separate serial decoder.
        s = size(E.parity_checks(decoder), 1)
        syndromes = [isodd(i >> j) for i in 0:2^s-1, j in 0:s-1]
        guesses = [E.decode(reference, row) for row in eachrow(syndromes)]
        expected = stack([something(g, falses(width)) for g in guesses], dims=1)
        @test E.batchdecode(decoder, syndromes) == expected
        @test E.batchdecode(decoder, syndromes; threaded=true) == expected
        check_allocations(decoder, syndromes[2, :], width)

        # Neighbouring rows share words even through a view of a BitMatrix.
        packed = trues(size(expected, 1)+2, width)
        rows = @view packed[2:end-1, :]
        @test E.batchdecode!(rows, decoder, syndromes; threaded=true) === rows
        @test rows == expected
        @test all(packed[[1,end], :])

        tasks = map(1:8) do task
            Threads.@spawn begin
                out = zeros(Bool, width)
                results = Matrix{Bool}(undef, size(expected))
                for iteration in 1:8
                    for i in task:8:length(guesses)
                        row = @view syndromes[i, :]
                        E.decode(decoder, row) == guesses[i] || return false
                        guess = E.decode!(out, decoder, row)
                        guess == guesses[i] || return false
                    end
                    yield()
                    E.batchdecode!(results, decoder, syndromes; threaded=iseven(iteration))
                    results == expected || return false
                end
                return true
            end
        end
        @test all(fetch.(tasks))
    end
end
