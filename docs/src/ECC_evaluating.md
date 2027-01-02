# [Evaluating an ECC code and decoders](@id ecc_evaluating)

```@meta
DocTestSetup = quote
    using QuantumClifford
    using QuantumClifford.ECC
end
CurrentModule = QuantumClifford.ECC
```

!!! warning "The documentation is incomplete"
    While waiting for a better documentation than the small example below, consider looking into [`evaluate_decoder`](@ref), [`TableDecoder`](@ref), [`BeliefPropDecoder`](@ref), [`PyBeliefPropDecoder`](@ref), [`PyMatchingDecoder`](@ref), [`CommutationCheckECCSetup`](@ref), [`NaiveSyndromeECCSetup`](@ref), [`ShorSyndromeECCSetup`](@ref)

This is a quick and durty example on how to use some of the decoders.

A function to plot the results of 

```@example decoderexample
using CairoMakie

function make_decoder_figure(phys_errors, results, title="")
    minlim = min(minimum(phys_errors),minimum(results[results.!=0]))
    maxlim = min(1, max(maximum(phys_errors),maximum(results[results.!=0])))

    fresults = copy(results)
    fresults[results.==0] .= NaN

    f = Figure()
    a = Axis(f[1,1],
        xscale=log10, yscale=log10,
        limits=(minlim,maxlim,minlim,maxlim),
        aspect=DataAspect(),
        xlabel="physical error rate",
        ylabel="logical error rate",
        title=title)
    lines!(a, [minlim,maxlim],[minlim,maxlim], color=:black)
    for (i,sresults) in enumerate(eachslice(fresults, dims=1))
        scatter!(a, phys_errors, sresults[:,1], marker=:+, color=Cycled(i))
        scatter!(a, phys_errors, sresults[:,2], marker=:x, color=Cycled(i))
    end
    f
end
```

Testing out a lookup table decoder on a small code.

```@example decoderexample
using QuantumClifford
using QuantumClifford.ECC

mem_errors = 0.001:0.0005:0.01
codes = [Shor9()]
results = zeros(length(codes), length(mem_errors), 2)

for (ic, c) in pairs(codes)
    for (i,m) in pairs(mem_errors)
        setup = CommutationCheckECCSetup(m)
        decoder = TableDecoder(c)
        r = evaluate_decoder(decoder, setup, 10000)
        results[ic,i,:] .= r
    end
end

make_decoder_figure(mem_errors, results, "Shor's code with a lookup table decoder")
```

Testing out the toric code with a decoder provided by the python package `pymatching` (provided in julia by the meta package `PyQDecoders.jl`).

```@example decoderexample
import PyQDecoders

mem_errors = 0.001:0.005:0.1
codes = [Toric(4,4), Toric(6,6)]
results = zeros(length(codes), length(mem_errors), 2)

for (ic, c) in pairs(codes)
    for (i,m) in pairs(mem_errors)
        setup = ShorSyndromeECCSetup(m, 0)
        decoder = PyMatchingDecoder(c)
        r = evaluate_decoder(decoder, setup, 1000)
        results[ic,i,:] .= r
    end
end

make_decoder_figure(mem_errors, results, "Toric code with a MWPM decoder")
```

## Reusing correction buffers

Use [`decode!`](@ref) for one syndrome or [`batchdecode!`](@ref) for a matrix
with one syndrome per row. For a quantum code, the first `n` entries of each
correction record X errors and the last `n` record Z errors.

```@example buffers
using QuantumClifford.ECC: Shor9, CSSTableDecoder, code_n, code_s, decode!, batchdecode!

code = Shor9()
decoder = CSSTableDecoder(code)
syndromes = zeros(Bool, 128, code_s(code))
corrections = zeros(Bool, 128, 2code_n(code))

guess = decode!(view(corrections, 1, :), decoder, view(syndromes, 1, :))
batchdecode!(corrections, decoder, syndromes; threaded=true)
nothing # hide
```

Check for `nothing` before using a scalar result. A failed lookup leaves that
buffer unchanged. Batch decoding clears the entire row on a miss, so the row
alone cannot distinguish a miss from a zero correction.

Table decoders can be shared by tasks with separate output buffers. Use a
`Matrix{Bool}` for parallel row writes. Packed outputs and views are written
serially. Other decoders may allocate intermediate results.

## Calling Python decoders from Julia threads

PythonCall normally holds Python's global interpreter lock (GIL) on the main thread.
For concurrent calls, release the GIL from Julia's main task for the entire
parallel region, including the wait for workers. Run this example with
`julia --threads=4,1`. The `:static` schedule keeps each worker on one OS thread
while it holds the GIL.

```julia
using QuantumClifford.ECC: Surface, PyMatchingDecoder, code_s, decode
import PyQDecoders, PythonCall

code = Surface(3, 3)
decoder = PyMatchingDecoder(code)
syndromes = [rand(Bool, code_s(code)) for _ in 1:8]
guesses = Vector{Vector{Bool}}(undef, length(syndromes))

PythonCall.GIL.@unlock begin
    Threads.@threads :static for i in eachindex(syndromes)
        guesses[i] = decode(decoder, syndromes[i])
    end
end
```

The Python decoders take a shared Julia lock before acquiring the GIL internally,
even across different instances. This keeps workers waiting in Julia where they
can cooperate with garbage collection. Holding the GIL while waiting for that
lock or for a worker can deadlock. Avoid wrapping worker calls in `GIL.@lock`
or mixing them with unrelated Python calls or callbacks.
