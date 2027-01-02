module QuantumCliffordLDPCDecodersExt

import LDPCDecoders
using SparseArrays
using QuantumClifford
using QuantumClifford.ECC
using QECCore
import QuantumClifford.ECC: AbstractSyndromeDecoder, decode, batchdecode, parity_checks

struct BeliefPropDecoder{H,F} <: AbstractSyndromeDecoder # TODO all these decoders have the same fields, maybe we can factor out a common type
    H::H
    faults_matrix::F
    n::Int
    s::Int
    k::Int
    cx::Int
    cz::Int
    bpdecoderx::LDPCDecoders.BeliefPropagationDecoder
    bpdecoderz::LDPCDecoders.BeliefPropagationDecoder
    decode_lock::ReentrantLock
end

struct BitFlipDecoder{H,F} <: AbstractSyndromeDecoder # TODO all these decoders have the same fields, maybe we can factor out a common type
    H::H
    faults_matrix::F
    n::Int
    s::Int
    k::Int
    cx::Int
    cz::Int
    bfdecoderx::LDPCDecoders.BitFlipDecoder
    bfdecoderz::LDPCDecoders.BitFlipDecoder
    decode_lock::ReentrantLock
end

function BeliefPropDecoder(c; errorrate=nothing, maxiter=nothing)
    Hx = parity_matrix_x(c)
    Hz = parity_matrix_z(c)
    H = parity_checks(c)
    s, n = size(H)
    _, _, r = canonicalize!(Base.copy(H), ranks=true)
    k = n - r
    cx = size(Hx, 1)
    cz = size(Hz, 1)
    fm = faults_matrix(H)

    isnothing(errorrate) || 0≤errorrate≤1 || error(lazy"BeliefPropDecoder got an invalid error rate argument. `errorrate` must be in the range [0, 1].")
    errorrate = isnothing(errorrate) ? 0.0 : errorrate
    maxiter = isnothing(maxiter) ? n : maxiter
    bpx = LDPCDecoders.BeliefPropagationDecoder(Hx, errorrate, maxiter)
    bpz = LDPCDecoders.BeliefPropagationDecoder(Hz, errorrate, maxiter)

    return BeliefPropDecoder(H, fm, n, s, k, cx, cz, bpx, bpz, ReentrantLock())
end

function BitFlipDecoder(c; errorrate=nothing, maxiter=nothing)
    Hx = parity_matrix_x(c)
    Hz = parity_matrix_z(c)
    H = parity_checks(c)
    s, n = size(H)
    _, _, r = canonicalize!(Base.copy(H), ranks=true)
    k = n - r
    cx = size(Hx, 1)
    cz = size(Hz, 1)
    fm = faults_matrix(H)

    isnothing(errorrate) || 0≤errorrate≤1 || error(lazy"BitFlipDecoder got an invalid error rate argument. `errorrate` must be in the range [0, 1].")
    errorrate = isnothing(errorrate) ? 0.0 : errorrate
    maxiter = isnothing(maxiter) ? n : maxiter
    bfx = LDPCDecoders.BitFlipDecoder(Hx, errorrate, maxiter)
    bfz = LDPCDecoders.BitFlipDecoder(Hz, errorrate, maxiter)

    return BitFlipDecoder(H, fm, n, s, k, cx, cz, bfx, bfz, ReentrantLock())
end

parity_checks(d::BeliefPropDecoder) = d.H
parity_checks(d::BitFlipDecoder) = d.H

_decoders(d::BeliefPropDecoder) = d.bpdecoderx, d.bpdecoderz
_decoders(d::BitFlipDecoder) = d.bfdecoderx, d.bfdecoderz

# Both guesses alias decoder scratch space. The caller must copy them before unlocking.
function _decode_pair(d, syndrome_sample)
    decoderx, decoderz = _decoders(d)
    guess_z, _ = LDPCDecoders.decode!(decoderx, @view syndrome_sample[1:d.cx])
    guess_x, _ = LDPCDecoders.decode!(decoderz, @view syndrome_sample[d.cx+1:d.cx+d.cz])
    return guess_x, guess_z
end

function decode(d::Union{BeliefPropDecoder, BitFlipDecoder}, syndrome_sample)
    @lock d.decode_lock vcat(_decode_pair(d, syndrome_sample)...)
end

function batchdecode(d::Union{BeliefPropDecoder, BitFlipDecoder}, syndrome_samples)
    samples, s = size(syndrome_samples)
    s == d.s || throw(ArgumentError(lazy"The syndromes given to `batchdecode` have the wrong dimensions. The syndrome length is $(s) while it should be $(d.s)"))
    results = falses(samples, 2d.n)
    for (i, row) in enumerate(eachrow(syndrome_samples))
        @lock d.decode_lock begin
            guess_x, guess_z = _decode_pair(d, row)
            results[i, 1:d.n] = guess_x
            results[i, d.n+1:2d.n] = guess_z
        end
    end
    return results
end

end
