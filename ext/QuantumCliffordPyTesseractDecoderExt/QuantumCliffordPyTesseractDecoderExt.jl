module QuantumCliffordPyTesseractDecoderExt

using PyTesseractDecoder: tesseract, stim, np
using PythonCall
using SparseArrays
using QuantumClifford
using QECCore

import QuantumClifford.ECC
import QuantumClifford.ECC: AbstractSyndromeDecoder, decode, batchdecode, parity_checks

include("../python_decoder.jl")

# based on https://github.com/quantumlib/tesseract-decoder/issues/153
function _dem_from_check_matrices(
    check_matrix::SparseMatrixCSC{Bool, Int},
    observables_matrix::SparseMatrixCSC{Bool, Int},
    priors::AbstractVector{<:Real},
)
    num_detectors, num_errors = size(check_matrix)
    num_observables = size(observables_matrix, 1)

    dem = stim.DetectorErrorModel()

    for error_col in 1:num_errors
        p = priors[error_col]
        targets = PythonCall.Py[]

        for nzidx in nzrange(check_matrix, error_col)
            check_matrix.nzval[nzidx] || continue
            det = check_matrix.rowval[nzidx] - 1
            (0 <= det < num_detectors) || continue
            push!(targets, stim.target_relative_detector_id(det))
        end

        for nzidx in nzrange(observables_matrix, error_col)
            observables_matrix.nzval[nzidx] || continue
            obs = observables_matrix.rowval[nzidx] - 1
            (0 <= obs < num_observables) || continue
            push!(targets, stim.target_logical_observable_id(obs))
        end

        isempty(targets) && continue

        dem.append(stim.DemInstruction(type="error", args=[p], targets=targets))
    end

    return dem
end

function _symptom_to_column_map(
    check_matrix::SparseMatrixCSC{Bool, Int},
    observables_matrix::SparseMatrixCSC{Bool, Int},
)
    num_detectors, num_errors = size(check_matrix)
    num_observables, num_errors2 = size(observables_matrix)
    num_errors == num_errors2 || throw(ArgumentError("check and observable matrices must have the same number of columns"))

    symptom_to_column = Dict{Tuple{Tuple{Vararg{Int}}, Tuple{Vararg{Int}}}, Int}()
    dets = Int[]
    obs = Int[]

    for error_col in 1:num_errors
        empty!(dets)
        empty!(obs)

        for nzidx in nzrange(check_matrix, error_col)
            check_matrix.nzval[nzidx] || continue
            det = check_matrix.rowval[nzidx] - 1
            (0 <= det < num_detectors) || continue
            push!(dets, det)
        end

        for nzidx in nzrange(observables_matrix, error_col)
            observables_matrix.nzval[nzidx] || continue
            o = observables_matrix.rowval[nzidx] - 1
            (0 <= o < num_observables) || continue
            push!(obs, o)
        end

        sort!(dets)
        sort!(obs)
        key = (Tuple(dets), Tuple(obs))
        get!(symptom_to_column, key, error_col)
    end

    return symptom_to_column
end

struct TesseractDecoder <: AbstractSyndromeDecoder
    H
    faults_matrix
    n::Int
    s::Int
    k::Int
    decoder
    error_to_column::Vector{Int}
    nerrors::Int
end

function TesseractDecoder(c; det_beam::Integer=50, priors=nothing, errorrate=nothing)
    H = parity_checks(c)
    s, n = size(H)
    fm = ECC.faults_matrix(H)
    nerrors = 2n

    isnothing(errorrate) || 0 <= errorrate <= 1 || throw(DomainError(errorrate, "`errorrate` must be in the range [0, 1]"))

    prior_vec =
        if !isnothing(priors)
            collect(Float64, priors)
        elseif !isnothing(errorrate)
            fill(Float64(errorrate), nerrors)
        else
            fill(0.0001, nerrors)
        end
    length(prior_vec) == nerrors || throw(DimensionMismatch("expected priors of length $nerrors, got $(length(prior_vec))"))
    for p in prior_vec
        0 <= p <= 1 || throw(DomainError(p, "priors must be in the range [0, 1]"))
    end

    stab = QuantumClifford.stab_to_gf2(H) # [X | Z]
    check_dense = hcat(@view(stab[:, n+1:end]), @view(stab[:, 1:n])) # [Z | X], maps [X_errors; Z_errors] -> syndrome

    check_sparse = sparse(check_dense)
    fm_sparse = sparse(fm)
    symptom_to_column = _symptom_to_column_map(check_sparse, fm_sparse)
    decoder, error_to_column = _with_python_decoder() do
        dem = _dem_from_check_matrices(check_sparse, fm_sparse, prior_vec)
        config = tesseract.TesseractConfig(dem=dem, det_beam=Int(det_beam))
        compiled = config.compile_decoder()
        errors = compiled.errors
        columns = zeros(Int, PythonCall.pyconvert(Int, PythonCall.pybuiltins.len(errors)))
        for i in eachindex(columns)
            sym = errors[i - 1].symptom
            dets = sort(PythonCall.pyconvert(Vector{Int}, sym.detectors))
            obs = sort(PythonCall.pyconvert(Vector{Int}, sym.observables))
            columns[i] = get(symptom_to_column, (Tuple(dets), Tuple(obs)), 0)
        end
        compiled, columns
    end
    any(==(0), error_to_column) && throw(ArgumentError("unable to map some compiled decoder error indices back to original error columns"))

    k = size(fm, 1) ÷ 2
    return TesseractDecoder(H, fm, n, s, k, decoder, error_to_column, nerrors)
end

parity_checks(d::TesseractDecoder) = d.H

function _decode!(guess, d::TesseractDecoder, syndrome_sample)
    idxs = _with_python_decoder() do
        PythonCall.pyconvert(Vector{Int}, d.decoder.decode_to_errors(PythonCall.Py(syndrome_sample).to_numpy()))
    end
    for idx0 in idxs
        (0 <= idx0 < length(d.error_to_column)) || continue
        guess[d.error_to_column[idx0 + 1]] = true
    end
    return guess
end

function decode(d::TesseractDecoder, syndrome_sample)
    _s = length(syndrome_sample)
    d.s == _s || throw(ArgumentError(lazy"The syndrome given to `decode` has the wrong dimensions. The syndrome length is $(_s) while it should be $(d.s)"))
    return _decode!(falses(d.nerrors), d, syndrome_sample)
end

function batchdecode(d::TesseractDecoder, syndrome_samples)
    samples, _s = size(syndrome_samples)
    d.s == _s || throw(ArgumentError(lazy"The syndromes given to `batchdecode` have the wrong dimensions. The syndrome length is $(_s) while it should be $(d.s)"))

    results = falses(samples, d.nerrors)
    for (i, syndrome_sample) in enumerate(eachrow(syndrome_samples))
        _decode!(@view(results[i, :]), d, syndrome_sample)
    end
    return results
end

end
