module QuantumCliffordPyQDecodersExt

using PyQDecoders: np, sps, ldpc, pm
using PythonCall
using SparseArrays
using QuantumClifford
using QuantumClifford.ECC
using QECCore
import QuantumClifford.ECC: AbstractSyndromeDecoder, decode, batchdecode, parity_checks

include("../python_decoder.jl")

abstract type PyBP <: AbstractSyndromeDecoder end

struct PyBeliefPropDecoder{H} <: PyBP # TODO all these decoders have the same fields, maybe we can factor out a common type
    code
    H::H
    Hx
    Hz
    nx::Int
    nz::Int
    faults_matrix
    pyx::Py
    pyz::Py
end

struct PyBeliefPropOSDecoder{H} <: PyBP # TODO all these decoders have the same fields, maybe we can factor out a common type
    code
    H::H
    Hx
    Hz
    nx::Int
    nz::Int
    faults_matrix
    pyx::Py
    pyz::Py
end

function PyBeliefPropDecoder(c; maxiter=nothing, bpmethod=nothing, errorrate=nothing)
    Hx = reinterpret(UInt8,collect(parity_matrix_x(c)))
    Hz = reinterpret(UInt8,collect(parity_matrix_z(c)))
    H = parity_checks(c)
    fm = faults_matrix(c)
    max_iter=isnothing(maxiter) ? 0 : maxiter
    bpmethod ∈ (nothing, :productsum, :minsum) || error(lazy"PyBeliefPropDecoder got an unknown belief propagation method argument. `bpmethod` must be one of :productsum, :minsum.")
    bp_method = get(Dict(:productsum => "product_sum", :minsum => "minimum_sum"), bpmethod, "minimum_sum")
    isnothing(errorrate) || 0≤errorrate≤1 || error(lazy"PyBeliefPropDecoder got an invalid error rate argument. `errorrate` must be in the range [0, 1].")
    pyx, pyz = _with_python_decoder() do
        error_rate = isnothing(errorrate) ? PythonCall.Py(0.0001) : errorrate
        (
            ldpc.BpDecoder(np.array(Hx); max_iter, bp_method, error_rate),
            ldpc.BpDecoder(np.array(Hz); max_iter, bp_method, error_rate),
        )
    end
    return PyBeliefPropDecoder(c, H, Hx, Hz, size(Hx, 1), size(Hz, 1), fm, pyx, pyz)
end

function PyBeliefPropOSDecoder(c; maxiter=nothing, bpmethod=nothing, errorrate=nothing, osdmethod=nothing, osdorder=0)
    Hx = reinterpret(UInt8,collect(parity_matrix_x(c)))
    Hz = reinterpret(UInt8,collect(parity_matrix_z(c)))
    H = parity_checks(c)
    fm = faults_matrix(c)
    max_iter=isnothing(maxiter) ? 0 : maxiter
    bpmethod ∈ (nothing, :productsum, :minsum) || error(lazy"PyBeliefPropOSDecoder got an unknown belief propagation method argument. `bpmethod` must be one of :productsum, :minsum.")
    bp_method = get(Dict(:productsum => "product_sum", :minsum => "minimum_sum"), bpmethod, "minimum_sum")
    isnothing(errorrate) || 0≤errorrate≤1 || error(lazy"PyBeliefPropOSDecoder got an invalid error rate argument. `errorrate` must be in the range [0, 1].")
    isnothing(osdmethod) || osdmethod ∈ (:zeroorder, :exhaustive, :combinationsweep) || error(lazy"PyBeliefPropOSDecoder got an unknown OSD method argument. `osdmethod` must be one of :zeroorder, :exhaustive, :combinationsweep.")
    osd_method = get(Dict(:zeroorder => "OSD_0", :exhaustive => "OSD_E", :combinationsweep => "OSD_CS"), osdmethod, 0)
    osdorder≥0 || error(lazy"PyBeliefPropOSDecoder got an invalid OSD order argument. `osdorder` must be ≥0.")
    osd_order = osdorder
    pyx, pyz = _with_python_decoder() do
        error_rate = isnothing(errorrate) ? PythonCall.Py(0.0001) : errorrate
        (
            ldpc.BpOsdDecoder(np.array(Hx); max_iter, bp_method, error_rate, osd_method, osd_order),
            ldpc.BpOsdDecoder(np.array(Hz); max_iter, bp_method, error_rate, osd_method, osd_order),
        )
    end
    return PyBeliefPropOSDecoder(c, H, Hx, Hz, size(Hx, 1), size(Hz, 1), fm, pyx, pyz)
end

parity_checks(d::PyBP) = d.H

struct PyMatchingDecoder{H} <: AbstractSyndromeDecoder # TODO all these decoders have the same fields, maybe we can factor out a common type
    code
    H::H
    Hx
    Hz
    nx::Int
    nz::Int
    faults_matrix
    pyx::Py
    pyz::Py
end

function PyMatchingDecoder(c; weights=nothing)
    Hx = parity_matrix_x(c) |> collect # TODO keep these sparse
    Hz = parity_matrix_z(c) |> collect
    H = parity_checks(c)
    fm = faults_matrix(c)
    pyx, pyz = _with_python_decoder() do
        if isnothing(weights)
            (pm.Matching.from_check_matrix(Hx), pm.Matching.from_check_matrix(Hz))
        else
            (
                pm.Matching.from_check_matrix(Hx, weights=weights),
                pm.Matching.from_check_matrix(Hz, weights=weights),
            )
        end
    end
    return PyMatchingDecoder(c, H, Hx, Hz, size(Hx, 1), size(Hz, 1), fm, pyx, pyz)
end

parity_checks(d::PyMatchingDecoder) = d.H

function decode(d::Union{PyBP, PyMatchingDecoder}, syndrome_sample)
    row_x = @view syndrome_sample[1:d.nx] # TODO figure out a lower-overhead way to move data to python (and make sure the ecc wiki still works after that change -- a lot of the cruft here is because of rare crashes when running the wiki evaluator)
    row_z = @view syndrome_sample[d.nx+1:end]
    return _with_python_decoder() do
        guess_z_errors = PythonCall.PyArray(d.pyx.decode(PythonCall.Py(row_x).to_numpy()))
        guess_x_errors = PythonCall.PyArray(d.pyz.decode(PythonCall.Py(row_z).to_numpy()))
        vcat(guess_x_errors, guess_z_errors)
    end
end

function _syndrome_views(d, syndrome_samples)
    # PythonCall can share strided matrices, but packed bits and indexed
    # views need a dense buffer for NumPy.
    rows = syndrome_samples isa StridedMatrix ? syndrome_samples : Matrix(syndrome_samples)
    return @view(rows[:, 1:d.nx]), @view(rows[:, d.nx+1:end])
end

# Python ldpc decodes one syndrome at a time. Stream its guesses into one
# NumPy array per half so only the batch crosses the Julia/Python boundary.
function _decode_rows(decoder, rows, dtype)
    guesses = pybuiltins.map(decoder.decode, np.asarray(rows))
    return PyArray{Bool,2}(np.fromiter(guesses, dtype, size(rows, 1)))
end

function batchdecode(d::PyBP, syndrome_samples)
    s, n = size(d.H)
    samples, cols = size(syndrome_samples)
    cols == s || throw(ArgumentError(lazy"The syndromes given to `batchdecode` have the wrong dimensions. The syndrome length is $(cols) while it should be $(s)"))
    results = falses(samples, 2n)
    row_x, row_z = _syndrome_views(d, syndrome_samples)
    _with_python_decoder() do
        dtype = np.dtype((np.bool_, (n,)))
        results[:, n+1:2n] = _decode_rows(d.pyx, row_x, dtype)
        results[:, 1:n] = _decode_rows(d.pyz, row_z, dtype)
    end
    return results
end

function batchdecode(d::PyMatchingDecoder, syndrome_samples)
    row_x, row_z = _syndrome_views(d, syndrome_samples)
    return _with_python_decoder() do
        guess_z_errors = PythonCall.PyArray(d.pyx.decode_batch(row_x))
        guess_x_errors = PythonCall.PyArray(d.pyz.decode_batch(row_z))
        hcat(guess_x_errors, guess_z_errors)
    end
end

end
