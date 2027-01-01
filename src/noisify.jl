"""
$TYPEDEF

Configure the noise channels used by [`noisify`](@ref). Omitted keywords default
to `nothing`, which disables noise at that location. `CircuitNoise(noise)`
sets all channels to `noise`, including idle noise.

$TYPEDFIELDS
"""
struct CircuitNoise
    """Noise applied before a single-qubit gate."""
    single_qubit::Union{AbstractNoise,Nothing}
    """Noise applied before a two-qubit gate."""
    two_qubit::Union{AbstractNoise,Nothing}
    """
    Noise applied once per idle step to each qubit in `1:n`, where `n` is the
    largest index used by an operation that takes a step. Higher qubit indices
    are ignored even if the register is larger.
    """
    idle_noise::Union{AbstractNoise,Nothing}
    """Noise applied before a measurement."""
    measurement::Union{AbstractNoise,Nothing}
    """Noise applied after a reset."""
    reset::Union{AbstractNoise,Nothing}
end

function CircuitNoise(;
    single_qubit::Union{AbstractNoise,Nothing} = nothing,
    two_qubit::Union{AbstractNoise,Nothing} = nothing,
    idle_noise::Union{AbstractNoise,Nothing} = nothing,
    measurement::Union{AbstractNoise,Nothing} = nothing,
    reset::Union{AbstractNoise,Nothing} = nothing
)
    return CircuitNoise(single_qubit, two_qubit, idle_noise, measurement, reset)
end

CircuitNoise(noise::AbstractNoise) = CircuitNoise(
    single_qubit = noise,
    two_qubit    = noise,
    idle_noise   = noise,
    measurement  = noise,
    reset = noise
)


"""
    is_terminal_op(op)

Determine whether an operation should remain at the end of the
circuit, after all final idle noise has been inserted.
"""
is_terminal_op(op) = false
is_terminal_op(::VerifyOp) = true

"""
    skip_idling_noise(op)

Determine whether an operation should be excluded from circuit
time-step scheduling during idle-noise insertion.

Operations returning `true` are ignored when inferring the circuit width
and advancing time steps. They need no `affectedqubits` method.
"""
skip_idling_noise(op) = false
skip_idling_noise(op::VerifyOp) = true
skip_idling_noise(op::ClassicalXOR) = true
skip_idling_noise(op::AbstractNoiseOp) = true
skip_idling_noise(op::NoisyGate) = false

function append_idle_noise!(output, q::Int, idle_noise::AbstractNoise)
    push!(output, NoiseOp(idle_noise, (q,)))
end

insert_idle_noise(circuit::AbstractVector, ::Nothing) = circuit

function insert_idle_noise(circuit::AbstractVector, idle_noise::AbstractNoise)
    qubits = [skip_idling_noise(op) ? () : affectedqubits(op) for op in circuit]
    nqubits = maximum(Iterators.flatten(qubits); init=0)
    iszero(nqubits) && return copy(circuit)
    filled_up_to = fill(1, nqubits)

    output = []

    for (op, qs) in zip(circuit, qubits)
        if isempty(qs)
            push!(output, op)
            continue
        end

        step = maximum(q -> filled_up_to[q], qs)

        for q in qs
            gap = step - filled_up_to[q]
            for _ in 1:gap
                append_idle_noise!(output, q, idle_noise)
            end
            filled_up_to[q] = step + 1
        end

        push!(output, op)
    end

    terminal_op = if !isempty(output) && is_terminal_op(last(output))
        pop!(output)
    else
        nothing
    end

    final_step = maximum(filled_up_to)

    for q in 1:nqubits
        gap = final_step - filled_up_to[q]
        for _ in 1:gap
            append_idle_noise!(output, q, idle_noise)
        end
    end

    if !isnothing(terminal_op)
        push!(output, terminal_op)
    end

    output
end

"""
    noisify(circuit::AbstractVector, noise_model::CircuitNoise)
    noisify(circuit::AbstractVector, noise::AbstractNoise)

Construct a noisy version of `circuit` by inserting noise
operations according to the specified noise model.

Combined measurements and resets (`sMRX`, `sMRY`, `sMRZ`) occupy one timestep.
With `CircuitNoise`, measurement noise goes before the operation and reset
noise goes after it. Omitted channels add no noise. A single noise model
applies the same noise at both locations.

Support for custom operation types can be added by extending
`noisify` with appropriate dispatch methods.
"""
function noisify(circuit::AbstractVector, noise_model::CircuitNoise)
    isempty(circuit) && return copy(circuit)
    idle_noisy_circuit = insert_idle_noise(circuit, noise_model.idle_noise)
    return reduce(vcat, noisify.(idle_noisy_circuit, (noise_model,)))
end

function noisify(circuit::AbstractVector, noise::AbstractNoise)
    isempty(circuit) && return copy(circuit)

    return reduce(vcat, noisify.(circuit, (noise,)))
end

noisify(op, ::Nothing) = [op]

noisify(op, ::AbstractNoise) = [op]

noisify(op::AbstractSingleQubitOperator, noise::AbstractNoise) = [NoiseOp(noise, affectedqubits(op)), op]
noisify(op::AbstractTwoQubitOperator, noise::AbstractNoise) = [NoiseOp(noise, affectedqubits(op)), op]
noisify(op::Union{AbstractMeasurement,BellMeasurement}, noise::AbstractNoise) = [NoiseOp(noise, affectedqubits(op)), op]
noisify(op::Reset, noise::AbstractNoise) = [op, NoiseOp(noise, affectedqubits(op))] # flipped because reset noise is applied after the qubit is reset

function noisify(op, ::CircuitNoise)
    skip_idling_noise(op) && return [op]
    throw(ArgumentError("Define noisify(::$(typeof(op)), ::CircuitNoise) to support this operation."))
end

noisify(op::AbstractNoiseOp, ::CircuitNoise) = [op]
noisify(op::NoisyBellMeasurement, ::CircuitNoise) = [op]

noisify(op::AbstractSingleQubitOperator, noise_model::CircuitNoise) = noisify(op, noise_model.single_qubit)
noisify(op::AbstractTwoQubitOperator, noise_model::CircuitNoise) = noisify(op, noise_model.two_qubit)
noisify(op::Union{AbstractMeasurement,BellMeasurement}, noise_model::CircuitNoise) = noisify(op, noise_model.measurement)
noisify(op::Reset, noise_model::CircuitNoise) = noisify(op, noise_model.reset)

noisify(op::AbstractResetMeasurement, noise::AbstractNoise) =
    noisify(op, CircuitNoise(measurement=noise, reset=noise))

function noisify(op::AbstractResetMeasurement, model::CircuitNoise)
    ops = AbstractOperation[op]
    isnothing(model.measurement) || pushfirst!(ops, NoiseOp(model.measurement, affectedqubits(op)))
    isnothing(model.reset) || push!(ops, NoiseOp(model.reset, affectedqubits(op)))
    return ops
end
