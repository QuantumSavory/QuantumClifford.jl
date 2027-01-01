"""
$TYPEDEF
A noise model that allows different noise channels to be assigned to
single-qubit gates, two-qubit gates, idle qubits, measurements, and reset
operations.
$TYPEDFIELDS
"""
struct CircuitNoise
    """Noise channel applied to single-qubit gate operations."""
    single_qubit::Union{AbstractNoise,Nothing}
    """Noise channel applied to two-qubit gate operations."""
    two_qubit::Union{AbstractNoise,Nothing}
    """Noise channel applied to qubits that are idle during a circuit layer."""
    idle_noise::Union{AbstractNoise,Nothing}
    """Noise channel applied to measurement operations."""
    measurement::Union{AbstractNoise,Nothing}
    """Noise channel applied to reset operations."""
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

Operations returning `true` are appended to the circuit without
advancing the time-step counters of their affected qubits.
"""
skip_idling_noise(op) = false
skip_idling_noise(op::VerifyOp) = true
skip_idling_noise(op::ClassicalXOR) = true
skip_idling_noise(op::AbstractNoiseOp) = true
skip_idling_noise(op::NoisyGate) = false # since a gate is still applied idle noise needs it to be false to track the timestep occupied by it

function append_idle_noise!(output, q::Int, idle_noise::AbstractNoise)
    push!(output, NoiseOp(idle_noise, [q]))
end

insert_idle_noise(circuit::AbstractVector, ::Nothing) = circuit

function insert_idle_noise(circuit::AbstractVector, idle_noise::AbstractNoise)
    all_qubits = [q for op in circuit for q in affectedqubits(op)]
    isempty(all_qubits) && return copy(circuit)
    nqubits = maximum(all_qubits)
    filled_up_to = fill(1, nqubits)

    output = []

    for op in circuit
        qs = collect(affectedqubits(op))

        if skip_idling_noise(op) || isempty(qs)
            push!(output, op)
            continue
        end

        step = maximum(filled_up_to[qs])

        for q in qs
            gap = step - filled_up_to[q]
            for _ in 1:gap
                append_idle_noise!(output, q , idle_noise)
            end
        end

        filled_up_to[qs] .= step + 1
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
                append_idle_noise!(output, q , idle_noise)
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

noisify(op, ::AbstractNoise) = [op] # might be unnecessary

noisify(op::AbstractSingleQubitOperator, noise::AbstractNoise) = [NoiseOp(noise, affectedqubits(op)), op]
noisify(op::AbstractTwoQubitOperator, noise::AbstractNoise) = [NoiseOp(noise, affectedqubits(op)), op]
noisify(op::AbstractMeasurement, noise::AbstractNoise) = [NoiseOp(noise, affectedqubits(op)), op]
noisify(op::Reset, noise::AbstractNoise) = [op, NoiseOp(noise, affectedqubits(op))] # flipped because reset noise is applied after the qubit is reset

noisify(op::AbstractNoiseOp, ::CircuitNoise) = [op]
noisify(op::ClassicalXOR, ::CircuitNoise) = [op]
noisify(op::VerifyOp, ::CircuitNoise) = [op]

noisify(op::AbstractSingleQubitOperator, noise_model::CircuitNoise) = noisify(op, noise_model.single_qubit)
noisify(op::AbstractTwoQubitOperator, noise_model::CircuitNoise) = noisify(op, noise_model.two_qubit)
noisify(op::AbstractMeasurement, noise_model::CircuitNoise) = noisify(op, noise_model.measurement)
noisify(op::Reset, noise_model::CircuitNoise) = noisify(op, noise_model.reset)

noisify(op::AbstractResetMeasurement, noise::AbstractNoise) =
    noisify(op, CircuitNoise(measurement=noise, reset=noise))

function noisify(op::AbstractResetMeasurement, model::CircuitNoise)
    ops = AbstractOperation[op]
    isnothing(model.measurement) || pushfirst!(ops, NoiseOp(model.measurement, affectedqubits(op)))
    isnothing(model.reset) || push!(ops, NoiseOp(model.reset, affectedqubits(op)))
    return ops
end
