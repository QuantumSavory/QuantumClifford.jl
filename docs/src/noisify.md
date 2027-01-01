# Constructing Noisy Circuits

```@meta
DocTestSetup = quote
    using QuantumClifford
end
```

[`noisify`](@ref) inserts [`NoiseOp`](@ref) operations into a new circuit and leaves the input unchanged.

## Simple Noise Model

Pass a single noise channel to apply it before one- and two-qubit gates, before measurements, and after resets.
For a combined measurement and reset such as [`sMRZ`](@ref), the channel applies both before and after the operation.
This form leaves idle qubits alone.

```@example noisify
using QuantumClifford # hide

reset_state = one(Stabilizer, 1)

circuit = [
    sHadamard(1),
    sCNOT(1,2),
    sMZ(1,1),
    Reset(reset_state, [2]),
    VerifyOp(one(Stabilizer, 1), [2]),
]

noisy = noisify(circuit, PauliNoise(1e-3, 1e-3, 1e-3))
```

A [Quantikz rendering issue](https://github.com/QuantumSavory/Quantikz.jl/issues/57) can leave a gap around `Reset` in circuit diagrams.

## Structured Noise Model

Use [`CircuitNoise`](@ref) to choose a different channel for each location. Omit any channel you want to disable.

```@example noisify
noise_model = CircuitNoise(
    single_qubit = PauliNoise(1e-4, 1e-4, 1e-4),
    two_qubit    = PauliNoise(1e-3, 1e-3, 1e-3),
    idle_noise   = PauliNoise(1e-5, 1e-5, 1e-5),
    measurement  = PauliNoise(2e-3, 2e-3, 2e-3),
    reset        = PauliNoise(2e-3, 2e-3, 2e-3),
)

noisy_circuit = noisify(circuit, noise_model)
```

With `idle_noise`, each gate, measurement, or reset takes the earliest step when all its qubits are free.
Each idle qubit gets one noise operation per waiting step, including any steps left at the end of the circuit.
In the example above, qubit 2 waits during the Hadamard on qubit 1, so it receives idle noise before the CNOT.

The largest qubit index used in these steps determines the circuit width.
For example, `[sHadamard(3)]` gives idle noise to qubits 1 and 2, even if the register also has a fourth qubit.

Both forms of [`noisify`](@ref) preserve existing noise operations.
[`NoisyGate`](@ref) and [`NoisyBellMeasurement`](@ref) each take one step.
[`NoiseOp`](@ref), [`NoiseOpAll`](@ref), [`VerifyOp`](@ref), and [`ClassicalXOR`](@ref) take no steps and do not affect the inferred circuit width.

## Trajectory Simulation

The resulting circuit works with any QuantumClifford simulator that supports its operations.

For example, use [`mctrajectories`](@ref) to simulate preparation of a Bell pair with the noise model above.

```@example noisify
state = one(MixedDestabilizer, 2)

v = VerifyOp(S"XX ZZ", [1,2])

mc_circuit = [
    sHadamard(1),
    sCNOT(1,2),
    v
]

mc_noisy_circuit = noisify(mc_circuit, noise_model)

mctrajectories(state, mc_noisy_circuit; trajectories=100)
```

Noisy circuits can also be simulated using the Pauli-frame simulator [`pftrajectories`](@ref).

```@example noisify
pf_circuit = [
    sHadamard(1),
    sCNOT(1,2),
    sMZ(1,1),
]

pf_noisy_circuit = noisify(pf_circuit, noise_model)

pftrajectories(pf_noisy_circuit; trajectories=100)
```
