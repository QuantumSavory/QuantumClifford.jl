struct CircuitMarker <: QuantumClifford.AbstractOperation end
QuantumClifford.skip_idling_noise(::CircuitMarker) = true

@testset "noisify" begin
    using QuantumClifford: AbstractNoiseOp

    @testset "simple noise insertion" begin
        reset = Reset(one(Stabilizer, 1), [2])
        circuit = [sHadamard(1), sCNOT(1, 2), sMZ(1, 1), reset]
        original = copy(circuit)
        noise = PauliNoise(1e-3, 1e-3, 1e-3)

        @test noisify(circuit, noise) == [
            NoiseOp(noise, (1,)), sHadamard(1),
            NoiseOp(noise, (1, 2)), sCNOT(1, 2),
            NoiseOp(noise, (1,)), sMZ(1, 1),
            reset, NoiseOp(noise, (2,)),
        ]
        @test circuit == original
    end

    @testset "Measure and reset" begin
        flip = PauliNoise(1.0, 0.0, 0.0)

        function readout(model)
            circuit = noisify([sMRZ(1, 1)], model)
            register, _ = mctrajectory!(one(Register, 1, 2), circuit)
            apply!(register, sMZ(1, 2)) # Probe the reset state without adding measurement noise.
            measurements(register)
        end

        @test readout(CircuitNoise()) == [false, false]
        @test readout(CircuitNoise(measurement=flip)) == [true, false]
        @test readout(CircuitNoise(reset=flip)) == [false, true]
        @test readout(flip) == [true, true]

        # The combined operation occupies one timestep, in parallel with the Hadamard.
        phase = PauliNoise(0.0, 0.0, 1.0)
        model = CircuitNoise(measurement=flip, reset=phase, idle_noise=flip)
        for op in (sMRX(1, 1), sMRY(1, 1), sMRZ(1, 1))
            @test noisify([op, sHadamard(2)], model) ==
                [NoiseOp(flip, (1,)), op, NoiseOp(phase, (1,)), sHadamard(2)]
        end
    end

    @testset "Empty CircuitNoise leaves circuit unchanged" begin
        circuit = [
            sHadamard(1),
            sCNOT(1, 2),
            sMZ(1, 1),
        ]

        @test noisify(circuit, CircuitNoise()) == circuit
    end

    @testset "Certain ops pass through unchanged" begin
        verify = VerifyOp(one(Stabilizer, 1), [1])
        xor = ClassicalXOR(1, 1)
        existing_noise = NoiseOp(PauliNoise(0.1, 0.1, 0.1), [1])
        circuit = Any[
            verify,
            xor,
            existing_noise,
        ]
        model = CircuitNoise(single_qubit = PauliNoise(1e-3, 1e-3, 1e-3))
        noisy = noisify(circuit, model)
        @test noisy == circuit
    end

    @testset "skipped ops do not trigger idle noise" begin
        verify = VerifyOp(one(Stabilizer, 1), [1])
        circuit = [
            sHadamard(1),
            sHadamard(2),
            verify,
            sMZ(1, 1),
        ]
        model = CircuitNoise(
            idle_noise = PauliNoise(1e-5, 1e-5, 1e-5),
        )
        noisy = noisify(circuit, model)

        filtered = filter(op -> !(op isa AbstractNoiseOp), noisy)
        @test filtered == circuit

        noise_ops = filter(op -> op isa AbstractNoiseOp, noisy)
        q1_ops = filter(op -> Tuple(affectedqubits(op)) == (1,), noise_ops)
        q2_ops = filter(op -> Tuple(affectedqubits(op)) == (2,), noise_ops)

        @test isempty(q1_ops)
        @test length(q2_ops) == 1
        @test length(noise_ops) == 1
    end

    @testset "skipped operations need no qubit information" begin
        noise = PauliNoise(0.01)
        model = CircuitNoise(idle_noise=noise)
        skipped = [NoiseOpAll(noise), NoiseOp(noise, (5,)), CircuitMarker()]
        @test noisify(skipped, model) == skipped

        gate = NoisyGate(sHadamard(1), noise)
        circuit = [gate, skipped..., sCNOT(1, 2)]
        @test noisify(circuit, model) == [gate, skipped..., NoiseOp(noise, (2,)), sCNOT(1, 2)]
    end

    @testset "Bell measurement noise and timing" begin
        bell = BellMeasurement([sMX(1), sMX(2)])
        noisy_bell = NoisyBellMeasurement(bell, 0.1)
        readout = PauliNoise(0.01)
        idle = PauliNoise(0.02)
        model = CircuitNoise(measurement=readout, idle_noise=idle)
        @test noisify([bell], readout) == [NoiseOp(readout, (1, 2)), bell]
        @test noisify([bell], model) == [NoiseOp(readout, (1, 2)), bell]
        @test noisify([sHadamard(1), noisy_bell], model) ==
              [sHadamard(1), NoiseOp(idle, (2,)), noisy_bell]
    end

    @testset "idle noise insertion with parallel operations" begin
        circuit = [
            sHadamard(1),
            sHadamard(2),
            sCNOT(1, 3),
            sHadamard(1),
            sMZ(1, 1),
        ]

        model = CircuitNoise(
            idle_noise = PauliNoise(1e-5, 1e-5, 1e-5),
        )

        noisy = noisify(circuit, model)

        filtered = filter(op -> !(op isa AbstractNoiseOp), noisy)
        @test filtered == circuit

        noise_ops = filter(op -> op isa AbstractNoiseOp, noisy)
        @test !isempty(noise_ops)

        q1_ops = filter(op -> Tuple(affectedqubits(op)) == (1,), noise_ops)
        @test isempty(q1_ops)

        q2_ops = filter(op -> Tuple(affectedqubits(op)) == (2,), noise_ops)
        @test length(q2_ops) == 3

        q3_ops = filter(op -> Tuple(affectedqubits(op)) == (3,), noise_ops)
        @test length(q3_ops) == 3

        @test length(noise_ops) == 6
        @test length(noisy) == length(circuit) + length(noise_ops)
    end

    @testset "structured noise channels and operation order" begin
        verify = VerifyOp(one(Stabilizer, 1), [1])
        reset = Reset(one(Stabilizer, 1), [2])
        circuit = [sHadamard(1), sCNOT(1, 2), verify, sMZ(1, 1), reset]
        model = CircuitNoise(
            single_qubit = PauliNoise(0.01),
            two_qubit = PauliNoise(0.02),
            measurement = PauliNoise(0.03),
            reset = PauliNoise(0.04),
            idle_noise = PauliNoise(0.05),
        )

        @test noisify(circuit, model) == [
            NoiseOp(model.single_qubit, (1,)), sHadamard(1),
            NoiseOp(model.idle_noise, (2,)),
            NoiseOp(model.two_qubit, (1, 2)), sCNOT(1, 2),
            verify,
            NoiseOp(model.measurement, (1,)), sMZ(1, 1),
            reset, NoiseOp(model.reset, (2,)),
        ]
    end

    @testset "Terminal VerifyOp" begin
        noise = PauliNoise(0.01, 0.01, 0.01)

        verify = VerifyOp(S"ZI IX", [1, 2])

        circuit = [
            sHadamard(1),
            sHadamard(1),
            sHadamard(2),
            verify
        ]

        noisy = noisify(circuit, CircuitNoise(idle_noise=noise))

        @test last(noisy) == verify
        @test noisy[end-1] isa NoiseOp
        @test length(noisy) == length(circuit) + 1
    end

end
