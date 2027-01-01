using QuantumClifford.PureNonClifford
import QuantumClifford: AbstractOperation

    @testset "Stress Test - Very Large Circuit" begin
        n_gates = 32
        circuit = AbstractOperation[sT(1) for _ in 1:n_gates]

        start_time = time()
        result = emtrajectories(circuit, 1; trajectories=20, delta=0.95, verbose=false)
        elapsed = time() - start_time

        @test elapsed < 180.0

        @test result.simulation_cost < 1_000_000

        xi_T = (cos(π/8) + tan(π/8)*sin(π/8))^2
        @test result.total_extent ≈ xi_T^n_gates rtol=0.01
    end
