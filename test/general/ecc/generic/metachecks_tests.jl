@testset "ECC code metachecks" begin
    using QECCore: hasmetachecks
    using QuantumClifford.ECC

    include("test_ecc_base.jl")

    for c in all_testable_code_instances()
        has_mx, has_mz = hasmetachecks(c)
        if has_mx
            @test iszero(mod.(metacheck_matrix_x(c) * parity_matrix_x(c), 2))
        end
        if has_mz
            @test iszero(mod.(metacheck_matrix_z(c) * parity_matrix_z(c), 2))
        end
    end
end
