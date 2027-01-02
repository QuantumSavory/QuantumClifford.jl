using Test

@testset "JET checks" begin
    using JET
    using QECCore

    JET.test_package(QECCore, target_modules=[QECCore])
end
