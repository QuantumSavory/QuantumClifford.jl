using Test
using QuantumClifford
using QuantumClifford.ECC
using QECCore

import Hecke
const QuantumCliffordHeckeExt = Base.get_extension(QuantumClifford, :QuantumCliffordHeckeExt)

@testset "ECC LPCode representations of commutative algebras" begin
    include("../test_ecc_base.jl")

    codes = vcat(LP04, LP118, test_gb_codes, test_bb_codes, test_mbb_codes, test_coprimeBB_codes, test_hcubic_codes, test_honeycomb_color_codes);

    for c in codes
        @test QECCore.parity_matrix_xz(c) == QuantumCliffordHeckeExt._parity_matrix_xz_if_comm_algebra(c)
    end

    if oscar_enabled
        @testset "Cyclic [[72, 8, 9]] from Lin and Pryadko, Table I, block 1" begin
            n, id, a, b, _ = include("../lin_cyclic_72.jl")
            G = Hecke.small_group(n, id; DB=Hecke.DefaultSmallGroupDB())
            A = group_algebra(GF(2), G)
            r = prod(gens(G))
            reference = two_block_group_algebra_code(sum(A(r^i) for i in a), sum(A(r^i) for i in b))

            # Order the rows and both qubit blocks by powers of the cyclic generator.
            function cyclic_checks(c)
                x = prod(gens(c.GA))
                elements = Hecke.basis(c.GA)
                p = [findfirst(==(x^i), elements) for i in 0:n-1]
                @test isperm(p)
                cols = [p; p .+ n]
                X, Z = QECCore.parity_matrix_xz(c)
                return X[p, cols], Z[p, cols]
            end
            @test cyclic_checks(test_twobga_codes.t1b1) == cyclic_checks(reference)
        end
    end
end
