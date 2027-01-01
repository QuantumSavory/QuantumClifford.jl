@testitem "ECC code automorphisms and logical Clifford gates" tags=[:ecc, :ecc_bespoke_checks] begin
    using QuantumClifford
    using QuantumClifford: AbstractOperation, SparseGate
    using QuantumClifford.ECC
    using QuantumClifford.ECC:
        qubit_permutation, pauli_correction, group_order, generators, logical_basis,
        is_exact_code_group, istruncated, AutomorphismNotFoundError, Golay, parity_matrix,
        LOCAL_CLIFFORD_MUL, compose_local_clifford

    function verify_circuit_exact(
        basis::MixedDestabilizer,
        circ::Vector{AbstractOperation},
        expected_log::CliffordOperator;
        check_logical_phases::Bool=true,
    )
        stabs = stabilizerview(basis)
        destabs = destabilizerview(basis)
        logx = logicalxview(basis)
        logz = logicalzview(basis)
        r = length(stabs)
        k = length(logx)
        n = nqubits(basis)

        # 1. Stabilizer group preserved with exact signs.
        s_orig = canonicalize!(copy(stabs))
        s_after = copy(stabs)
        for g in circ
            apply!(s_after, g)
        end
        canonicalize!(s_after)
        @test s_after == s_orig

        # 2. Every logical X_a and Z_a matches expected_log modulo stabilizers.
        ltab = tab(expected_log)
        log_imgs = vcat(logx, logz)
        for g in circ
            apply!(log_imgs, g)
        end
        for row_idx in 1:(2 * k)
            img = log_imgs[row_idx]
            lrow = ltab[row_idx]
            # Compute expected logical Pauli independently via operator multiplication (*).
            phys_exp = zero(PauliOperator, n)
            for b in 1:k
                ax, az = lrow[b]
                if ax && !az
                    phys_exp = phys_exp * logx[b]
                elseif !ax && az
                    phys_exp = phys_exp * logz[b]
                elseif ax && az
                    # Independent formula: +Y_b = +i * L^X_b * L^Z_b
                    phys_exp = phys_exp * (1im * logx[b] * logz[b])
                end
            end
            phys_exp.phase[] = (phys_exp.phase[] + lrow.phase[]) & 0x03

            diff = copy(img)
            QuantumClifford.mul_left!(diff, phys_exp)
            stab_prod = zero(PauliOperator, n)
            for j in 1:r
                if comm(diff, destabs, j) != 0x00
                    QuantumClifford.mul_left!(stab_prod, stabs, j)
                end
            end
            if check_logical_phases
                @test diff == stab_prod
            else
                diff.phase[] = 0x00
                stab_prod.phase[] = 0x00
                @test diff == stab_prod
            end
        end
    end

    function verify_gate_set_legality(circ::Vector{AbstractOperation}, gate_set::Symbol)
        for g in circ
            if g isa sX || g isa sY || g isa sZ
                continue
            elseif gate_set === :swap
                @test g isa sSWAP
            elseif gate_set === :swap_hadamard
                @test (g isa sSWAP || g isa sHadamard)
            elseif gate_set === :swap_clifford
                @test (
                    g isa sSWAP || g isa sHadamard || g isa sPhase ||
                    g isa sSQRTX || g isa sCXYZ || g isa sCZYX
                )
            elseif gate_set === :transversal_hadamard
                @test g isa sHadamard
            elseif gate_set === :transversal_clifford
                @test (
                    g isa sHadamard || g isa sPhase ||
                    g isa sSQRTX || g isa sCXYZ || g isa sCZYX
                )
            end
        end
    end

    # --- 0. Verify all 36 entries of the S_3 local Clifford multiplication table ---
    @testset "Local Clifford S_3 composition table" begin
        reps = [
            one(CliffordOperator, 1),
            CliffordOperator(sHadamard(1), 1),
            CliffordOperator(sPhase(1), 1),
            CliffordOperator(sSQRTX(1), 1),
            CliffordOperator(sCXYZ(1), 1),
            CliffordOperator(sCZYX(1), 1),
        ]
        for c_after in 0x00:0x05, c_before in 0x00:0x05
            prod_op = reps[Int(c_after) + 1] * reps[Int(c_before) + 1]
            got_code = compose_local_clifford(c_after, c_before)
            rep_op = reps[Int(got_code) + 1]
            # Equal modulo single-qubit Paulis (same unsigned tableau).
            @test tab(prod_op).xzs == tab(rep_op).xzs
        end
    end

    # --- 1. Small codes: exact automorphism group & logical Clifford subgroup orders ---
    @testset "Small stabilizer codes (all 5 gate sets)" begin
        c422 = S"XXXX\nZZZZ"
        gate_sets = (
            :swap,
            :swap_hadamard,
            :swap_clifford,
            :transversal_hadamard,
            :transversal_clifford,
        )

        # (code, expected |Aut|, expected |Lambda|)
        small_cases = [
            ("[[4,2,2]]", c422, (24, 48, 144, 2, 6), (6, 12, 36, 2, 6)),
            ("[[5,1,3]]", Perfect5(), (10, 20, 360, 1, 3), (1, 2, 6, 1, 3)),
            ("[[7,1,3]]", Steane7(), (168, 336, 1008, 2, 6), (1, 2, 6, 2, 6)),
            ("[[8,3,3]]", Cleve8(), (56, 56, 168, 1, 1), (56, 56, 168, 1, 1)),
        ]

        for (label, code, exp_aut, exp_log) in small_cases
            @testset "$label" begin
                for (idx, gs) in enumerate(gate_sets)
                    G = code_automorphisms(code; gate_set=gs)
                    @test is_exact_code_group(G)
                    @test group_order(G) == exp_aut[idx]
                    basis = logical_basis(G)
                    for aut in generators(G)
                        circ = physical_circuit(aut)
                        verify_gate_set_legality(circ, gs)
                        verify_circuit_exact(basis, circ, logical_action(aut))
                    end
                    L = logical_clifford_subgroup(G)
                    @test !istruncated(L)
                    @test group_order(L) == exp_log[idx]
                    @test is_exact_code_group(L)
                end
            end
        end
    end

    # --- 2. Pure-Z code (wx == 0 edge case) and Shor [[9,1,3]] ---
    @testset "Pure-Z Bitflip3 and Shor9" begin
        G_bf = code_automorphisms(Bitflip3(); gate_set=:swap)
        @test is_exact_code_group(G_bf)
        @test group_order(G_bf) == 6
        @test group_order(logical_clifford_subgroup(G_bf)) == 1

        G_shor = code_automorphisms(Shor9(); gate_set=:swap_hadamard)
        @test is_exact_code_group(G_shor)
        @test group_order(G_shor) > 1
        for aut in generators(G_shor)
            verify_gate_set_legality(physical_circuit(aut), :swap_hadamard)
            verify_circuit_exact(logical_basis(G_shor), physical_circuit(aut), logical_action(aut))
        end
    end

    # --- 3. Basis independence: scrambled, redundant, Clifford-deformed, and negative-phase ---
    @testset "Basis independence and negative-phase stabilizers" begin
        s7 = parity_checks(Steane7())

        # Scrambled generator basis + redundant row
        s7_mod = Stabilizer([
            s7[1] * s7[2], s7[2], s7[3] * s7[1],
            s7[4] * s7[5], s7[5], s7[6] * s7[4],
            s7[1] * s7[4], # redundant product
        ])
        G_mod = code_automorphisms(s7_mod; gate_set=:swap_clifford, method=:codeword)
        @test group_order(G_mod) == 1008
        @test group_order(logical_clifford_subgroup(G_mod)) == 6
        for aut in generators(G_mod)
            verify_circuit_exact(logical_basis(G_mod), physical_circuit(aut), logical_action(aut))
        end

        # Non-CSS Clifford deformation (preserves full 1-qubit Clifford automorphism group)
        s7_def = copy(s7)
        apply!(s7_def, sPhase(1))
        apply!(s7_def, sHadamard(2))
        apply!(s7_def, sCXYZ(3))
        G_def = code_automorphisms(s7_def; gate_set=:swap_clifford, method=:codeword)
        @test group_order(G_def) == 1008
        @test group_order(logical_clifford_subgroup(G_def)) == 6
        for aut in generators(G_def)
            verify_circuit_exact(logical_basis(G_def), physical_circuit(aut), logical_action(aut))
        end

        # Negative-phase stabilizers must preserve exact minus signs
        s5_neg = copy(parity_checks(Perfect5()))
        phases(s5_neg)[1] = 0x02
        phases(s5_neg)[3] = 0x02
        G_neg = code_automorphisms(s5_neg; gate_set=:swap_clifford, method=:codeword)
        @test group_order(G_neg) == 360
        for aut in generators(G_neg)
            verify_circuit_exact(logical_basis(G_neg), physical_circuit(aut), logical_action(aut))
        end
    end

    # --- 4. Quantum Golay [[23, 1, 7]] (self-dual CSS exact shortcut: |M_23| & 6|M_23|) ---
    @testset "Quantum Golay [[23, 1, 7]]" begin
        H_g23 = parity_matrix(Golay(23))
        golay23 = CSS(H_g23, H_g23)
        @test code_n(golay23) == 23
        @test code_k(golay23) == 1

        G_swap = code_automorphisms(golay23; gate_set=:swap, method=:codeword)
        @test is_exact_code_group(G_swap)
        @test group_order(G_swap) == 10_200_960 # |M_23|

        G_h = code_automorphisms(golay23; gate_set=:swap_hadamard, method=:codeword)
        @test group_order(G_h) == 20_401_920 # 2 |M_23|

        G_c = code_automorphisms(golay23; gate_set=:swap_clifford, method=:codeword)
        @test is_exact_code_group(G_c)
        @test group_order(G_c) == 61_205_760 # 6 |M_23|
        L_c = logical_clifford_subgroup(G_c)
        @test group_order(L_c) == 6
        for aut in generators(G_c)
            verify_circuit_exact(logical_basis(G_c), physical_circuit(aut), logical_action(aut))
        end
    end

    # --- 5. Bivariate Bicycle qLDPC codes (arXiv:2409.18175 Table VIII) & Toric(4,4) ---
    @testset "Bivariate Bicycle qLDPC codes (Table VIII) and Toric(4,4)" begin
        bb_table = [
            (BivariateBicycleViaCirculantMat(6, 6, [(:x, 3), (:y, 1), (:y, 2)], [(:y, 3), (:x, 1), (:x, 2)]), 72, 12, 864, 864),
            (BivariateBicycleViaCirculantMat(15, 3, [(:x, 9), (:y, 1), (:y, 2)], [(:y, 0), (:x, 2), (:x, 7)]), 90, 8, 360, 72),
            (BivariateBicycleViaCirculantMat(9, 6, [(:x, 3), (:y, 1), (:y, 2)], [(:y, 3), (:x, 1), (:x, 2)]), 108, 8, 216, 36),
            (BivariateBicycleViaCirculantMat(12, 6, [(:x, 3), (:y, 1), (:y, 2)], [(:y, 3), (:x, 1), (:x, 2)]), 144, 12, 288, 144),
        ]

        L_gross = nothing
        for (code, exp_n, exp_k, exp_aut, exp_log) in bb_table
            @test code_n(code) == exp_n
            @test code_k(code) == exp_k
            G = code_automorphisms(code; gate_set=:swap_hadamard)
            @test !is_exact_code_group(G) # :auto selects :tanner for large qLDPC
            @test group_order(G) == exp_aut
            L = logical_clifford_subgroup(G)
            @test !istruncated(L)
            @test group_order(L) == exp_log
            for aut in generators(G)
                verify_gate_set_legality(physical_circuit(aut), :swap_hadamard)
                verify_circuit_exact(logical_basis(G), physical_circuit(aut), logical_action(aut))
            end
            if exp_n == 144
                L_gross = L
            end
        end

        # Verify multi-generator depth-1 synthesis on IBM Gross [[144, 12, 12]]
        lgens = generators(L_gross)
        prod_target = lgens[2] * lgens[1]
        @test prod_target in L_gross
        aut_gross = find_automorphism(L_gross, prod_target; match_phases=true)
        verify_gate_set_legality(physical_circuit(aut_gross), :swap_hadamard)
        verify_circuit_exact(logical_basis(L_gross), physical_circuit(aut_gross), prod_target)
        @test logical_action(aut_gross) == prod_target

        # Symmetric 32-check Toric(4, 4) (restoring the 2 redundant star/plaquette checks)
        toric4 = Toric(4, 4)
        Hx_t, Hz_t = parity_matrix_x(toric4), parity_matrix_z(toric4)
        Hx_full = vcat(Hx_t, mod.(sum(Hx_t; dims=1), 2))
        Hz_full = vcat(Hz_t, mod.(sum(Hz_t; dims=1), 2))
        G_toric = code_automorphisms(CSS(Hx_full, Hz_full); gate_set=:swap_hadamard, method=:tanner)
        @test group_order(G_toric) == 256
        @test group_order(logical_clifford_subgroup(G_toric)) == 4
    end

    # --- 6. Algorithm 3: exhaustive 1-qubit Clifford synthesis, Y-phase sign & symbolic targets ---
    @testset "Algorithm 3 synthesis, Y-phase verification, and symbolic targets" begin
        all_24_1q = collect(enumerate_phases(enumerate_cliffords(1)))
        @test length(all_24_1q) == 24

        for code in (Perfect5(), Steane7())
            L = logical_clifford_subgroup(code; gate_set=:swap_clifford)
            @test group_order(L) == 6
            basis = logical_basis(L)
            for target in all_24_1q
                @test target in L
                aut = find_automorphism(L, target; match_phases=true)
                @test logical_action(aut) == target
                verify_circuit_exact(basis, physical_circuit(aut), target; check_logical_phases=true)
            end
        end

        # Direct end-to-end encoded-state check for logical S (catches any Y-phase sign inversion!)
        md7 = MixedDestabilizer(Steane7())
        L7 = logical_clifford_subgroup(md7; gate_set=:transversal_clifford)
        @test sPhase(1) in L7
        aut_S = find_automorphism(L7, sPhase(1); match_phases=true)
        @test logical_action(aut_S) == CliffordOperator(sPhase(1), 1)
        # Prepare encoded |+>_L state (stabilized by S_1..S_6 and +X_L), apply aut_S -> must be +Y_L = +i X_L Z_L.
        lx = logicalxview(md7)[1]
        lz = logicalzview(md7)[1]
        ly_plus = 1im * lx * lz
        stabs7 = copy(stabilizerview(md7))
        encoded_plus = vcat(stabs7, Stabilizer([copy(lx)]))
        encoded_after = aut_S * encoded_plus
        # +Y_L must commute with every stabilizer of encoded_after AND be in it with +1 sign.
        canonicalize!(encoded_after)
        expected_plus_i = canonicalize!(vcat(stabs7, Stabilizer([ly_plus])))
        @test encoded_after == expected_plus_i

        # Symbolic single-qubit, two-qubit, Pauli, SparseGate, and vector-of-gates targets on [[4,2,2]]
        c422 = S"XXXX\nZZZZ"
        L422 = logical_clifford_subgroup(c422; gate_set=:swap_clifford)
        @test !(sHadamard(1) in L422)
        @test sSWAP(1, 2) in L422
        @test [sHadamard(1), sHadamard(2), sZ(1)] in L422
        @test SparseGate(CliffordOperator(sSWAP(1, 2), 2), [1, 2]) in L422
        @test single_x(2, 1) in L422

        aut_vec = find_automorphism(L422, [sHadamard(1), sHadamard(2), sZ(1)]; match_phases=true)
        h_both = one(CliffordOperator, 2)
        apply!(h_both, sHadamard(1); phases=true)
        apply!(h_both, sHadamard(2); phases=true)
        apply!(h_both, sZ(1); phases=true)
        @test logical_action(aut_vec) == h_both
        verify_circuit_exact(logical_basis(L422), physical_circuit(aut_vec), h_both; check_logical_phases=true)

        # match_phases=false still reports exact realized logical_action
        aut_mod = find_automorphism(L422, h_both; match_phases=false)
        verify_circuit_exact(logical_basis(L422), physical_circuit(aut_mod), h_both; check_logical_phases=false)
        verify_circuit_exact(logical_basis(L422), physical_circuit(aut_mod), logical_action(aut_mod); check_logical_phases=true)

        # Identity target returns valid CodeAutomorphism with empty physical_circuit (no ambiguity with miss)
        aut_id = find_automorphism(L422, one(CliffordOperator, 2))
        @test isempty(physical_circuit(aut_id))
        @test logical_action(aut_id) == one(CliffordOperator, 2)

        # Direct apply! and * agree with physical_circuit on Stabilizer and MixedDestabilizer
        aut_swap = find_automorphism(L422, sSWAP(1, 2))
        md422 = logical_basis(L422)
        s_via_apply = apply!(copy(md422), aut_swap)
        s_via_mul = aut_swap * md422
        s_via_circ = copy(md422)
        for g in physical_circuit(aut_swap)
            apply!(s_via_circ, g)
        end
        @test s_via_apply == s_via_circ
        @test s_via_mul == s_via_circ

        # Missing target throws AutomorphismNotFoundError distinguishing exact vs truncated
        err_exact = try
            find_automorphism(L422, sHadamard(1))
            nothing
        catch e
            e
        end
        @test err_exact isa AutomorphismNotFoundError
        @test !err_exact.truncated
        @test occursin("exact subgroup order", sprint(showerror, err_exact))

        L_trunc = logical_clifford_subgroup(Cleve8(); gate_set=:swap_clifford, max_group_size=10)
        @test istruncated(L_trunc)
        @test group_order(L_trunc) == 10
        # Find an element of the full Cleve8 subgroup not reached within 10 elements
        L_full = logical_clifford_subgroup(Cleve8(); gate_set=:swap_clifford)
        missing_op = first(
            op for op in [g1 * g2 * g3 for g1 in generators(L_full), g2 in generators(L_full), g3 in generators(L_full)]
            if !(op in L_trunc)
        )
        err_trunc = try
            find_automorphism(L_trunc, missing_op)
            nothing
        catch e
            e
        end
        @test err_trunc isa AutomorphismNotFoundError
        @test err_trunc.truncated
        @test occursin("truncated", sprint(showerror, err_trunc))
    end

    # --- 7. Input polymorphism, defensive copies, protocols, validation & @inferred ---
    @testset "Input polymorphism, defensive copying, validation, and @inferred" begin
        md7 = MixedDestabilizer(Steane7())
        G_qecc = code_automorphisms(Steane7(); gate_set=:swap_hadamard)
        G_stab = code_automorphisms(parity_checks(Steane7()); gate_set=:swap_hadamard)
        G_md = code_automorphisms(md7; gate_set=:swap_hadamard)
        @test G_qecc == G_stab == G_md
        @test hash(G_qecc) == hash(G_md)
        @test code_n(G_md) == 7 && code_k(G_md) == 1 && nqubits(G_md) == 7
        L_md = logical_clifford_subgroup(md7; gate_set=:swap_hadamard)
        @test code_n(L_md) == 7 && code_k(L_md) == 1 && nqubits(L_md) == 7
        @test L_md == logical_clifford_subgroup(G_md)
        @test hash(L_md) == hash(logical_clifford_subgroup(G_md))

        aut0 = first(generators(G_md))
        @test aut0 == first(generators(G_qecc))
        @test hash(aut0) == hash(first(generators(G_qecc)))
        @test code_n(aut0) == 7 && code_k(aut0) == 1 && nqubits(aut0) == 7

        # Defensive copying: mutating caller objects does not corrupt stored state
        md_mut = MixedDestabilizer(Steane7())
        G_iso = code_automorphisms(Steane7(); basis=md_mut)
        apply!(md_mut, sHadamard(1))
        @test logical_basis(G_iso) == MixedDestabilizer(Steane7())

        circ_copy = physical_circuit(aut0)
        n_before = length(circ_copy)
        push!(circ_copy, sX(1))
        @test length(physical_circuit(aut0)) == n_before

        perm_copy = qubit_permutation(aut0)
        perm_copy[1] = 999
        @test qubit_permutation(aut0)[1] != 999

        gens_copy = generators(G_iso)
        pop!(gens_copy)
        @test length(generators(G_iso)) == length(gens_copy) + 1

        # Validation errors
        @test_throws ArgumentError code_automorphisms(Steane7(); gate_set=:bogus)
        @test_throws ArgumentError code_automorphisms(Steane7(); method=:bogus)
        @test_throws ArgumentError code_automorphisms(S"X_\nZ_") # anticommuting
        @test_throws ArgumentError code_automorphisms(S"XXXX\n-XXXX") # contradictory redundant signs
        @test_throws ArgumentError code_automorphisms(S"X_\n_Z") # k == 0
        @test_throws ArgumentError code_automorphisms(MixedDestabilizer(S"X_\n_Z")) # k == 0
        @test_throws DimensionMismatch code_automorphisms(Steane7(); basis=MixedDestabilizer(Perfect5()))
        # Same n=7, different stabilizer group (flipped sign or Clifford-shifted)
        s7_flipped = copy(parity_checks(Steane7()))
        phases(s7_flipped)[1] = 0x02
        @test_throws ArgumentError code_automorphisms(Steane7(); basis=MixedDestabilizer(s7_flipped))
        s7_shifted = copy(parity_checks(Steane7()))
        apply!(s7_shifted, sPhase(1))
        @test_throws ArgumentError code_automorphisms(Steane7(); basis=MixedDestabilizer(s7_shifted))

        gross = BivariateBicycleViaCirculantMat(12, 6, [(:x, 3), (:y, 1), (:y, 2)], [(:y, 3), (:x, 1), (:x, 2)])
        @test_throws ArgumentError code_automorphisms(gross; method=:codeword)
        @test_throws ArgumentError logical_clifford_subgroup(G_md; max_group_size=0)
        @test !(CliffordOperator(sCNOT(1, 2), 2) in L_md)
        @test !(sHadamard(2) in L_md)
        @test_throws DimensionMismatch find_automorphism(L_md, CliffordOperator(sCNOT(1, 2), 2))
        @test_throws DimensionMismatch find_automorphism(L_md, sHadamard(2))

        # Show methods
        @test occursin("CodeAutomorphism(", sprint(show, aut0))
        @test occursin("CodeAutomorphismGroup([[7, 1]]", sprint(show, G_md))
        @test occursin("LogicalCliffordSubgroup([[7, 1]]", sprint(show, L_md))

        # Type stability (@inferred) across public entry points
        @inferred code_automorphisms(Steane7(); gate_set=:swap, basis=md7)
        @inferred code_automorphisms(md7; gate_set=:swap_clifford)
        @inferred logical_clifford_subgroup(G_md)
        @inferred (sHadamard(1) in L_md)
        @inferred find_automorphism(L_md, CliffordOperator(sHadamard(1), 1))
        @inferred find_automorphism(L_md, sHadamard(1))
        @inferred physical_circuit(aut0)
        @inferred logical_action(aut0)
        @inferred qubit_permutation(aut0)
        @inferred pauli_correction(aut0)
    end
end
