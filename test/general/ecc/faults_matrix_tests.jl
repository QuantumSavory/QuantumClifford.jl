@testset "Logical observable flips" begin
    using QuantumClifford.ECC: Perfect5, TableDecoder, batchdecode, evaluate_guesses,
        faults_matrix, parity_checks

    for s in (S"XXI", S"XXI XXI", parity_checks(Perfect5()))
        md = MixedDestabilizer(s)
        logicals = [logicalxview(md); logicalzview(md)]
        O = faults_matrix(s)
        n = nqubits(s)
        errors = [pauli(n, i) for i in 1:n for pauli in (single_x, single_z, single_y)]
        push!(errors, single_x(n, 1) * single_x(n, 2), single_y(n, 1) * single_z(n, 3))
        for e in errors
            @test mod.(O * stab_to_gf2(e), 2) == [comm(e, l) for l in logicals]
        end
    end

    @testset "Table decoder" begin
        decoder = TableDecoder(Perfect5())
        s = parity_checks(decoder)
        md = MixedDestabilizer(s)
        logicals = [logicalxview(md); logicalzview(md)]
        # Only the logical operator has zero syndrome and goes uncorrected.
        errors = (P"XIIII", P"IZIII", P"IIYII", logicals[1])
        syndromes = [comm(e, check) for e in errors, check in s]
        measured = [comm(e, l) for e in errors, l in logicals]
        guesses = batchdecode(decoder, syndromes)
        @test evaluate_guesses(measured, guesses, faults_matrix(s)) == 1/4
    end
end
