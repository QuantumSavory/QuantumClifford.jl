# Fault-tolerant logical Clifford gates from stabilizer code automorphisms.
# Based on Sayginel, Koutsioumpas, Webster, Rajput, and Browne,
# "Fault-Tolerant Logical Clifford Gates from Code Automorphisms", arXiv:2409.18175 (2024).

# --- Option resolution ---

struct GateFamilySpec
    name::Symbol
    block_size::Int
    allows_swaps::Bool
    swaps_xz::Bool
end

function resolve_gate_set(gate_set::Symbol)::GateFamilySpec
    gate_set === :swap && return GateFamilySpec(:swap, 2, true, false)
    gate_set === :swap_hadamard && return GateFamilySpec(:swap_hadamard, 2, true, true)
    gate_set === :swap_clifford && return GateFamilySpec(:swap_clifford, 3, true, true)
    gate_set === :transversal_hadamard && return GateFamilySpec(:transversal_hadamard, 2, false, true)
    gate_set === :transversal_clifford && return GateFamilySpec(:transversal_clifford, 3, false, true)
    throw(ArgumentError(
        "Unknown gate_set :$gate_set; expected :swap, :swap_hadamard, :swap_clifford, " *
        ":transversal_hadamard, or :transversal_clifford.",
    ))
end

function validate_method(method::Symbol)::Symbol
    (method === :auto || method === :codeword || method === :tanner) && return method
    throw(ArgumentError("Unknown method :$method; expected :auto, :codeword, or :tanner."))
end

struct DefaultAutomorphismBasis end

# --- Public domain types ---

"""
    CodeAutomorphism

A fault-tolerant physical automorphism of a stabilizer code.

Stores the Pauli phase correction and the exact `k`-qubit logical [`CliffordOperator`](@ref)
action. Inspect via [`physical_circuit`](@ref), [`logical_action`](@ref),
[`qubit_permutation`](@ref), [`pauli_correction`](@ref), [`code_n`](@ref), [`code_k`](@ref), and [`nqubits`](@ref), or
apply directly with [`apply!`](@ref) or `aut * state`.
"""
struct CodeAutomorphism{P<:PauliOperator,C<:CliffordOperator}
    qubit_perm::Vector{Int}
    local_cliffords::Vector{UInt8}
    pauli_correction::P
    logical_action::C
end

function Base.:(==)(a::CodeAutomorphism, b::CodeAutomorphism)::Bool
    return a.qubit_perm == b.qubit_perm && a.local_cliffords == b.local_cliffords &&
           a.pauli_correction == b.pauli_correction && a.logical_action == b.logical_action
end
Base.hash(a::CodeAutomorphism, h::UInt)::UInt =
    hash((:CodeAutomorphism, a.qubit_perm, a.local_cliffords, a.pauli_correction, a.logical_action), h)

function foreach_swap(f, qubit_perm::Vector{Int})::Nothing
    visited = falses(length(qubit_perm))
    @inbounds for start in eachindex(qubit_perm)
        visited[start] && continue
        visited[start] = true
        nxt = qubit_perm[start]
        while nxt != start
            visited[nxt] = true
            f(start, nxt)
            nxt = qubit_perm[nxt]
        end
    end
    return nothing
end

function Base.show(io::IO, aut::CodeAutomorphism)
    swaps = 0
    foreach_swap((_, _) -> (swaps += 1), aut.qubit_perm)
    print(io, "CodeAutomorphism(n=", length(aut.qubit_perm), ", k=", nqubits(aut.logical_action),
          ", local_gates=", count(!iszero, aut.local_cliffords), ", swaps=", swaps, ")")
end

"""
    CodeAutomorphismGroup

Physical automorphism group of a stabilizer code.

Computed via `GraphCombinations.jl` for a chosen gate family and graph reduction. Inspect via
[`group_order`](@ref), [`generators`](@ref), [`logical_basis`](@ref), [`is_exact_code_group`](@ref),
[`code_n`](@ref), [`code_k`](@ref), and [`nqubits`](@ref).
"""
struct CodeAutomorphismGroup{MD<:MixedDestabilizer,P<:PauliOperator,C<:CliffordOperator}
    n::Int
    k::Int
    gate_set::Symbol
    exact_code_group::Bool
    basis::MD
    order::BigInt
    generators::Vector{CodeAutomorphism{P,C}}
end

function Base.:(==)(a::CodeAutomorphismGroup, b::CodeAutomorphismGroup)::Bool
    return a.n == b.n && a.k == b.k && a.gate_set === b.gate_set &&
           a.exact_code_group == b.exact_code_group && a.basis == b.basis &&
           a.order == b.order && a.generators == b.generators
end
Base.hash(G::CodeAutomorphismGroup, h::UInt)::UInt =
    hash((:CodeAutomorphismGroup, G.n, G.k, G.gate_set, G.exact_code_group, G.order, G.generators), h)

function Base.show(io::IO, G::CodeAutomorphismGroup)
    print(io, "CodeAutomorphismGroup([[", G.n, ", ", G.k, "]], gate_set=:", G.gate_set,
          ", method=:", G.exact_code_group ? "codeword" : "tanner",
          ", order=", G.order, ", generators=", length(G.generators), ")")
end

"""
    LogicalCliffordSubgroup

Subgroup of logical Clifford operators (modulo logical Paulis) of a code.

Realized by a [`CodeAutomorphismGroup`](@ref), supporting membership tests (`target in L`)
and depth-1 synthesis via [`find_automorphism`](@ref).
"""
struct LogicalCliffordSubgroup{MD<:MixedDestabilizer,P<:PauliOperator,C<:CliffordOperator}
    automorphism_group::CodeAutomorphismGroup{MD,P,C}
    order::Int
    truncated::Bool
    symplectic_to_word::Dict{Matrix{UInt64},Vector{Int}}
    logical_generators::Vector{C}
end

function Base.:(==)(a::LogicalCliffordSubgroup, b::LogicalCliffordSubgroup)::Bool
    return a.automorphism_group == b.automorphism_group && a.order == b.order &&
           a.truncated == b.truncated && a.logical_generators == b.logical_generators
end
Base.hash(L::LogicalCliffordSubgroup, h::UInt)::UInt =
    hash((:LogicalCliffordSubgroup, L.automorphism_group, L.order, L.truncated, L.logical_generators), h)

function Base.show(io::IO, L::LogicalCliffordSubgroup)
    print(io, "LogicalCliffordSubgroup([[", L.automorphism_group.n, ", ", L.automorphism_group.k,
          "]], order=", L.order, L.truncated ? " (truncated)" : "",
          ", logical_generators=", length(L.logical_generators), ")")
end

"""
    AutomorphismNotFoundError

Thrown by [`find_automorphism`](@ref) when a target logical Clifford operator is not
realized by the [`LogicalCliffordSubgroup`](@ref) (or was not reached before truncation).
"""
struct AutomorphismNotFoundError <: Exception
    k::Int
    subgroup_order::Int
    truncated::Bool
end

function Base.showerror(io::IO, err::AutomorphismNotFoundError)
    if err.truncated
        print(io, "AutomorphismNotFoundError: target ", err.k,
              "-qubit logical Clifford was not found within the truncated logical subgroup ",
              "(enumerated ", err.subgroup_order, " elements; increase `max_group_size`).")
    else
        print(io, "AutomorphismNotFoundError: target ", err.k,
              "-qubit logical Clifford is not realized by this code automorphism group ",
              "(exact subgroup order ", err.subgroup_order, ").")
    end
end

# --- Accessors and QuantumClifford / QECCore protocols ---

code_n(aut::CodeAutomorphism)::Int = length(aut.qubit_perm)
code_k(aut::CodeAutomorphism)::Int = nqubits(aut.logical_action)
nqubits(aut::CodeAutomorphism)::Int = length(aut.qubit_perm)
code_n(G::CodeAutomorphismGroup)::Int = G.n
code_k(G::CodeAutomorphismGroup)::Int = G.k
nqubits(G::CodeAutomorphismGroup)::Int = G.n
code_n(L::LogicalCliffordSubgroup)::Int = L.automorphism_group.n
code_k(L::LogicalCliffordSubgroup)::Int = L.automorphism_group.k
nqubits(L::LogicalCliffordSubgroup)::Int = L.automorphism_group.n

"""
    physical_circuit(aut::CodeAutomorphism)

Return a fresh executable depth-1 physical circuit implementing `aut`.
"""
function physical_circuit(aut::CodeAutomorphism)::Vector{AbstractOperation}
    circ = AbstractOperation[]
    foreach_local_and_swap(g -> push!(circ, g), aut.qubit_perm, aut.local_cliffords)
    foreach_pauli_gate(g -> push!(circ, g), aut.pauli_correction)
    return circ
end

"""
    logical_action(aut::CodeAutomorphism)

Return a copy of the exact `k`-qubit logical [`CliffordOperator`](@ref) of `aut`.
"""
logical_action(aut::CodeAutomorphism) = copy(aut.logical_action)

"""
    qubit_permutation(aut::CodeAutomorphism)

Return a copy of the physical qubit permutation `σ` of `aut` (qubit `i -> σ[i]`).
"""
qubit_permutation(aut::CodeAutomorphism)::Vector{Int} = copy(aut.qubit_perm)

"""
    pauli_correction(aut::CodeAutomorphism)

Return a copy of the post-automorphism physical Pauli phase correction of `aut`.
"""
pauli_correction(aut::CodeAutomorphism) = copy(aut.pauli_correction)

"""
    group_order(G::CodeAutomorphismGroup)
    group_order(L::LogicalCliffordSubgroup)

Return the exact order of `G::CodeAutomorphismGroup` or `L::LogicalCliffordSubgroup`.
"""
group_order(G::CodeAutomorphismGroup)::BigInt = G.order
group_order(L::LogicalCliffordSubgroup)::Int = L.order

"""
    generators(G::CodeAutomorphismGroup)
    generators(L::LogicalCliffordSubgroup)

Return fresh copies of the generators of `G` or non-trivial logical generators of `L`.
"""
generators(G::CodeAutomorphismGroup) = copy(G.generators)
generators(L::LogicalCliffordSubgroup) = [copy(op) for op in L.logical_generators]

"""
    logical_basis(G::CodeAutomorphismGroup)
    logical_basis(L::LogicalCliffordSubgroup)

Return a copy of the canonical `MixedDestabilizer` logical basis of `G` or `L`.
"""
logical_basis(G::CodeAutomorphismGroup) = copy(G.basis)
logical_basis(L::LogicalCliffordSubgroup) = copy(L.automorphism_group.basis)

"""
    is_exact_code_group(G::CodeAutomorphismGroup)
    is_exact_code_group(L::LogicalCliffordSubgroup)

Return `true` when computed via the exact basis-independent `:codeword` graph reduction.
"""
is_exact_code_group(G::CodeAutomorphismGroup)::Bool = G.exact_code_group
is_exact_code_group(L::LogicalCliffordSubgroup)::Bool = L.automorphism_group.exact_code_group

"""
    istruncated(L::LogicalCliffordSubgroup)

Return `true` if logical subgroup enumeration stopped at `max_group_size`.
"""
istruncated(L::LogicalCliffordSubgroup)::Bool = L.truncated

function apply!(state::AbstractStabilizer, aut::CodeAutomorphism; phases::Bool=true)
    apply_local_and_swaps!(state, aut.qubit_perm, aut.local_cliffords; phases)
    foreach_pauli_gate(g -> apply!(state, g; phases), aut.pauli_correction)
    return state
end

Base.:(*)(aut::CodeAutomorphism, state::AbstractStabilizer; phases::Bool=true) =
    apply!(copy(state), aut; phases)

# --- GF(2) linear algebra and exact low-weight codeword enumeration ---

const MAX_EXACT_CODEWORD_RANK = 14

@inline function bitvec_xor!(dst::BitVector, src::BitVector)::Nothing
    dc, sc = dst.chunks, src.chunks
    @inbounds for i in eachindex(dc)
        dc[i] ⊻= sc[i]
    end
    return nothing
end

@inline function pauli_weight_chunks(x::BitVector, z::BitVector)::Int
    xc, zc = x.chunks, z.chunks
    wt = 0
    @inbounds for i in eachindex(xc)
        wt += count_ones(xc[i] | zc[i])
    end
    return wt
end

function gf2_rref(rows::Vector{BitVector})::Vector{BitVector}
    isempty(rows) && return BitVector[]
    basis = BitVector[copy(r) for r in rows]
    m, nbits = length(basis), length(basis[1])
    piv = 1
    for col in 1:nbits
        piv > m && break
        fidx = findnext(row -> row[col], basis, piv)
        fidx === nothing && continue
        if fidx != piv
            basis[piv], basis[fidx] = basis[fidx], basis[piv]
        end
        prow = basis[piv]
        for r in 1:m
            r != piv && basis[r][col] && bitvec_xor!(basis[r], prow)
        end
        piv += 1
    end
    return resize!(basis, piv - 1)
end

function gf2_insert!(basis::Vector{BitVector}, pivots::Vector{Int}, scratch::BitVector)::Bool
    @inbounds for idx in eachindex(basis)
        scratch[pivots[idx]] && bitvec_xor!(scratch, basis[idx])
    end
    col = findfirst(scratch)
    col === nothing && return false
    push!(basis, copy(scratch))
    push!(pivots, col)
    return true
end

function enumerate_classical_by_weight(
    basis::Vector{BitVector}, n::Int
)::Tuple{Int,Int,Vector{Vector{BitVector}}}
    r = length(basis)
    by_weight = [BitVector[] for _ in 1:n]
    r == 0 && return (0, 0, by_weight)
    cur = falses(n)
    for step in 1:((1 << r) - 1)
        bitvec_xor!(cur, basis[trailing_zeros(step) + 1])
        push!(by_weight[count(cur)], copy(cur))
    end
    d_min, span, pivs, scratch = 0, BitVector[], Int[], falses(n)
    for wt in 1:n
        isempty(by_weight[wt]) && continue
        d_min == 0 && (d_min = wt)
        for cw in by_weight[wt]
            copyto!(scratch, cw)
            gf2_insert!(span, pivs, scratch)
            length(span) == r && return (d_min, wt, by_weight)
        end
    end
    return (d_min, 0, by_weight)
end

function enumerate_stabilizers_to_span(
    bx::Vector{BitVector}, bz::Vector{BitVector}, n::Int
)::Tuple{Vector{BitVector},Vector{BitVector}}
    r = length(bx)
    r == 0 && return (BitVector[], BitVector[])
    by_wx, by_wz = [BitVector[] for _ in 1:n], [BitVector[] for _ in 1:n]
    cur_x, cur_z = falses(n), falses(n)
    for step in 1:((1 << r) - 1)
        g = trailing_zeros(step) + 1
        bitvec_xor!(cur_x, bx[g])
        bitvec_xor!(cur_z, bz[g])
        wt = pauli_weight_chunks(cur_x, cur_z)
        push!(by_wx[wt], copy(cur_x))
        push!(by_wz[wt], copy(cur_z))
    end
    span, pivs, scratch = BitVector[], Int[], falses(2 * n)
    out_x, out_z = BitVector[], BitVector[]
    for wt in 1:n
        isempty(by_wx[wt]) && continue
        for (xw, zw) in zip(by_wx[wt], by_wz[wt])
            push!(out_x, xw)
            push!(out_z, zw)
            if length(span) < r
                copyto!(scratch, 1, xw, 1, n)
                copyto!(scratch, n + 1, zw, 1, n)
                gf2_insert!(span, pivs, scratch)
            end
        end
        length(span) == r && break
    end
    return (out_x, out_z)
end

function try_css_codeword_rows(
    x_rows::Vector{BitVector}, z_rows::Vector{BitVector}, n::Int, spec::GateFamilySpec
)::Tuple{Bool,Vector{BitVector},Vector{BitVector}}
    bx, bz = gf2_rref(x_rows), gf2_rref(z_rows)
    rx, rz, zero_row = length(bx), length(bz), falses(n)

    if spec.block_size == 2 && max(rx, rz) <= MAX_EXACT_CODEWORD_RANK
        _, wx, by_wx = enumerate_classical_by_weight(bx, n)
        _, wz, by_wz = enumerate_classical_by_weight(bz, n)
        spec.swaps_xz && (wx = wz = max(wx, wz))
        out_x, out_z = BitVector[], BitVector[]
        for w in 1:wx, cw in by_wx[w]
            push!(out_x, cw)
            push!(out_z, zero_row)
        end
        for w in 1:wz, cw in by_wz[w]
            push!(out_x, zero_row)
            push!(out_z, cw)
        end
        return (true, out_x, out_z)
    end

    if rx + rz <= MAX_EXACT_CODEWORD_RANK
        out_x, out_z = enumerate_stabilizers_to_span(
            vcat(bx, fill(zero_row, rz)), vcat(fill(zero_row, rx), bz), n
        )
        return (true, out_x, out_z)
    end

    # Exact self-dual CSS shortcut for 3-block Cliffords (e.g. [[23, 1, 7]] Golay: d=8, w_span=8 < 12).
    if rx == rz && rx <= MAX_EXACT_CODEWORD_RANK && bx == bz
        d_min, w_span, by_w = enumerate_classical_by_weight(bx, n)
        if 2 * w_span < 3 * d_min
            out_x, out_z = BitVector[], BitVector[]
            for w in 1:w_span, cw in by_w[w]
                push!(out_x, cw, zero_row, cw)
                push!(out_z, zero_row, cw, cw)
            end
            return (true, out_x, out_z)
        end
    end
    return (false, BitVector[], BitVector[])
end

function try_codeword_check_rows(
    tanner_x::Vector{BitVector}, tanner_z::Vector{BitVector}, n::Int, stab_rank::Int, spec::GateFamilySpec
)::Tuple{Bool,Vector{BitVector},Vector{BitVector}}
    stab_rank > 2 * MAX_EXACT_CODEWORD_RANK && return (false, BitVector[], BitVector[])

    x_rows, z_rows = BitVector[], BitVector[]
    is_css_form = true
    for (rx, rz) in zip(tanner_x, tanner_z)
        hx, hz = any(rx), any(rz)
        if hx && hz
            is_css_form = false
            break
        end
        hx && push!(x_rows, rx)
        hz && push!(z_rows, rz)
    end
    is_css_form && return try_css_codeword_rows(x_rows, z_rows, n, spec)

    stab_rank > MAX_EXACT_CODEWORD_RANK && return (false, BitVector[], BitVector[])
    rref_full = gf2_rref(BitVector[vcat(rx, rz) for (rx, rz) in zip(tanner_x, tanner_z)])
    bx = BitVector[row[1:n] for row in rref_full]
    bz = BitVector[row[(n + 1):(2 * n)] for row in rref_full]
    out_x, out_z = enumerate_stabilizers_to_span(bx, bz, n)
    return (true, out_x, out_z)
end

function select_check_rows(
    stab::Stabilizer, stab_rank::Int, spec::GateFamilySpec, method::Symbol
)::Tuple{Vector{BitVector},Vector{BitVector},Bool}
    H = stab_to_gf2(stab)
    m, n = size(H, 1), nqubits(stab)
    tanner_x = BitVector[BitVector(@view H[r, 1:n]) for r in 1:m]
    tanner_z = BitVector[BitVector(@view H[r, (n + 1):(2 * n)]) for r in 1:m]
    method === :tanner && return (tanner_x, tanner_z, false)

    ok, rows_x, rows_z = try_codeword_check_rows(tanner_x, tanner_z, n, stab_rank, spec)
    ok && return (rows_x, rows_z, true)
    method === :codeword && throw(ArgumentError(
        "method=:codeword requires stabilizer rank <= $MAX_EXACT_CODEWORD_RANK " *
        "(got rank $stab_rank); use method=:tanner for large qLDPC codes.",
    ))
    return (tanner_x, tanner_z, false)
end

# --- Colored-graph construction for GraphCombinations.jl ---

function build_automorphism_graph(
    rows_x::Vector{BitVector}, rows_z::Vector{BitVector}, n::Int, spec::GateFamilySpec
)::ColoredGraph
    b, n_checks = spec.block_size, length(rows_x)
    n_coord = b * n
    colors = Vector{Int}(undef, n_coord + n + n_checks)

    if !spec.swaps_xz
        for q in 1:n
            colors[2 * q - 1] = 1
            colors[2 * q] = 2
            colors[n_coord + q] = 3
        end
        fill!(@view(colors[(n_coord + n + 1):end]), 4)
    elseif spec.allows_swaps
        fill!(@view(colors[1:n_coord]), 1)
        fill!(@view(colors[(n_coord + 1):(n_coord + n)]), 2)
        fill!(@view(colors[(n_coord + n + 1):end]), 3)
    else
        # Unique color per qubit hub prevents any qubit swap.
        fill!(@view(colors[1:n_coord]), 1)
        for q in 1:n
            colors[n_coord + q] = 1 + q
        end
        fill!(@view(colors[(n_coord + n + 1):end]), 2 + n)
    end

    edges = Pair{Int,Int}[]
    sizehint!(edges, n_coord + 4 * n_checks)
    for q in 1:n, slot in 1:b
        push!(edges, (b * (q - 1) + slot) => (n_coord + q))
    end
    # 2-block: (x, z); 3-block F_2-linear: (x, z, x ⊻ z) has weight 2 for X, Y, Z and 0 for I.
    for c in 1:n_checks
        cv, rx, rz = n_coord + n + c, rows_x[c], rows_z[c]
        for q in 1:n
            bx, bz = rx[q], rz[q]
            (bx || bz) || continue
            base = b * (q - 1)
            bx && push!(edges, (base + 1) => cv)
            bz && push!(edges, (base + 2) => cv)
            b == 3 && (bx ⊻ bz) && push!(edges, (base + 3) => cv)
        end
    end
    return ColoredGraph(colors, edges)
end

# --- Single-qubit Clifford S_3 algebra and wreath-product composition ---

# Codes: 0x00=I, 0x01=H, 0x02=S, 0x03=SQRTX, 0x04=CXYZ, 0x05=CZYX.
# LOCAL_CLIFFORD_MUL[c_after + 1][c_before + 1] = code of (c_after ∘ c_before) mod Paulis.
const LOCAL_CLIFFORD_MUL = (
    (0x00, 0x01, 0x02, 0x03, 0x04, 0x05),
    (0x01, 0x00, 0x04, 0x05, 0x02, 0x03),
    (0x02, 0x05, 0x00, 0x04, 0x03, 0x01),
    (0x03, 0x04, 0x05, 0x00, 0x01, 0x02),
    (0x04, 0x03, 0x01, 0x02, 0x05, 0x00),
    (0x05, 0x02, 0x03, 0x01, 0x00, 0x04),
)

@inline compose_local_clifford(c_after::UInt8, c_before::UInt8)::UInt8 =
    @inbounds LOCAL_CLIFFORD_MUL[Int(c_after) + 1][Int(c_before) + 1]

@inline function local_clifford_code(s1::Int, s2::Int)::UInt8
    (s1 == 1 && s2 == 2) && return 0x00
    (s1 == 2 && s2 == 1) && return 0x01
    throw(ArgumentError("Invalid 2-block local permutation ($s1, $s2)."))
end

@inline function local_clifford_code(s1::Int, s2::Int, s3::Int)::UInt8
    # Under (b1, b2, b3) = (x, z, x ⊻ z), the unique zero slot is X->2, Z->1, Y->3.
    (s1 == 1 && s2 == 2 && s3 == 3) && return 0x00
    (s1 == 2 && s2 == 1 && s3 == 3) && return 0x01
    (s1 == 1 && s2 == 3 && s3 == 2) && return 0x02
    (s1 == 3 && s2 == 2 && s3 == 1) && return 0x03
    (s1 == 2 && s2 == 3 && s3 == 1) && return 0x04
    (s1 == 3 && s2 == 1 && s3 == 2) && return 0x05
    throw(ArgumentError("Invalid 3-block local permutation ($s1, $s2, $s3)."))
end

function decompose_coordinate_perm(
    coord_perm::AbstractVector{Int}, n::Int, b::Int
)::Tuple{Vector{Int},Vector{UInt8}}
    qubit_perm, local_cliffs = Vector{Int}(undef, n), Vector{UInt8}(undef, n)
    @inbounds for q in 1:n
        base = b * (q - 1)
        dst_q = fld(coord_perm[base + 1] - 1, b) + 1
        qubit_perm[q] = dst_q
        db = b * (dst_q - 1)
        local_cliffs[q] = b == 2 ?
            local_clifford_code(coord_perm[base + 1] - db, coord_perm[base + 2] - db) :
            local_clifford_code(coord_perm[base + 1] - db, coord_perm[base + 2] - db, coord_perm[base + 3] - db)
    end
    return (qubit_perm, local_cliffs)
end

function compose_automorphism_word(
    gens::Vector{CodeAutomorphism{P,C}}, word::Vector{Int}, n::Int
)::Tuple{Vector{Int},Vector{UInt8}} where {P,C}
    qubit_perm, local_cliffs = collect(1:n), zeros(UInt8, n)
    @inbounds for gen_idx in word
        g = gens[gen_idx]
        for q in 1:n
            wire = qubit_perm[q]
            local_cliffs[q] = compose_local_clifford(g.local_cliffords[wire], local_cliffs[q])
            qubit_perm[q] = g.qubit_perm[wire]
        end
    end
    return (qubit_perm, local_cliffs)
end

# --- Direct application and exact stabilizer/logical extraction ---

function foreach_local_and_swap(f, qubit_perm::Vector{Int}, local_cliffs::Vector{UInt8})::Nothing
    @inbounds for q in eachindex(local_cliffs)
        code = local_cliffs[q]
        code == 0x01 && f(sHadamard(q))
        code == 0x02 && f(sPhase(q))
        code == 0x03 && f(sSQRTX(q))
        code == 0x04 && f(sCXYZ(q))
        code == 0x05 && f(sCZYX(q))
    end
    foreach_swap((a, b) -> f(sSWAP(a, b)), qubit_perm)
    return nothing
end

function foreach_pauli_gate(f, p::PauliOperator)::Nothing
    for q in 1:nqubits(p)
        x, z = p[q]
        x && !z && f(sX(q))
        !x && z && f(sZ(q))
        x && z && f(sY(q))
    end
    return nothing
end

function apply_local_and_swaps!(
    state::AbstractStabilizer, qubit_perm::Vector{Int}, local_cliffs::Vector{UInt8}; phases::Bool=true
)
    foreach_local_and_swap(g -> apply!(state, g; phases), qubit_perm, local_cliffs)
    return state
end

function stabilizer_component!(acc::PauliOperator, p::PauliOperator, stabs, destabs)::Nothing
    zero!(acc)
    for j in eachindex(stabs)
        comm(p, destabs, j) != 0x00 && mul_left!(acc, stabs, j)
    end
    return nothing
end

function build_code_automorphism(
    qubit_perm::Vector{Int}, local_cliffs::Vector{UInt8}, basis::MixedDestabilizer
)
    stabs, destabs = stabilizerview(basis), destabilizerview(basis)
    logx, logz = logicalxview(basis), logicalzview(basis)
    r, k = length(stabs), length(logx)

    # Stabilizer phase correction via conjugate destabilizers, then commuted after base gates.
    p_before = zero(logx[1])
    if r > 0
        s_imgs = apply_local_and_swaps!(copy(stabs), qubit_perm, local_cliffs)
        expected = zero(p_before)
        for i in 1:r
            img = s_imgs[i]
            stabilizer_component!(expected, img, stabs, destabs)
            img.phase[] != expected.phase[] && mul_left!(p_before, destabs, i)
        end
        p_before.phase[] = 0x00
    end
    pauli_after = apply_local_and_swaps!(Stabilizer([p_before]), qubit_perm, local_cliffs)[1]
    pauli_after.phase[] = 0x00

    # Batched extraction of the exact k-qubit logical CliffordOperator including phases.
    log_imgs = Stabilizer(vcat(tab(logx), tab(logz)))
    apply_local_and_swaps!(log_imgs, qubit_perm, local_cliffs)
    foreach_pauli_gate(g -> apply!(log_imgs, g), pauli_after)

    lop = zero(CliffordOperator, k)
    ltab = tab(lop)
    acc = zero(p_before)
    for row_idx in 1:(2 * k)
        img = log_imgs[row_idx]
        stabilizer_component!(acc, img, stabs, destabs)
        for a in 1:k
            ax, az = comm(img, logz, a) != 0x00, comm(img, logx, a) != 0x00
            ltab[row_idx, a] = (ax, az)
            if ax && !az
                mul_left!(acc, logx, a)
            elseif !ax && az
                mul_left!(acc, logz, a)
            elseif ax && az
                # mul_left!(acc, l) computes l * acc, so logz then logx gives L^X_a * L^Z_a = -i * L^Y_a.
                mul_left!(acc, logz, a)
                mul_left!(acc, logx, a)
                acc.phase[] = (acc.phase[] + 0x01) & 0x03
            end
        end
        ltab.phases[row_idx] = (img.phase[] - acc.phase[]) & 0x03
    end
    return CodeAutomorphism(qubit_perm, local_cliffs, pauli_after, lop)
end

# --- Validation and Algorithms 1 & 2: code_automorphisms ---

function validate_code_and_basis(stab::Stabilizer, basis::MixedDestabilizer)::Nothing
    n = nqubits(stab)
    nqubits(basis) == n || throw(DimensionMismatch("basis has $(nqubits(basis)) qubits, expected $n."))
    length(logicalxview(basis)) >= 1 || throw(ArgumentError("Code must encode at least one logical qubit (k >= 1); got k = 0."))

    stabs, destabs = stabilizerview(basis), destabilizerview(basis)
    logx, logz = logicalxview(basis), logicalzview(basis)
    _, _, r_stab = canonicalize!(copy(stab); ranks=true)
    r_stab == length(stabs) || throw(ArgumentError(
        "basis stabilizer rank ($(length(stabs))) does not match code stabilizer rank ($r_stab)."
    ))
    acc = zero(logx[1])
    for i in eachindex(stab)
        row = stab[i]
        for j in eachindex(stabs)
            comm(row, stabs, j) == 0x00 || throw(ArgumentError("Code stabilizer row $i anticommutes with basis stabilizer $j."))
        end
        for a in eachindex(logx)
            (comm(row, logx, a) == 0x00 && comm(row, logz, a) == 0x00) ||
                throw(ArgumentError("Code stabilizer row $i does not commute with logical qubit $a."))
        end
        stabilizer_component!(acc, row, stabs, destabs)
        row == acc || throw(ArgumentError("Code stabilizer row $i does not match the signed stabilizer group of `basis`."))
    end
    return nothing
end

@inline resolve_automorphism_basis(::DefaultAutomorphismBasis, stab::Stabilizer) = MixedDestabilizer(stab)
@inline resolve_automorphism_basis(basis::MixedDestabilizer, ::Stabilizer) = copy(basis)

"""
    code_automorphisms(code; gate_set=:swap_clifford, method=:auto, basis=...) -> CodeAutomorphismGroup

Compute the physical automorphism group of a stabilizer code.

The `code` is an `AbstractQECC`, `Stabilizer`, or `MixedDestabilizer`. Implements Algorithms 1
and 2 of [sayginel2024fault](@cite) for `gate_set` via `GraphCombinations.jl`.

# Keyword Arguments
- `gate_set::Symbol = :swap_clifford`: `:swap`, `:swap_hadamard`, `:swap_clifford`,
  `:transversal_hadamard`, or `:transversal_clifford`.
- `method::Symbol = :auto`: `:auto` (`:codeword` for small/medium codes, `:tanner` for large
  qLDPC codes), `:codeword` (exact basis-independent low-weight codeword graph), or `:tanner`
  (colored Tanner graph preserving redundant checks).
- `basis::MixedDestabilizer`: optional canonical logical basis (validated against `code` and
  copied defensively).

# Examples
```jldoctest
julia> using QuantumClifford.ECC

julia> ECC.group_order(code_automorphisms(Steane7(); gate_set=:swap))
168
```

See also [`logical_clifford_subgroup`](@ref), [`find_automorphism`](@ref).
"""
function code_automorphisms(
    code::Union{AbstractQECC,Stabilizer};
    gate_set::Symbol=:swap_clifford,
    method::Symbol=:auto,
    basis::Union{DefaultAutomorphismBasis,MixedDestabilizer}=DefaultAutomorphismBasis(),
)
    spec, validated_method = resolve_gate_set(gate_set), validate_method(method)
    stab = parity_checks(code)
    for i in 1:length(stab), j in (i + 1):length(stab)
        comm(stab, i, j) == 0x00 ||
            throw(ArgumentError("Input stabilizer rows $i and $j anticommute; expected a commuting stabilizer code."))
    end
    resolved_basis = resolve_automorphism_basis(basis, stab)
    validate_code_and_basis(stab, resolved_basis)
    return compute_code_automorphisms(stab, resolved_basis, spec, validated_method)
end

function code_automorphisms(
    basis::MixedDestabilizer; gate_set::Symbol=:swap_clifford, method::Symbol=:auto
)
    spec, validated_method = resolve_gate_set(gate_set), validate_method(method)
    length(logicalxview(basis)) >= 1 || throw(ArgumentError("Code must encode at least one logical qubit (k >= 1); got k = 0."))
    basis_copy = copy(basis)
    return compute_code_automorphisms(copy(stabilizerview(basis_copy)), basis_copy, spec, validated_method)
end

function compute_code_automorphisms(
    stab::Stabilizer, basis::MixedDestabilizer, spec::GateFamilySpec, method::Symbol
)
    n, k = nqubits(stab), length(logicalxview(basis))
    rows_x, rows_z, exact_code_group = select_check_rows(stab, length(stabilizerview(basis)), spec, method)
    b, n_coord = spec.block_size, spec.block_size * n
    coord_aut = restrict_to(
        graph_automorphism_group(build_automorphism_graph(rows_x, rows_z, n, spec)),
        1:n_coord;
        reindex=true,
    )

    P_type, C_type = typeof(zero(logicalxview(basis)[1])), typeof(one(CliffordOperator, k))
    gens = CodeAutomorphism{P_type,C_type}[]
    for perm in graph_generators(coord_aut)
        all(i -> perm[i] == i, 1:n_coord) && continue
        qubit_perm, local_cliffs = decompose_coordinate_perm(perm, n, b)
        push!(gens, build_code_automorphism(qubit_perm, local_cliffs, basis))
    end
    return CodeAutomorphismGroup(n, k, spec.name, exact_code_group, basis, graph_group_order(coord_aut), gens)
end

# --- Algorithm 3: packed GF(2) symplectic subgroup & depth-1 synthesis ---

function pack_symplectic_matrix(op::CliffordOperator)::Matrix{UInt64}
    k = nqubits(op)
    dim = 2 * k
    M = zeros(UInt64, max(1, (dim + 63) >> 6), dim)
    t = tab(op)
    @inbounds for r in 1:dim, q in 1:k
        x, z = t[r, q]
        x && (M[((q - 1) >> 6) + 1, r] |= UInt64(1) << ((q - 1) & 63))
        z && (M[((k + q - 1) >> 6) + 1, r] |= UInt64(1) << ((k + q - 1) & 63))
    end
    return M
end

function mul_symplectic_gf2!(C::Matrix{UInt64}, A::Matrix{UInt64}, B::Matrix{UInt64})::Matrix{UInt64}
    fill!(C, UInt64(0))
    nwords, dim = size(A)
    @inbounds for r in 1:dim, w in 1:nwords
        bits = A[w, r]
        base_col = (w - 1) << 6
        while bits != 0
            j = base_col + trailing_zeros(bits) + 1
            for bw in 1:nwords
                C[bw, r] ⊻= B[bw, j]
            end
            bits &= bits - UInt64(1)
        end
    end
    return C
end

"""
    logical_clifford_subgroup(aut_group::CodeAutomorphismGroup; max_group_size=100_000) -> LogicalCliffordSubgroup
    logical_clifford_subgroup(code; gate_set=:swap_clifford, method=:auto, basis=..., max_group_size=100_000)

Enumerate the logical Clifford operators (modulo logical Paulis) realized by a code.

Runs a BFS over the generators of `aut_group` (or of `code`) on packed `2k × 2k` binary
symplectic matrices, recording a shortest generator word for each reachable logical action.

# Examples
```jldoctest
julia> using QuantumClifford.ECC

julia> ECC.group_order(logical_clifford_subgroup(Steane7()))
6
```

See also [`code_automorphisms`](@ref), [`find_automorphism`](@ref).
"""
function logical_clifford_subgroup(
    aut_group::CodeAutomorphismGroup{MD,P,C}; max_group_size::Int=100_000
) where {MD,P,C}
    max_group_size >= 1 || throw(ArgumentError("max_group_size must be positive."))
    id_mat = pack_symplectic_matrix(one(CliffordOperator, aut_group.k))

    gen_mats, gen_indices, logical_gens = Matrix{UInt64}[], Int[], C[]
    seen = Set{Matrix{UInt64}}([id_mat])
    for (idx, aut) in enumerate(aut_group.generators)
        M = pack_symplectic_matrix(aut.logical_action)
        if !(M in seen)
            push!(seen, M)
            push!(gen_mats, M)
            push!(gen_indices, idx)
            push!(logical_gens, aut.logical_action)
        end
    end

    symp_to_word = Dict{Matrix{UInt64},Vector{Int}}(id_mat => Int[])
    queue, queue_words = Matrix{UInt64}[id_mat], Vector{Vector{Int}}([Int[]])
    scratch = similar(id_mat)
    head, truncated = 1, false
    while head <= length(queue) && !truncated
        cur, cur_word = queue[head], queue_words[head]
        head += 1
        for g_pos in eachindex(gen_mats)
            mul_symplectic_gf2!(scratch, cur, gen_mats[g_pos])
            haskey(symp_to_word, scratch) && continue
            if length(symp_to_word) >= max_group_size
                truncated = true
                break
            end
            nxt, nxt_word = copy(scratch), push!(copy(cur_word), gen_indices[g_pos])
            symp_to_word[nxt] = nxt_word
            push!(queue, nxt)
            push!(queue_words, nxt_word)
        end
    end
    return LogicalCliffordSubgroup(aut_group, length(symp_to_word), truncated, symp_to_word, logical_gens)
end

function logical_clifford_subgroup(
    code::Union{AbstractQECC,Stabilizer};
    gate_set::Symbol=:swap_clifford,
    method::Symbol=:auto,
    basis::Union{DefaultAutomorphismBasis,MixedDestabilizer}=DefaultAutomorphismBasis(),
    max_group_size::Int=100_000,
)
    return logical_clifford_subgroup(code_automorphisms(code; gate_set, method, basis); max_group_size)
end

function logical_clifford_subgroup(
    basis::MixedDestabilizer;
    gate_set::Symbol=:swap_clifford,
    method::Symbol=:auto,
    max_group_size::Int=100_000,
)
    return logical_clifford_subgroup(code_automorphisms(basis; gate_set, method); max_group_size)
end

const AutomorphismTarget = Union{AbstractCliffordOperator,AbstractVector{<:AbstractCliffordOperator}}

target_fits_k(op::Union{CliffordOperator,PauliOperator}, k::Int)::Bool = nqubits(op) == k
target_fits_k(op::AbstractCliffordOperator, k::Int)::Bool = all(q -> 1 <= q <= k, affectedqubits(op))
target_fits_k(ops::AbstractVector{<:AbstractCliffordOperator}, k::Int)::Bool = all(op -> target_fits_k(op, k), ops)

function target_to_clifford(op::CliffordOperator, k::Int)
    nqubits(op) == k || throw(DimensionMismatch("Target CliffordOperator has $(nqubits(op)) qubits, expected k = $k."))
    return op
end

function target_to_clifford(op::AbstractCliffordOperator, k::Int)
    target_fits_k(op, k) || throw(DimensionMismatch("Target operator does not fit logical qubit count k = $k."))
    c = one(CliffordOperator, k)
    apply!(Stabilizer(tab(c)), op; phases=true)
    return c
end

function target_to_clifford(ops::AbstractVector{<:AbstractCliffordOperator}, k::Int)
    target_fits_k(ops, k) || throw(DimensionMismatch("Target gate sequence acts outside logical qubits 1:$k."))
    c = one(CliffordOperator, k)
    s = Stabilizer(tab(c))
    for op in ops
        apply!(s, op; phases=true)
    end
    return c
end

"""
    in(target, sub::LogicalCliffordSubgroup) -> Bool

Return `true` if `target` belongs to `sub` modulo logical Paulis.

The `target` is a `CliffordOperator`, symbolic Clifford gate, or vector of Clifford gates.
If [`istruncated`](@ref)`(sub)` is `true`, `true` is exact while `false` means `target` was not reached within `max_group_size`.
"""
function Base.in(target::AutomorphismTarget, sub::LogicalCliffordSubgroup)::Bool
    k = sub.automorphism_group.k
    target_fits_k(target, k) || return false
    return haskey(sub.symplectic_to_word, pack_symplectic_matrix(target_to_clifford(target, k)))
end

"""
    find_automorphism(sub::LogicalCliffordSubgroup, target; match_phases=true) -> CodeAutomorphism

Synthesize a depth-1 fault-tolerant [`CodeAutomorphism`](@ref) realizing `target`.

Implements Algorithm 3 of [sayginel2024fault](@cite), where `target` is a `CliffordOperator`,
symbolic gate, or gate vector. With `match_phases=true` (default), logical Pauli sign
adjustments are folded into [`pauli_correction`](@ref) so [`logical_action`](@ref)`(aut) == target`; with
`match_phases=false`, [`logical_action`](@ref)`(aut)` reports the exact realized phases.

Throws [`AutomorphismNotFoundError`](@ref) if `target` is absent, or `DimensionMismatch` if
`target` does not match `code_k(sub)`.
"""
function find_automorphism(
    sub::LogicalCliffordSubgroup{MD,P,C}, target::AutomorphismTarget; match_phases::Bool=true
)::CodeAutomorphism{P,C} where {MD,P,C}
    G = sub.automorphism_group
    target_op = target_to_clifford(target, G.k)
    M = pack_symplectic_matrix(target_op)
    haskey(sub.symplectic_to_word, M) || throw(AutomorphismNotFoundError(G.k, sub.order, sub.truncated))

    qubit_perm, local_cliffs = compose_automorphism_word(G.generators, sub.symplectic_to_word[M], G.n)
    aut = build_code_automorphism(qubit_perm, local_cliffs, G.basis)
    match_phases || return aut

    got_tab, tgt_tab = tab(aut.logical_action), tab(target_op)
    logx, logz = logicalxview(G.basis), logicalzview(G.basis)
    extra_pauli = zero(aut.pauli_correction)
    needs_extra = false
    for a in 1:G.k
        if got_tab.phases[a] != tgt_tab.phases[a]
            mul_left!(extra_pauli, logz, a)
            got_tab.phases[a] = tgt_tab.phases[a]
            needs_extra = true
        end
        if got_tab.phases[G.k + a] != tgt_tab.phases[G.k + a]
            mul_left!(extra_pauli, logx, a)
            got_tab.phases[G.k + a] = tgt_tab.phases[G.k + a]
            needs_extra = true
        end
    end
    needs_extra || return aut

    extra_pauli.phase[] = 0x00
    extra_after = apply_local_and_swaps!(Stabilizer([extra_pauli]), qubit_perm, local_cliffs)[1]
    mul_left!(aut.pauli_correction, extra_after)
    aut.pauli_correction.phase[] = 0x00
    return aut
end
