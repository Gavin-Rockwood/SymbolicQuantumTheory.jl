# julia --startup-file=no --project=. -O0 benchmark/expression_runtime.jl [SOURCE_ROOT] [--require-zero]
# The temporary source copy instruments backend entry points and is deleted on exit.
const CHILD = "--instrumented"
if CHILD ∉ ARGS
    arguments = filter(!=("--require-zero"), ARGS)
    root = isempty(arguments) ? joinpath(@__DIR__, "..") : only(arguments)
    mktempdir() do copy_root
        cp(joinpath(root, "src"), joinpath(copy_root, "src"))
        for file in ("Project.toml", "Manifest.toml")
            isfile(joinpath(root, file)) && cp(joinpath(root, file), joinpath(copy_root, file))
        end

        function instrument(header, insertion; basename_filter=nothing)
            matches = [(file, line) for (dir, _, files) in walkdir(joinpath(copy_root, "src"))
                       for name in files if endswith(name, ".jl") &&
                           (basename_filter === nothing || name == basename_filter)
                       for file in (joinpath(dir, name),)
                       for line in eachline(file) if line == header]
            file, line = only(matches)
            write(file, replace(read(file, String), line * "\n" => line * "\n" * insertion * "\n"))
        end

        instrument("abstract type AbstractMap end", raw"""
        const runtime_probe_enabled = Ref(false)
        const runtime_probe_counts = Dict{Symbol,Int}()
        function runtime_probe!(key)
            runtime_probe_enabled[] || return nothing
            runtime_probe_counts[key] = get(runtime_probe_counts, key, 0) + 1
            return nothing
        end
        """)
        instrument("        check_defining_data(method)", "        runtime_probe!(:construction)"; basename_filter="maps.jl")
        for (header, counter) in (
            ("function Base.:(∘)(outer::Map, inner::Map)", :composition),
            ("function interpret_canonical(expr::CanonicalExpr, relations)", :interpretation),
            ("function evaluate(map::Map, argument, relations=Relations())", :evaluation),
            ("function generate_map(expr::CanonicalExpr, relations::Relations=Relations())", :generation),
        )
            instrument(header, "    runtime_probe!(:$counter)")
        end
        flags = "--require-zero" in ARGS ? ["--require-zero"] : String[]
        run(`$(Base.julia_cmd()) --startup-file=no --project=$copy_root -O0 $(@__FILE__) $CHILD $flags`)
    end
    exit()
end

using LinearAlgebra: exp
include("joint_fock.jl")
include("dressed_amplitudes.jl")
const SQT = SymbolicQuantumTheory
const nonzero_paths = String[]
const phases = (:construction, :interpretation, :composition, :evaluation, :generation)

function sample(f, name)
    cold = @timed f()
    warm = @timed f()
    isequal(cold.value, warm.value) || error("cold and warm results differ for $name")
    empty!(SQT.runtime_probe_counts)
    SQT.runtime_probe_enabled[] = true
    value = try
        f()
    finally
        SQT.runtime_probe_enabled[] = false
    end
    counts = NamedTuple{phases}(Tuple(get(SQT.runtime_probe_counts, key, 0) for key in phases))
    println(name, " ", counts, " cold_s=", cold.time, " warm_s=", warm.time,
            " warm_bytes=", warm.bytes, " result=", repr(value))
    return value, counts
end

function symbolic_sample(f, name)
    value, counts = sample(f, name)
    all(iszero, counts) || push!(nonzero_paths, name)
    return value
end

H5, ψ, energy, facts = h5_transition_inputs()
value = symbolic_sample("H5 full transition") do
    simplify(ψ(1)' * H5 * ψ(1) - ψ(0)' * H5 * ψ(0), facts)
end
@assert isequal(value, energy)
H = HilbertSpace(:runtime_probe; dimension=2)
mode = FockMode(:runtime_leaf)
@variables ω
name_frequency = @procedure (b,) begin
    @step simplify facts
    @step parameterize ω => b.N relations=facts
end
frequency_term = energy * mode.N
restored = symbolic_sample("Procedure coefficient round trip") do
    effective, history = name_frequency(frequency_term, mode)
    @assert isequal(history[ω], energy)
    substitute(effective, history)
end
@assert isequal(restored, frequency_term)
partner = FockMode(:runtime_partner)
exchange, pair = mode.a' * partner.a, mode.a' * partner.a'
coupling = ω * exchange + ω * exchange' - ω * pair - ω * pair'
grouped = symbolic_sample("Shared coupling coefficient") do
    collect_like_coefficients(coupling)
end
@assert grouped == ω * (exchange + exchange' - pair - pair')
pair_energy = symbolic_sample("Coupled oscillator perturbation") do
    H0 = 5 * mode.N + 3 * partner.N
    initial = mode.fock(1) * partner.fock(0)
    correction = perturbation(H0, exchange + exchange', initial; order=2, parameter=ω)
    correction.energy_coefficients[3]
end
@assert pair_energy == 1 // 2
@variables level_index
left_spectrum = operator(:E, H; properties=(SelfAdjoint(),))
spectral = symbolic_sample("Indexed eigenstate and spectral resolution") do
    state = eigenket(:level, left_spectrum; index=level_index)
    energy = eigenvalue(left_spectrum, state)
    (simplify(state' * state), simplify(sum(energy * state * state', level_index)))
end
@assert spectral == (1, left_spectrum)
projected_population = symbolic_sample("Dressed occupation") do
    result = perturbation(5mode.N + 3partner.N, exchange + exchange',
                          mode.fock(1) * partner.fock(0); parameter=1)
    only(transform(partner.N, result))
end
@assert projected_population == 1 // 4

# Probe the projection cell independently of the perturbative solve.
let a = Boson(:projection_left), b = Boson(:projection_right)
    rows = (a.fock(1) * b.fock(0), a.fock(0) * b.fock(1))
    link = a.a' * b.a + a.a * b.a'
    dressed = perturbation(5a.N + 3b.N, link, first(rows); order=2, parameter=1)
    projected = symbolic_sample("Dressed amplitudes") do
        map(row -> numerical(simplify(row' * dressed.state)), rows)
    end
    @assert projected == (7 // 8, 1 // 2)
end
leaves = symbolic_sample("Canonical leaf construction") do
    A = operator(:named_operator, H)
    (ket(:named_ket, H), bra(:named_bra, H), ket(basis_vector(H, 1)),
     A, mode.D(1 // 2), A^0, ket(zero(H)))
end
@assert map(quantum_role, leaves) == (:ket, :bra, :ket, :operator, :operator, :operator, :ket)
# A known core composition, evaluation, and explicit interpretation/generation
# verify that zero counters in the symbolic case cannot come from an inactive probe.
ψ₁ = ket(basis_vector(H, 1))
value, positive = sample("Explicit realization") do
    map = generate_map(ψ₁)
    interpret(ψ₁)
    evaluate(identitymap(H) ∘ identitymap(H), basis_vector(H, 1))
    map
end
@assert value isa Map && all(>(0), positive) positive

@algebra RuntimeBell HilbertSpace(:runtime_bell; dimension=2) begin
    @hermitian X Y Z
    @commutators begin
        [Z, X] => 2im * Y
        [Z, Y] => -2im * X
    end
    @basis bit(n ∈ 0:1) begin
        @action X => bit(1 - n)
        @action Y => im * (1 - 2n) * bit(1 - n)
        @eigen Z => 1 - 2n
    end
end
left, right = RuntimeBell(:runtime_left), RuntimeBell(:runtime_right)
bell = (1 // 2 + im // 2) * (left.bit(0) * right.bit(0) + left.bit(1) * right.bit(1))
ρ = density(bell)
reduced = symbolic_sample(() -> ptrace(ρ, right), "Bell reduction")
matrix = symbolic_sample(() -> operator_matrix(reduced, left.bit), "Bell reduced matrix")
@assert matrix == [1//2 0; 0 1//2]
fallback = symbolic_sample(() -> ptrace(ρ, right; max_terms=0), "Held partial trace")
@assert quantum_role(fallback) === :operator
@assert occursin("ptrace", repr(fallback))
@assert simplify(tr(fallback); max_terms=0) == 1

unknown = ket(:unknown_probe, left.space)
overlap = unknown' * left.bit(0)
held = symbolic_sample(() -> simplify(overlap), "Unknown overlap")
@assert isequal(interpret(held), interpret(overlap))
displayed = symbolic_sample("Dirac display") do
    (repr(MIME"text/plain"(), overlap), repr(MIME"text/latex"(), overlap))
end
@assert occursin("unknown_probe", displayed[1]) && occursin(raw"unknown\_probe", displayed[2])
local_overlap = symbolic_sample("Local overlap with superposition") do
    simplify((left.bit(0) + im * left.bit(1))' * (left.bit(0) + left.bit(1)))
end
@assert local_overlap == 1 - im

core = dense_domain(left.space, VectorSpace(:runtime_dense, ComplexField()))
restricted = operator(Map(:runtime_restricted, Hom(core, left.space)))
restricted_result, conditions, result_conditions = symbolic_sample("Restricted operator") do
    # The map itself is explicitly supplied. Measure its action and all
    # condition queries on the canonical expression after import.
    word = restricted * left.bit(0)
    pending = domain_conditions(word)
    result = simplify(word)
    return result, pending, domain_conditions(result)
end
@assert !isempty(conditions) && Set(result_conditions) == Set(conditions)

@variables θ
generator = (-im * θ / 2) * left.Z
rotated = symbolic_sample(() -> transform(left.X; generator), "Generator rotation")
mx, mz = [0 1; 1 0], [1 0; 0 -1]
angle = 0.37
U = exp((-im * angle / 2) * mz)
@assert numerical.(operator_matrix(substitute(rotated, θ => angle), left.bit)) ≈ U * mx * U'

rule_operator = operator(:rule_operator, H)
rule_word = rule_operator * rule_operator
premise = Assumption(rule_operator, Property(:runtime_rule_enabled))
rule = RewriteRule(rule_word, rule_operator^0; premises=(premise,))
algebra = QAlgebra(H; products=(rule,))
rule_facts = extend(Relations(), premise)
validated = symbolic_sample("Scoped rewrite validation") do
    (simplify(rule_word, algebra), simplify(rule_word, algebra, rule_facts))
end
@assert validated == (rule_word, rule_operator^0)

properties = symbolic_sample("Property queries") do
    (satisfies(left.Z, SelfAdjoint()), satisfies(exp(generator), Unitary()),
     satisfies(left.bit(0) * right.bit(1), Normalized()))
end
@assert all(properties)

joint = symbolic_sample("Joint basis action") do
    simplify(left.X * right.Z * (left.bit(0) * right.bit(1)))
end
@assert joint == -1 * (left.bit(1) * right.bit(1))

trace_facts = Relations(; assumptions=(Assumption(θ, Nonzero()),))
reduced_trace = symbolic_sample("Trace of Bell reduction") do
    simplify(tr(reduced; relations=trace_facts), trace_facts)
end
local_trace = symbolic_sample("Expanded local trace") do
    simplify(expand(tr(left.Z; relations=trace_facts), trace_facts), trace_facts)
end
bell_expectation = symbolic_sample(() -> expectation(bell, left.Z), "Bell expectation")
@assert (reduced_trace, local_trace, bell_expectation) == (1, 0, 0)

function probe_measurement()
    state = left.bit(0)
    return measurement(state, left.X^0, state * state')
end

measured = symbolic_sample("Single-system measurement") do
    outcome = probe_measurement()
    return (outcome.probability, occursin("probability", repr(MIME"text/plain"(), outcome)))
end
@assert measured == (1, true)
evidence, evidence_counts = sample(() -> probe_measurement().map isa Map, "Explicit measurement evidence")
@assert evidence && evidence_counts.generation > 0

if isdefined(SQT, :FermionModes)
    lattice = Lattice(3)
    fermions = FermionModes(:runtime_fermions, lattice)
    hopped, sign, number = symbolic_sample("Fermion occupation actions") do
        H = -sum(fermions.c(i)' * fermions.c(j) + fermions.c(j)' * fermions.c(i)
                 for (i, j) in bonds(lattice))
        return (simplify(H * fermions.fock(2 => 1)),
                simplify(fermions.c(2) * fermions.fock(1 => 1, 2 => 1)),
                simplify(fermions.fock(1 => 1, 2 => 1)' * fermions.N(2) * fermions.fock(1 => 1, 2 => 1)))
    end
    @assert hopped == (-1) * fermions.fock(1 => 1) + (-1) * fermions.fock(3 => 1)
    @assert sign == -fermions.fock(1 => 1) && number == 1
    oscillators = BosonModes(:runtime_bosons, 2)
    occupation = symbolic_sample("Boson occupation action") do
        simplify(oscillators.a(1) * oscillators.fock(1 => 10_000, 2 => 3))
    end
    @assert occupation == 100 * oscillators.fock(1 => 9_999, 2 => 3)
    @variables i j
    formal = FermionModes(:runtime_formal_fermions)
    indexed = symbolic_sample("Indexed fermion anticommutator") do
        simplify(anticommutator(formal.c(i), formal.c(j)'))
    end
    @assert indexed == delta(i, j) * formal.c(i)^0
    @assert free_indices(indexed) == Set((i, j))
    sum_status = symbolic_sample("Held indexed mode sum") do
        total = sum(formal.c[i]' * formal.c[j], (i, j))
        return isempty(free_indices(total)) && expand(total) === total
    end
    @assert sum_status
    bosons = BosonModes(:runtime_formal_bosons)
    indices, background_number = symbolic_sample("Sparse boson background") do
        state = bosons.fock(i => 1, j => 2; default=5)
        background = bosons.fock(2 => 3; default=5)
        return free_indices(state), simplify(bosons.N(1) * background)
    end
    @assert indices == Set((i, j))
    @assert background_number == 5 * bosons.fock(2 => 3; default=5)
end

@algebra RuntimeLocalSpin begin
    @operator Sx(i)
    @operator Sy(i)
    @operator Sz(i)
    @commutators begin
        [Sx(i), Sy(j)] => im * delta(i,j) * Sz(i)
    end
end

@algebra RuntimeGuardedWords begin
    @operator B(i)
    @relations begin
        @when (j == i+1) B(i)*B(j)*B(i) == B(j)*B(i)*B(j)
    end
end

@variables spin_i spin_j
same_site = Relations(equations=(Equation(spin_j,spin_i),))
nearby_sites = Relations(equations=(Equation(spin_j,spin_i+1),))
spin_result = symbolic_sample("Declared indexed spin commutator") do
    simplify(commutator(RuntimeLocalSpin.Sx(spin_i), RuntimeLocalSpin.Sy(spin_j)), same_site)
end
@assert spin_result == im * RuntimeLocalSpin.Sz(spin_i)

pending_spin = symbolic_sample("Declared indexed spin with pending delta") do
    simplify(commutator(RuntimeLocalSpin.Sx(spin_i), RuntimeLocalSpin.Sy(spin_j)))
end
@assert pending_spin == im * delta(spin_i,spin_j) * RuntimeLocalSpin.Sz(spin_i)

guarded_word = RuntimeGuardedWords.B(spin_i)*RuntimeGuardedWords.B(spin_j)*RuntimeGuardedWords.B(spin_i) -
               RuntimeGuardedWords.B(spin_j)*RuntimeGuardedWords.B(spin_i)*RuntimeGuardedWords.B(spin_j)
guarded_result = symbolic_sample("Declared indexed guarded equality") do
    simplify(guarded_word, nearby_sites)
end
@assert guarded_result == simplify(0 * operator(identitymap(RuntimeGuardedWords.space)))

@variables site_count site spin
@algebra RuntimeSpinSum begin
    @operator S(i ∈ 1:site_count, σ ∈ (-1, 1))
end

spin_sites = RuntimeSpinSum(:runtime_spin_sum)
finite_spin_sum = symbolic_sample("Inferred site and spin sum") do
    held = sum(spin_sites.S[site, spin], (site, spin))
    @assert free_indices(held) == Set((site_count,))
    @assert expand(held) === held
    return expand(substitute(held, Dict(site_count => 2)))
end
@assert finite_spin_sum == spin_sites.S(1, -1) + spin_sites.S(1, 1) +
                           spin_sites.S(2, -1) + spin_sites.S(2, 1)

ordered_modes = multiparticle(π/2, 2; name=:runtime_ordered_modes)
single = ordered_modes.fock(1 => 1)
pair = ordered_modes.fock(1 => 1, 2 => 1)
lowered, raised = symbolic_sample("Multiparticle ordered ladder phases") do
    (simplify(ordered_modes.a[2] * pair), simplify(ordered_modes.a[2]' * single))
end
@assert lowered == -im * single && raised == im * pair

capped_modes = multiparticle(π/2, 2; max_occupation=1, name=:runtime_capped_modes)
at_limit = capped_modes.fock(1 => 1, 2 => 1)
selected, blocked = symbolic_sample("Multiparticle occupation cap") do
    (simplify(capped_modes.Pmax[2] * at_limit), simplify(capped_modes.a[2]' * at_limit))
end
@assert selected == at_limit && blocked == simplify(0 * at_limit)

@variables statistical_angle
symbolic_modes = multiparticle(statistical_angle, 2; name=:runtime_symbolic_modes)
symbolic_source, symbolic_target = symbolic_modes.fock(1 => 1, 2 => 1), symbolic_modes.fock(1 => 1)
symbolic_phase = symbolic_sample("Multiparticle symbolic ladder phase") do
    simplify(symbolic_target' * symbolic_modes.a[2] * symbolic_source)
end
@assert simplify(substitute(QExpr(symbolic_phase), statistical_angle => π/2)) === -im

double_occupation = symbolic_modes.fock(1 => 1, 2 => 2)
composed_action = symbolic_sample("Multiparticle composed symbolic ladder actions") do
    simplify(symbolic_modes.a[2]' * symbolic_modes.a[2] * double_occupation)
end
@assert composed_action == 2 * double_occupation

sector_modes = BosonModes(:runtime_sector_modes, 2)
sector_hop = sector_modes.a[1]' * sector_modes.a[2]
sector_occupied = sector_modes.fock(2 => 1)
sector_blocks = symbolic_sample("Occupation-sector matrix blocks") do
    sector_vacuum, sector_single = sector(sector_modes, 0), sector(sector_modes, 1)
    (length(sector_single), particle_number(sector_occupied), particle_change(sector_hop),
     operator_matrix(sector_hop, sector_single),
     operator_matrix(sector_modes.a[2], sector_vacuum, sector_single),
     operator_matrix(sector_modes.a[1]', sector_single, sector_vacuum))
end
single_count, total, change, whole_hop, vacuum_row, vacuum_column = sector_blocks
@assert (single_count, total, change) == (2, 1, 0)
@assert whole_hop == [0 1; 0 0] && whole_hop == vacuum_column * vacuum_row

sector_bracket = symbolic_sample("Exact commutator in an occupation cutoff") do
    sector_cutoff = sector(sector_modes, 0:2)
    operator_matrix(commutator(sector_modes.a[1], sector_modes.a[1]'), sector_cutoff)
end
@assert all(sector_bracket[i,j] == (i == j) for i in 1:6, j in 1:6)

braids = BraidOperators(:runtime_braids, 4)
cancelled_braid, distant_braid, adjacent_braid = symbolic_sample("Abstract braid word reductions") do
    (simplify(braids.B[2]' * braids.B[2]),
     simplify(braids.B[3]' * braids.B[1]),
     simplify(braids.B[2] * braids.B[1] * braids.B[2]))
end
@assert cancelled_braid == braids.B[2]^0
@assert distant_braid == braids.B[1] * braids.B[3]'
@assert adjacent_braid == braids.B[1] * braids.B[2] * braids.B[1]

@variables crossing unrelated_crossing
ordered_crossings = braids.B[crossing + 2]' * braids.B[crossing]
unresolved_crossings = braids.B[unrelated_crossing]' * braids.B[crossing]
ordered_word, held_word = symbolic_sample("Abstract braid words with symbolic crossing indices") do
    (simplify(ordered_crossings), simplify(unresolved_crossings))
end
@assert ordered_word == braids.B[crossing] * braids.B[crossing + 2]'
@assert held_word == unresolved_crossings

if "--require-zero" in ARGS
    @assert isempty(nonzero_paths) "Backend calls in: $(join(nonzero_paths, ", "))"
end
