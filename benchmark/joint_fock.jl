# From the repository root: julia --startup-file=no --project=. benchmark/joint_fock.jl
using Printf
using Statistics
using SymbolicQuantumTheory
using Symbolics: @variables

@algebra FockMode begin
    @operator a
    @operator D(α) :unitary
    @derived N = a' * a
    @commutators begin
        [a, a'] => 1
    end
    @order a' a
    @basis fock(n ∈ ℕ₀) begin
        @eigen N => n
        @action a => sqrt(n) * fock(n - 1)
        @action a' => sqrt(n + 1) * fock(n + 1)
    end
    @eigenfamily coherent(β ∈ ℂ) begin
        @normalized
        @eigen a => β
        @action D(α) => exp((α * conj(β) - conj(α) * β) / 2) * coherent(α + β)
    end
    @identity coherent(0) == fock(0)
end

function joint_fock_inputs()
    b1, b2, bc = FockMode(:b1), FockMode(:b2), FockMode(:bc)
    ω = (9//2, 5//1, 13//2)
    κ = (-1//5, -3//10, -2//5)
    H = ω[1] * b1.N + ω[2] * b2.N + ω[3] * bc.N +
        κ[1] * (b1.a')^2 * b1.a^2 + κ[2] * (b2.a')^2 * b2.a^2 +
        κ[3] * (bc.a')^2 * bc.a^2
    occupations = (2, 1, 0)
    p = b1.fock(occupations[1]) * b2.fock(occupations[2]) * bc.fock(occupations[3])
    energy = sum(ω[i] * n + κ[i] * n * (n - 1) for (i, n) in enumerate(occupations))
    return H * p, p' * H * p, energy * p, energy
end

# Construct the 16 retained terms of H5 from the two-qubit, one-coupler
# notebook directly, so the timed region only computes the transition.
function h5_transition_inputs()
    @variables EC1 EC2 ECc EJ1 EJ2 EJc EC1c EC2c EC12
    EC, EJ = (EC1, EC2, ECc), (EJ1, EJ2, EJc)
    facts = Relations(positive=(EC..., EJ..., EC1c, EC2c, EC12))
    b1, b2, bc = FockMode(:h5_b1), FockMode(:h5_b2), FockMode(:h5_bc)
    ratio = map((ec, ej) -> 2ec / ej, EC, EJ)
    zero_point_charge = map(x -> 1 / (2 * x^(1 // 4)), ratio)
    local_terms = map((mode, ec, ej, x) ->
        (2ec / sqrt(x) + ej * sqrt(x) - ec) * mode.N - (ec / 2) * mode.a'^2 * mode.a^2,
        (b1, b2, bc), EC, EJ, ratio)

    g1c = (8EC1 * ECc / EC1c) * zero_point_charge[1] * zero_point_charge[3]
    g2c = (8EC2 * ECc / EC2c) * zero_point_charge[2] * zero_point_charge[3]
    g12 = (8EC1 * EC2 / EC12) * (1 + EC12 * ECc / (EC1 * EC2)) *
          zero_point_charge[1] * zero_point_charge[2]
    H5 = sum(local_terms) +
         g1c * (b1.a' * bc.a + b1.a * bc.a' - b1.a' * bc.a' - b1.a * bc.a) +
         g2c * (b2.a' * bc.a + b2.a * bc.a' - b2.a' * bc.a' - b2.a * bc.a) +
         g12 * (b1.a' * b2.a + b1.a * b2.a')
    H5 = expand(H5)
    @assert length(terms(H5)) == 16
    state(n) = b1.fock(0) * b2.fock(0) * bc.fock(n)
    return H5, state, sqrt(8ECc * EJc) - ECc, facts
end

function h5_transition()
    H5, state, expected, facts = h5_transition_inputs()
    vacuum, excited = state(0), state(1)
    return excited' * H5 * excited - vacuum' * H5 * vacuum, expected, facts
end

function report(label, expression, expected; relations=Relations())
    @assert isequal(simplify(expression, relations), expected)
    samples = map(1:3) do _
        sample = @timed simplify(expression, relations)
        @assert isequal(sample.value, expected)
        return sample
    end
    milliseconds = median([1000 * sample.time for sample in samples])
    bytes = Int(median([sample.bytes for sample in samples]))
    allocations = Int(median([Base.gc_alloc_count(sample.gcstats) for sample in samples]))
    @printf("%-21s %10.3f ms  %12d bytes  %12d allocations\n",
            label, milliseconds, bytes, allocations)
end

if abspath(PROGRAM_FILE) == @__FILE__
    action_expr, element_expr, expected_action, expected_energy = joint_fock_inputs()
    println("Median of 3 samples after one warmup per case")
    report("Fock action", action_expr, expected_action)
    report("Fock matrix element", element_expr, expected_energy)
    transition, expected_transition, facts = h5_transition()
    report("H5 coupler transition", transition, expected_transition; relations=facts)
end
