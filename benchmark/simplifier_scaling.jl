# Run from the repository root:
# julia --startup-file=no --project=. -O0 benchmark/simplifier_scaling.jl [samples] [source-label] [maximum-k]
using Printf
using Statistics
using SymbolicQuantumTheory
using Symbolics: Num, @variables, term

const SQT = SymbolicQuantumTheory

@algebra ScalingProbe begin
    @unitary S
    @basis state(n ∈ ℤ) begin
        @action S => state(n+1)
    end
end

@algebra PositivityProbe begin
    @operator a
    @derived N = a' * a
    @commutators begin
        [a, a'] => 1
    end
    @order a' a
    @basis fock(n ∈ ℕ₀) begin
        @eigen N => n
        @action a => sqrt(n) * fock(n-1)
        @action a' => sqrt(n+1) * fock(n+1)
    end
end

function scaling_cases(maximum_k)
    cases = []
    facts = Relations()
    for k in (1, 2, 4, 6, 8, 16)
        k <= maximum_k || continue
        modes = [ScalingProbe(Symbol(:scaling_, i)) for i in 1:k]
        zeroes = map(q -> q.state(0), modes)
        ones = map(q -> q.state(1), modes)
        projection = prod(zeroes)'
        push!(cases, ("independent k=$k", projection * prod(zeroes .+ ones), facts, 1))
        if k > 1
            push!(cases, ("correlated k=$k", projection * (prod(zeroes) + prod(ones)), facts, 1))
        end
        unknown = ket(:scaling_unknown, first(modes).space)
        bra = k == 1 ? unknown' : unknown' * prod(zeroes[2:end])'
        unknown_overlap = unknown' * (first(zeroes) + first(ones))
        push!(cases, ("one unknown overlap k=$k", bra * prod(zeroes .+ ones),
                      facts, simplify(unknown_overlap)))
    end

    a, b = ScalingProbe(:scale_left), ScalingProbe(:scale_right)
    for n in (4, 16, 32)
        spectators = [b.state(i) for i in 1:n]
        for repeated in (true, false)
            local_labels = repeated ? fill(0, n) : collect(1:n)
            expr = sum(a.S * a.state(i) * v for (i,v) in zip(local_labels, spectators))
            expected = sum(a.state(i+1) * v for (i,v) in zip(local_labels, spectators))
            label = repeated ? "repeated local products" : "distinct local products"
            push!(cases, ("$label n=$n", expr, facts, expected))
        end
        push!(cases, ("long sum n=$n", sum(spectators), facts, sum(spectators)))
    end

    @variables unrelated x y
    positivity = Relations(positive=(unrelated,))
    a, b = PositivityProbe(:a), PositivityProbe(:b)
    p, q = a.fock(1)*b.fock(0), b.fock(1)*a.fock(0)
    root = Num(term(sqrt, 2))
    probe = p' * (p + root*q)
    push!(cases, ("no caller facts", probe, facts, 1))
    push!(cases, ("unrelated positivity", probe, positivity, 1))
    equations = Relations(equations=(Equation(x, y),))
    push!(cases, ("unrelated equation", probe, equations, 1))
    return cases
end

function report(label, expr, facts, expected, samples)
    evaluate_case() = simplify(expr, facts)
    cold = @timed evaluate_case()
    @assert cold.value == expected
    warm = map(1:samples) do _
        measurement = @timed evaluate_case()
        @assert measurement.value == expected
        measurement
    end
    counts = SQT.SimplificationCounters()
    observed = SQT.simplify_quantum_scheduled(expr, expr.algebra, facts, 1000; counters=counts)
    @assert observed == expected
    counters = join((counts.visited_nodes, counts.proposals, counts.accepted_edits, counts.logical_cost,
                     counts.cache_hits, counts.branch_count, counts.peak_pending_branches,
                     counts.contraction_exhaustions), " / ")
    @printf("%-31s %11.3f %13d %12.3f %13.3f   %s\n", label,
            1000 * median(sample.time for sample in warm),
            Int(median(sample.bytes for sample in warm)),
            1000 * median(sample.compile_time for sample in warm),
            1000 * cold.compile_time, counters)
end

samples = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 3
samples > 0 || throw(ArgumentError("the sample count must be positive"))
source_label = length(ARGS) >= 2 ? ARGS[2] : pkgdir(SQT)
maximum_k = length(ARGS) >= 3 ? parse(Int, ARGS[3]) : 16
1 <= maximum_k <= 16 ||
    throw(ArgumentError("unsupported maximum system count for this simplifier"))
options = Base.JLOptions()
println("Source = ", source_label, ", Julia = ", VERSION, ", project = ", Base.active_project())
println("opt_level = ", options.opt_level, ", startupfile = ", options.startupfile,
        ", compiled_modules = ", options.use_compiled_modules, ", threads = ", Threads.nthreads())
println("Median of $samples warm samples after one warmup per case")
@printf("%-31s %11s %13s %12s %13s   %s\n",
        "Case", "warm ms", "warm bytes", "compile ms", "first compile",
        "visits / proposals / edits / cost / hits / branches / peak / exhaustions")
for (label, expr, facts, expected) in scaling_cases(maximum_k)
    report(label, expr, facts, expected, samples)
end
