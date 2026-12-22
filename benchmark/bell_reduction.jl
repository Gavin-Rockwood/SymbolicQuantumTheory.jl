# From the repository root: julia --project=. benchmark/bell_reduction.jl
using Printf
using Statistics
using SymbolicQuantumTheory

@algebra BellQubit HilbertSpace(:bell_qubit; dimension=2) begin
    @hermitian Z
    @basis state(n ∈ 0:1) begin
        @eigen Z => 1 - 2n
    end
end

a, b = BellQubit(:a), BellQubit(:b)
ψ = ((1 + im) // 2) * (a.state(0) * b.state(0) + a.state(1) * b.state(1))
ρ = density(ψ)

# Evaluate the unchanged notebook cell at top level, as a notebook does.
const bell_reduction_cell = quote
    ρₐ, ρᵦ = ptrace(ρ, b), ptrace(ρ, a.space)
    matrixₐ, matrixᵦ = operator_matrix(ρₐ, a.state), operator_matrix(ρᵦ, b.state)
    @assert matrixₐ == matrixᵦ == [1//2 0; 0 1//2]
    @assert simplify(tr(ρₐ)) == simplify(tr(ρᵦ)) == simplify(tr(ρ)) == 1
    @assert simplify(tr(expand(a.Z * ρₐ))) == expectation(ψ, a.Z) == 0
    matrixₐ
end

evaluate_bell_reduction_cell() = Core.eval(@__MODULE__, bell_reduction_cell)

function show_bell_sample(label, milliseconds, bytes, allocations, compilation)
    share = 100 * compilation / milliseconds
    @printf("%-27s %10.3f ms  %12d bytes  %11d allocations  %10.3f ms compilation (%5.1f%%)\n",
            label, milliseconds, bytes, allocations, compilation, share)
end

bell_allocations(sample) = Base.gc_alloc_count(sample.gcstats)
bell_compilation(sample) = get(sample, :compile_time, NaN)

function report_bell_step(label, @nospecialize(call), expected)
    @assert call() == expected
    samples = map(1:3) do _
        measurement = @timed call()
        @assert measurement.value == expected
        return measurement
    end
    show_bell_sample(label, 1000 * median(sample.time for sample in samples),
                     Int(median(sample.bytes for sample in samples)),
                     Int(median(bell_allocations(sample) for sample in samples)),
                     1000 * median(bell_compilation(sample) for sample in samples))
end

function report_bell_steps(expected)
    println("Median of 3 samples after one warmup per case")
    report_bell_step("notebook cell (warm)", evaluate_bell_reduction_cell, expected)
    report_bell_step("ptrace(ρ, b)", () -> ptrace(ρ, b), ρₐ)
    report_bell_step("ptrace(ρ, a.space)", () -> ptrace(ρ, a.space), ρᵦ)
    report_bell_step("operator_matrix(ρₐ)", () -> operator_matrix(ρₐ, a.state), expected)
    report_bell_step("operator_matrix(ρᵦ)", () -> operator_matrix(ρᵦ, b.state), expected)
    report_bell_step("simplify(tr(ρₐ))", () -> simplify(tr(ρₐ)), 1)
    report_bell_step("simplify(tr(ρᵦ))", () -> simplify(tr(ρᵦ)), 1)
    report_bell_step("simplify(tr(ρ))", () -> simplify(tr(ρ)), 1)
    report_bell_step("trace of local Z product", () -> simplify(tr(expand(a.Z * ρₐ))), 0)
    report_bell_step("expectation(ψ, a.Z)", () -> expectation(ψ, a.Z), 0)

    expanded = expand(a.Z * ρₐ)
    held = tr(expanded)
    report_bell_step("expand(a.Z * ρₐ)", () -> expand(a.Z * ρₐ), expanded)
    report_bell_step("tr(expanded)", () -> tr(expanded), held)
    report_bell_step("simplify(held)", () -> simplify(held), 0)
end

function benchmark_bell_reduction()
    expected = [1//2 0; 0 1//2]
    first = @timed evaluate_bell_reduction_cell()
    @assert first.value == expected
    show_bell_sample("notebook cell (first)", 1000 * first.time, first.bytes,
                     bell_allocations(first), 1000 * bell_compilation(first))

    # The cell creates its output bindings at top level.
    Base.invokelatest(report_bell_steps, expected)
end

if abspath(PROGRAM_FILE) == @__FILE__
    benchmark_bell_reduction()
end
