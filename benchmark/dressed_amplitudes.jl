# julia --startup-file=no --project=. benchmark/dressed_amplitudes.jl [samples]
# Projection cell from demos/two_qubit_one_coupler_v2.ipynb. Prepare the
# three-mode Duffing model directly, outside every timed region.
using Printf
using Statistics
using SymbolicQuantumTheory

@algebra Boson begin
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

function dressed_inputs()
    b1, b2, bc = Boson(:b1), Boson(:b2), Boson(:c)
    ψ(i, j, k) = b1.fock(i) * b2.fock(j) * bc.fock(k)
    quartic(b) = b.a'^2 * b.a^2
    exchange(b, c) = b.a' * c.a + b.a * c.a'
    link(b, c) = exchange(b, c) - b.a' * c.a' - b.a * c.a
    H₀ = 5 * b1.N + (23//4) * b2.N + 8 * bc.N -
         (1//8) * quartic(b1) - (1//10) * quartic(b2) - (3//20) * quartic(bc)
    V₁ = expand((1//10) * link(b1, bc) + (3//25) * link(b2, bc))
    V₂ = expand((1//125) * exchange(b1, b2))
    levels = ((0,0), (0,1), (1,0), (1,1))
    logical = [ψ(i,j,0) for (i,j) in levels]
    dressed = [perturbation(H₀, (V₁, V₂), ket; order=2, parameter=1) for ket in logical]
    return ψ, logical, dressed
end

function projection_cell(ψ, logical, dressed)
    rows = [logical; ψ(0,0,1); ψ(2,0,0); ψ(0,2,0)]
    amplitudes = [numerical(simplify(row' * d.state)) for row in rows, d in dressed]
    QExpr.(round.(Float64.(amplitudes); digits=6))
end

function measure_stage(f, name, samples)
    reference = f()
    results = map(1:samples) do _
        trial = @timed f()
        @assert isequal(trial.value, reference)
        (; ms=1000trial.time, trial.bytes, compile_ms=1000trial.compile_time)
    end
    @printf("%-23s %12.3f %15d %12.3f\n", name, median(r.ms for r in results),
            Int(median(r.bytes for r in results)), median(r.compile_ms for r in results))
    flush(stdout)
    return reference
end

function benchmark_projections(samples)
    samples > 0 || throw(ArgumentError("expected a positive sample count"))
    ψ, logical, dressed = dressed_inputs()
    println("Median of $samples samples after one warmup per stage")
    @printf("%-23s %12s %15s %12s\n", "Stage", "elapsed ms", "bytes", "compile ms")
    rows = measure_stage("rows", samples) do
        [logical; ψ(0,0,1); ψ(2,0,0); ψ(0,2,0)]
    end
    products = measure_stage("row' * d.state", samples) do
        [row' * d.state for row in rows, d in dressed]
    end
    values = measure_stage("simplify", samples) do
        simplify.(products)
    end
    amplitudes = measure_stage("numerical", samples) do
        numerical.(values)
    end
    wrapped = measure_stage("round + wrap", samples) do
        QExpr.(round.(Float64.(amplitudes); digits=6))
    end
    measure_stage("repr text/latex", samples) do
        repr(MIME"text/latex"(), wrapped)
    end
    result = measure_stage("whole cell (no repr)", samples) do
        projection_cell(ψ, logical, dressed)
    end
    # The displayed notebook result is a second check independent of timing.
    expected = [0.999932  0.0       0.0       0.000868
                0.0       0.99847  -0.00417   0.0
                0.0       0.002325  0.999345  0.0
               -0.000167  0.0       0.0       0.997882
                0.0      -0.053333 -0.033333  0.0
               -0.000112  0.0       0.0       0.00244
               -0.000131  0.0       0.0      -0.008008]
    @assert result == wrapped == QExpr.(expected)
    println("Amplitudes (rows 000,010,100,110,001,200,020; columns 000,010,100,110)")
    for row in eachrow(Float64.(amplitudes))
        println(join(row, ","))
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    benchmark_projections(isempty(ARGS) ? 3 : parse(Int, only(ARGS)))
end
