# From the repository root: julia --project=. benchmark/joint_measurement.jl
using Printf
using Statistics
using SymbolicQuantumTheory
using Symbolics: @variables

@algebra Qubit begin
    @unitary X
    @operator Z
    @basis z(n ∈ 0:1) begin
        @action X => z(1 - n)
        @eigen Z => 1 - 2 * n
    end
end

q1, q2 = Qubit(:q1), Qubit(:q2)
left, right = q1.z(0), q2.z(0)
a = left * right
b = q1.z(1) * q2.z(1)
amplitude = 1 // 2 + (1 // 2) * im
ψ = amplitude * (a + b)

@variables ℏ j m
@algebra AngularMomentum begin
    @operator J² Jz J₊ J₋
    @commutators begin
        [Jz, J₊] => ℏ * J₊
        [Jz, J₋] => -ℏ * J₋
        [J₊, J₋] => 2ℏ * Jz
    end
    @basis jm(j ∈ HalfIntegers(0), m ∈ -j:1:j) begin
        @eigen J² => ℏ^2 * j * (j + 1)
        @eigen Jz => ℏ * m
        @action J₊ => ℏ * sqrt((j - m) * (j + m + 1)) * jm(j, m + 1)
        @action J₋ => ℏ * sqrt((j + m) * (j - m + 1)) * jm(j, m - 1)
    end
end

function all_four()
    norm_squared = squared_norm(ψ)
    local_z = expectation(ψ, q1.Z)
    joint_z = expectation(ψ, q1.Z * q2.Z)
    flipped_joint_z = expectation(ψ, q1.X, q1.Z * q2.Z)
    return (norm_squared, local_z, joint_z, flipped_joint_z)
end

function report(label, @nospecialize(call), expected)
    @assert call() == expected
    samples = map(1:3) do _
        measurement = @timed call()
        @assert measurement.value == expected
        return measurement
    end
    milliseconds = median([1000 * sample.time for sample in samples])
    bytes = Int(median([sample.bytes for sample in samples]))
    allocations = Int(median([Base.gc_alloc_count(sample.gcstats) for sample in samples]))
    @printf("%-21s %10.3f ms  %12d bytes  %12d allocations\n",
            label, milliseconds, bytes, allocations)
end

expected = (1, 0, 1, -1)
println("Median of 3 samples after one warmup per case")
report("all four", all_four, expected)
report("squared norm", () -> squared_norm(ψ), expected[1])
report("local expectation", () -> expectation(ψ, q1.Z), expected[2])
report("joint expectation", () -> expectation(ψ, q1.Z * q2.Z), expected[3])
report("flipped expectation", () -> expectation(ψ, q1.X, q1.Z * q2.Z), expected[4])

report("Qubit construction", () -> Qubit(:q1), q1)
report("local flip", () -> simplify(q1.X * left), q1.z(1))
report("local eigenaction", () -> simplify(q1.Z * left), left)
report("closed flip", () -> simplify(left' * q1.X * left), 0)
report("joint flip", () -> simplify(q1.X * (left * right)), q1.z(1) * right)
report("symbolic ladder", () -> simplify(AngularMomentum.J₊ * AngularMomentum.jm(j, m)),
       ℏ * sqrt((j - m) * (j + m + 1)) * AngularMomentum.jm(j, m + 1))

@algebra TwoBasisQubit begin
    @operator Z
    @basis z(n ∈ 0:1) begin
        @eigen Z => 1 - 2n
    end
    @basis x(n ∈ 0:1) begin
        @action Z => x(1 - n)
    end
end

report("two-basis Z action", () -> (simplify(TwoBasisQubit.Z * TwoBasisQubit.z(0)),
                                   simplify(TwoBasisQubit.Z * ket(0, TwoBasisQubit; basis=:x))),
       (TwoBasisQubit.z(0), TwoBasisQubit.x(1)))
