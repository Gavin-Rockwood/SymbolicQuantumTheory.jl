# Run in a fresh Julia process with julia --project=. benchmark/procedure_latency.jl.

function record(label, sample)
    println(label, " seconds=", round(sample.time; digits=4),
            " compile=", round(sample.compile_time; digits=4),
            " recompile=", round(sample.recompile_time; digits=4),
            " MB=", round(sample.bytes / 1e6; digits=1))
    flush(stdout)
    return sample.value
end

record("load", @timed @eval begin
    using SymbolicQuantumTheory
    using Symbolics: @variables
end)

record("setup", @timed @eval begin
    @algebra Transmon begin
        @operator Nc
        @operator S :unitary
        @derived Jp = (S + S')* 1//2
        @basis charge(n ∈ ℤ) begin
            @eigen Nc => n
            @action S => charge(n + 1)
        end
    end

    @algebra Boson begin
        @operator a B
        @operator X :hermitian :unitary
        @derived N = a' * a
        @order a' a
        @commutators begin
            [a, a'] => 1
        end
        @basis number(n ∈ ℕ₀) begin
            @eigen N => n
            @action a => sqrt(n) * number(n - 1)
            @action a' => sqrt(n + 1) * number(n + 1)
        end
    end;
    @variables EC1 EC2 ECc EJ1 EJ2 EJc EC1c EC2c EC12
    facts = Relations(positive = (EC1, EC2, ECc, EJ1, EJ2, EJc, EC1c, EC2c, EC12))

    ECs = [EC1, EC2, ECc]
    EJs = [EJ1, EJ2, EJc]
    XECs = [EC1c, EC2c, EC12]

    η = XECs[3] * ECs[3] / (XECs[1] * XECs[2])

    ϕzpfs = [(2ECs[i] / EJs[i])^(1//4) for i in 1:3]
    nzpfs = [1 / (2ϕzpfs[i]) for i in 1:3]

    T1 = Transmon(:q1)
    T2 = Transmon(:q2)
    Tc = Transmon(:c)
    Ts = [T1, T2, Tc]

    B1 = Boson(:q1)
    B2 = Boson(:q2)
    Bc = Boson(:c)
    Bs = [B1, B2, Bc]

    Hs = [4 * ECs[i]*Ts[i].Nc^2 - EJs[i]*Ts[i].Jp for i in 1:3]
    Hics = [8 * ECs[i] * ECs[3] / XECs[i] * Ts[i].Nc * Ts[3].Nc for i in 1:2]
    H12 = simplify(8 * (1+η) * ECs[1] * ECs[2] / (XECs[3]), facts) * Ts[1].Nc * Ts[2].Nc

    H = sum([Hs..., Hics..., H12])
end)

record("recipe", @timed @eval begin
    @procedure to_boson begin
        to_boson = Dict()
        for i in eachindex(Ts, Bs, nzpfs, ϕzpfs)
            to_boson[Ts[i].Nc] = im * nzpfs[i] * (Bs[i].a' - Bs[i].a)
            to_boson[Ts[i].Jp] = cos(ϕzpfs[i] * (Bs[i].a' + Bs[i].a))
        end
        @step substitute to_boson
        for i in eachindex(Ts)
            @step power_series at=to_boson[Ts[i].Jp] order=4
        end
        @step simplify facts
        @step expand
        @step simplify facts
        @step collect_like_coefficients
    end
end)

function run_stages(p,inp)
    current = inp
    for (i, step) in enumerate(p.steps)
        current = record(string(i, " ", step.operation),
                         @timed step.operation(current, step.args...; step.kwargs...))
    end
    return current
end

if "stages" in ARGS
    result = run_stages(to_boson, H)
    @assert run_stages(to_boson, H) == result
else
    hb, _ = record("first", @timed to_boson(H))
    record("repeat", @timed to_boson(H))
    record("plain", @timed repr(MIME"text/plain"(), hb))
    record("latex", @timed repr(MIME"text/latex"(), hb))
    # The three local constant terms combine into one identity on the joint system.
    @assert length(terms(hb)) == 16
end
