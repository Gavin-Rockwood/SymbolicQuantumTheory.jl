# Run from any directory with Julia. Uses only standard libraries.
using LinearAlgebra
using Printf

BLAS.set_num_threads(1)

const ECq, EJq = 0.25, 14.0
const ECc, EJsum, asymmetry = 0.30, 32.0, 0.20
const kqq, kqc = 0.0048, 0.075
const flux = collect(0:0.005:0.34)
coupler_EJ(f) = EJsum * hypot(cospi(f), asymmetry * sinpi(f))

function charge_levels(EC, EJ, count, cutoff)
    charges = collect(-cutoff:cutoff)
    H = SymTridiagonal(4EC .* charges.^2, fill(-EJ / 2, length(charges) - 1))
    levels = eigen(H, 1:count)
    return levels.values .- first(levels.values),
           levels.vectors' * (charges .* levels.vectors)
end

function swap_sectors(count)
    index(i, j, k) = (i - 1) * count^2 + (j - 1) * count + k
    even, odd = Vector{Float64}[], Vector{Float64}[]
    for i in 1:count, j in i:count, k in 1:count
        v = zeros(count^3)
        v[index(i, j, k)] = i == j ? 1 : inv(sqrt(2))
        if i != j
            v[index(j, i, k)] = inv(sqrt(2))
            w = copy(v)
            w[index(j, i, k)] *= -1
            push!(odd, w)
        end
        push!(even, v)
    end
    plus, minus = hcat(even...), hcat(odd...)
    left, right = index(2, 1, 1), index(1, 2, 1)
    return plus, minus, (plus[left, :] + plus[right, :]) / sqrt(2),
           (minus[left, :] - minus[right, :]) / sqrt(2)
end

function identify_branch(H, sector, target)
    levels = eigen(Symmetric(sector' * H * sector))
    overlaps = abs2.(levels.vectors' * target)
    i = argmax(overlaps)
    return levels.values[i], overlaps[i]
end

function exchange_model(count, cutoff)
    Eq, nq = charge_levels(ECq, EJq, count, cutoff)
    single = Matrix{Float64}(I, count, count)
    tensor(A, B, C) = kron(kron(A, B), C)
    direct = kqq * tensor(nq, nq, single)
    plus, minus, even_target, odd_target = swap_sectors(count)
    function evaluate(f)
        Ec, nc = charge_levels(ECc, coupler_EJ(f), count, cutoff)
        H = Diagonal([a + b + c for a in Eq for b in Eq for c in Ec]) + direct +
            kqc * (tensor(nq, single, nc) + tensor(single, nq, nc))
        eplus, oplus = identify_branch(H, plus, even_target)
        eminus, ominus = identify_branch(H, minus, odd_target)
        fq, fc = Eq[2], Ec[2]
        gqq = kqq * abs2(nq[1, 2])
        gqc2 = kqc^2 * abs2(nq[1, 2]) * abs2(nc[1, 2])
        rwa = gqq + gqc2 / (fq - fc)
        return (J=(eplus - eminus) / 2, sw=rwa - gqc2 / (fq + fc), rwa=rwa,
                overlap=min(oplus, ominus), ratio=sqrt(gqc2) / abs(fq - fc))
    end
    return evaluate
end

function crossing(values)
    i = findfirst(i -> values[i] > 0 > values[i + 1], 1:length(values)-1)
    @assert i !== nothing
    return flux[i] - values[i] * (flux[i + 1] - flux[i]) / (values[i + 1] - values[i])
end

model = exchange_model(4, 14)
reference = model.(flux)
more_levels = exchange_model(5, 14).(flux)
more_charge = exchange_model(4, 18).(flux)
exchange = getproperty.(reference, :J)
level_error = 1e6 * maximum(abs, exchange - getproperty.(more_levels, :J))
charge_error = 1e6 * maximum(abs, exchange - getproperty.(more_charge, :J))
minimum_overlap = minimum(getproperty.(reference, :overlap))
max_ratio = maximum(getproperty.(reference, :ratio))
@assert minimum_overlap > 0.97 && max_ratio < 0.11
@assert level_error < 0.07 && charge_error < 0.001

sw = getproperty.(reference, :sw)
rwa = getproperty.(reference, :rwa)
off = crossing.((exchange, sw, rwa))
residual = map(f -> 1e6 * model(f).J, off)
@assert isapprox(collect(off), [0.25982, 0.25909, 0.29047]; atol=1e-5, rtol=0)
@assert isapprox(collect(residual), [0.1, 14.7, -811.9]; atol=0.15, rtol=0)
@printf("Min squared overlap %.5f, max gqc/|fq - fc| %.3f\n", minimum_overlap, max_ratio)
@printf("Changes in exchange, charge cutoff %.3g kHz, retained levels %.3f kHz\n",
        charge_error, level_error)
for (name, f, J) in zip(("Multilevel", "Dressed SW", "Dressed RWA"), off, residual)
    @printf("%-12s  %.5f flux quanta  %+.1f kHz reference exchange\n", name, f, J)
end

function write_exchange_svg(path, curves, off)
    colors = ("#1e293b", "#0d706f", "#8f3378")
    dashes = ("none", "8 4", "2 5")
    labels = ("Multilevel", "Dressed SW", "Dressed RWA")
    x(f) = 72 + 605 * f / last(flux)
    y(mhz) = 28 + 260 * (3 - mhz) / 8
    open(path, "w") do io
        println(io, """<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 720 380" role="img" aria-labelledby="title description">
        <title id="title">Signed exchange between two transmon qubits</title>
        <desc id="description">Multilevel and second-order Schrieffer–Wolff exchange cross zero near 0.26 flux quanta. The rotating-wave prediction crosses near 0.29.</desc>
        <rect width="720" height="380" fill="white"/>
        <g fill="#1e293b" font-family="system-ui, sans-serif" font-size="17">
          <text x="72" y="21">Exchange J (MHz)</text>""")
        for tick in (-4, -2, 0, 2)
            yy = y(tick)
            color = iszero(tick) ? "#94a3b8" : "#e2e8f0"
            println(io, """  <path d="M72 $yy H677" stroke="$color"/><text x="60" y="$(yy+5)" text-anchor="end">$tick</text>""")
        end
        for tick in 0:0.05:0.30
            xx = x(tick)
            println(io, """  <path d="M$xx 288 v5" stroke="#94a3b8"/><text x="$xx" y="309" text-anchor="middle">$(@sprintf("%.2f", tick))</text>""")
        end
        for (i, curve) in enumerate(curves)
            color, dash = colors[i], dashes[i]
            @assert all(value -> -5 <= 1000value <= 3, curve)
            points = join((@sprintf("%.2f,%.2f", x(f), y(1000J)) for (f, J) in zip(flux, curve)), ' ')
            xx = 72 + (i - 1) * 181
            println(io, """  <polyline points="$points" fill="none" stroke="$color" stroke-width="2.5" stroke-dasharray="$dash"/>
              <circle cx="$(x(off[i]))" cy="$(y(0))" r="3" fill="white" stroke="$color" stroke-width="1.5"/>
              <path d="M$xx 358 h30" stroke="$color" stroke-width="2.5" stroke-dasharray="$dash"/>
              <text x="$(xx+38)" y="363">$(labels[i])</text>""")
        end
        println(io, """  <text x="375" y="332" text-anchor="middle">Applied flux Φ / Φ₀</text>
        </g>
        </svg>""")
    end
end

write_exchange_svg(joinpath(@__DIR__, "coupler-exchange.svg"), (exchange, sw, rwa), off)
