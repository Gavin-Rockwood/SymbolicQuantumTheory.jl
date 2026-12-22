using Printf: @sprintf

if !isdefined(@__MODULE__, :FluxTransmonSVG)
    struct FluxTransmonSVG
        markup::String
    end
end

Base.show(io::IO, ::MIME"image/svg+xml", figure::FluxTransmonSVG) = print(io, figure.markup)
Base.show(io::IO, ::FluxTransmonSVG) = print(io, "Tunable exchange in a two-qubit transmon circuit (SVG)")

"""
    flux_transmon_figure(flux, fq, fc, J_ref, J_duff, J_next, J_dressed, J_rwa)

Compare the local frequencies and signed exchange of two identical transmon
qubits coupled through a flux-tunable transmon. Flux is in units of Φ₀. The
qubit frequency is a scalar. The other frequencies and exchanges are vectors
sampled at each flux point. All frequencies and exchanges are supplied in GHz.
"""
function flux_transmon_figure(flux, fq, fc, J_ref, J_duff, J_next, J_dressed, J_rwa)
    vectors = (fc, J_ref, J_duff, J_next, J_dressed, J_rwa)
    length(flux) >= 2 && all(length(v) == length(flux) for v in vectors) ||
        throw(ArgumentError("flux and all curves must have the same length of at least two"))
    isfinite(fq) && all(v -> all(isfinite, v), (flux, vectors...)) &&
        all(>(0), diff(flux)) ||
        throw(ArgumentError("use finite curves and strictly increasing flux"))

    crossing = findfirst(i -> iszero(J_ref[i]) || signbit(J_ref[i]) != signbit(J_ref[i+1]),
                        1:length(flux)-1)
    off = if crossing === nothing
        iszero(last(J_ref)) ? last(flux) : nothing
    else
        i = crossing
        iszero(J_ref[i]) ? flux[i] :
            flux[i] - J_ref[i] * (flux[i+1] - flux[i]) / (J_ref[i+1] - J_ref[i])
    end
    focus = if off === nothing
        eachindex(flux)
    else
        radius = 0.15 * (last(flux) - first(flux))
        near = clamp(searchsortedlast(flux, off), 1, length(flux)-1)
        lo = min(near, searchsortedfirst(flux, off - radius))
        hi = max(near + 1, searchsortedlast(flux, off + radius))
        lo:hi
    end

    labels = ("Multilevel", "Duffing + SW", "Next order + SW", "Dressed SW", "Dressed RWA")
    colors = ("#202d40", "#a34d09", "#205ba4", "#007778", "#842d73")
    dashes = ("none", "8 5", "8 3 2 3", "2 4", "12 5")
    weights = (2.8, 2.1, 2.1, 2.4, 2.1)
    plot_width, plot_height = 403, 171
    fg, muted, grid = "#182331", "#4d5a66", "#e6ebef"

    svg = IOBuffer()
    println(svg, """<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1050 665" width="1050" height="665" role="img" aria-labelledby="plot-title plot-description">
      <title id="plot-title">Tunable exchange in a two-qubit transmon circuit</title>
      <desc id="plot-description">Qubit and coupler frequencies, signed exchange, detail near the exchange zero, and errors of four analytic models relative to multilevel charge diagonalization.</desc>
      <rect width="1050" height="665" fill="#ffffff"/>
      <g font-family="system-ui, -apple-system, sans-serif" font-size="14" fill="$fg">
      <text x="47" y="42" font-size="27" font-weight="650">Tunable exchange in a two-qubit transmon circuit</text>""")

    function text(x, y, value; color=fg, size=14, anchor="start", bold=false)
        font_weight = bold ? 650 : 400
        println(svg, """<text x="$x" y="$y" fill="$color" font-size="$size" text-anchor="$anchor" font-weight="$font_weight">$value</text>""")
    end

    function line(x1, y1, x2, y2, color; thickness=1, dash="none")
        println(svg, """<line x1="$x1" y1="$y1" x2="$x2" y2="$y2" stroke="$color" stroke-width="$thickness" stroke-dasharray="$dash"/>""")
    end

    function grid_step(raw)
        decade = 10.0^floor(log10(raw))
        return first(candidate for candidate in (1, 2, 2.5, 5, 10) if candidate * decade >= raw) * decade
    end

    tick_label(value) = iszero(value) ? "0" : replace(@sprintf("%.4g", value), "-" => "−")

    function panel(x, y, title, traces; indices=eachindex(flux), annotate=false, zero_line=false)
        first_i, last_i = first(indices), last(indices)
        xlo, xhi = flux[first_i], flux[last_i]
        low = minimum(minimum(last(trace)[i] for i in indices) for trace in traces)
        high = maximum(maximum(last(trace)[i] for i in indices) for trace in traces)
        if zero_line
            low, high = min(low, 0), max(high, 0)
        end
        margin = 0.035 * max(high - low, 0.01)
        dy = grid_step((high - low + 2margin) / 4)
        lo, hi = floor((low - margin) / dy) * dy, ceil((high + margin) / dy) * dy
        dx = grid_step((xhi - xlo) / 6)
        px(value) = x + plot_width * (value - xlo) / (xhi - xlo)
        py(value) = y + plot_height * (hi - value) / (hi - lo)

        text(x, y - 17, title; size=17, bold=true)
        for tick in lo:dy:hi
            yy = py(tick)
            line(x, yy, x + plot_width, yy, grid)
            text(x - 11, yy + 4, tick_label(tick); color=muted, size=13, anchor="end")
        end
        for multiple in ceil(Int, xlo / dx):floor(Int, xhi / dx)
            tick = multiple * dx
            xx = px(tick)
            line(xx, y, xx, y + plot_height, grid)
            line(xx, y + plot_height, xx, y + plot_height + 5, "#9aa6b0")
            text(xx, y + plot_height + 24, tick_label(tick); color=muted, size=13, anchor="middle")
        end
        if zero_line
            line(x, py(0), x + plot_width, py(0), "#87949e"; thickness=1.15)
        end
        if off !== nothing && zero_line && xlo <= off <= xhi
            xx = px(off)
            line(xx, y, xx, y + plot_height, "#a0aab4"; dash="4 4")
        end
        println(svg, """<rect x="$x" y="$y" width="$plot_width" height="$plot_height" fill="none" stroke="#a2aeb8"/>""")

        for (model, values) in traces
            path = join((@sprintf("%s%.2f %.2f", i == first_i ? "M" : "L", px(flux[i]), py(values[i]))
                         for i in indices), " ")
            println(svg, """<path d="$path" fill="none" stroke="$(colors[model])" stroke-width="$(weights[model])" stroke-dasharray="$(dashes[model])" stroke-linecap="round" stroke-linejoin="round"/>""")
        end

        if annotate
            text(x + 16, py(first(fc)) - 10, "Coupler"; color=colors[4], size=13)
            text(x + 16, py(fq) - 10, "Qubits"; color=colors[1], size=13)
        elseif off !== nothing && indices === focus
            println(svg, """<circle cx="$(px(off))" cy="$(py(0))" r="4" fill="#ffffff" stroke="$(colors[1])" stroke-width="2"/>""")
        end
        text(x + plot_width / 2, y + plot_height + 48, "External flux  Φ / Φ₀"; color=muted, anchor="middle")
    end

    for (i, x) in enumerate((49, 224, 407, 601, 774))
        line(x, 77, x + 29, 77, colors[i]; thickness=weights[i], dash=dashes[i])
        text(x + 37, 82, labels[i]; color=colors[i])
    end

    exchange = (J_ref, J_duff, J_next, J_dressed, J_rwa)
    panel(97, 136, "Local transition frequencies  (GHz)", (1 => fill(fq, length(flux)), 4 => fc);
          annotate=true)
    panel(601, 136, "Signed exchange  J  (MHz)",
          Tuple(i => 1e3 .* v for (i, v) in enumerate(exchange)); zero_line=true)
    detail_title = off === nothing ? "Signed exchange  (kHz)" : "Exchange near cancellation  (kHz)"
    panel(97, 395, detail_title, Tuple(i => 1e6 .* v for (i, v) in enumerate(exchange));
          indices=focus, zero_line=true)
    panel(601, 395, "Signed error in exchange  (kHz)",
          Tuple(i => 1e6 .* (exchange[i] .- J_ref) for i in 2:5); zero_line=true)
    if off === nothing
        text(49, 643, "Signed error = approximation − charge diagonalization"; color=muted, size=13)
    else
        position = @sprintf("%.5f", off)
        text(49, 643, "Dashed vertical guide marks the charge-diagonalization zero at Φ / Φ₀ ≈ $position.";
             color=muted, size=13)
    end
    println(svg, "</g></svg>")
    return FluxTransmonSVG(String(take!(svg)))
end
