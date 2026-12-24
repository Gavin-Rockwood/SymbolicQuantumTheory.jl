using Printf: @sprintf

if !isdefined(@__MODULE__, :XGateSVG)
    struct XGateSVG
        markup::String
    end
end

Base.show(io::IO, ::MIME"image/svg+xml", figure::XGateSVG) = print(io, figure.markup)
Base.show(io::IO, ::XGateSVG) = print(io, "Resonant X gate pulse and population (SVG)")

"""
    x_gate_figure(times_ns, drive_MHz, populations)

Plot the drive envelope and excited-state population on the same time axis.
Times are in ns, drive samples are in MHz, and populations are probabilities.
"""
function x_gate_figure(times_ns, drive_MHz, populations)
    samples = (times_ns, drive_MHz, populations)
    length(times_ns) >= 2 && all(v -> length(v) == length(times_ns), samples) ||
        throw(ArgumentError("supply at least two samples for each curve on the same time axis"))
    all(v -> all(x -> x isa Real && isfinite(x), v), samples) ||
        throw(ArgumentError("the figure requires finite real samples"))
    time, drive, population = map(v -> Float64[x for x in v], samples)
    all(v -> all(isfinite, v), (time, drive, population)) && all(>(0), diff(time)) ||
        throw(ArgumentError("the figure requires finite samples and strictly increasing times"))
    tolerance = 32eps(Float64)
    all(p -> -tolerance <= p <= 1 + tolerance, population) ||
        throw(ArgumentError("populations must be between zero and one"))
    population = clamp.(population, 0, 1)

    crossing = findfirst(i -> population[i] <= 0.5 <= population[i + 1] &&
                              population[i] < population[i + 1], 1:(length(time) - 1))
    middle = if crossing === nothing
        (first(time) + last(time)) / 2
    else
        i = crossing
        fraction = (0.5 - population[i]) / (population[i + 1] - population[i])
        time[i] + fraction * (time[i + 1] - time[i])
    end
    middle_label = crossing === nothing ? "Midpoint" : "Half rotation"
    i = clamp(searchsortedlast(time, middle), 1, length(time) - 1)
    fraction = (middle - time[i]) / (time[i + 1] - time[i])
    at_middle(v) = v[i] + fraction * (v[i + 1] - v[i])

    function tick_step(raw)
        decade = 10.0^floor(log10(raw))
        return first(step for step in (1, 2, 2.5, 5, 10) if step * decade >= raw) * decade
    end
    tick_label(value) = iszero(value) ? "0" : replace(@sprintf("%.4g", value), "-" => "−")
    envelope_lo, envelope_hi = min(0, minimum(drive)), max(0, maximum(drive))
    envelope_step = tick_step(max(envelope_hi - envelope_lo, 1.0) / 4)
    first_tick = floor(envelope_lo / envelope_step) * envelope_step
    last_tick = max(envelope_step, ceil(envelope_hi / envelope_step) * envelope_step)
    envelope_ticks = first_tick:envelope_step:last_tick
    duration = last(time) - first(time)
    xstep = tick_step(duration / 4)
    xticks = ceil(first(time) / xstep) * xstep : xstep : last(time)

    left, right, height = 94, 824, 157
    px(t) = left + (right - left) * (t - first(time)) / duration
    ink, muted, grid = "#16283a", "#4b5e70", "#e4ebf1"
    teal, blue = "#087b79", "#305caf"
    svg = IOBuffer()
    println(svg, """<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 880 560" width="880" height="560" role="img" aria-label="Resonant X gate drive and population">
      <title>Resonant X gate</title>
      <desc>Aligned plots of the drive envelope in MHz and excited-state population against time in ns. Markers indicate the half rotation and the gate end.</desc>
      <rect width="880" height="560" rx="18" fill="#f6f9fb"/>
      <g font-family="system-ui, -apple-system, sans-serif" font-size="13" fill="$ink">
      <text x="$left" y="45" font-size="28" font-weight="650">Resonant X gate</text>""")

    function text(x, y, label; color=ink, size=13, anchor="start", weight=400)
        println(svg, """<text x="$x" y="$y" fill="$color" font-size="$size" text-anchor="$anchor" font-weight="$weight">$label</text>""")
    end
    function line(x1, y1, x2, y2; color=grid, dash="none")
        println(svg, """<line x1="$x1" y1="$y1" x2="$x2" y2="$y2" stroke="$color" stroke-dasharray="$dash"/>""")
    end
    function dot(x, y, color)
        println(svg, """<circle cx="$x" cy="$y" r="4.5" fill="#ffffff" stroke="$color" stroke-width="2"/>""")
    end
    function panel(top, title, values, ticks, color; show_time=false)
        bottom = top + height
        low, high = first(ticks), last(ticks)
        margin = 0.04 * (high - low)
        py(y) = bottom - height * (y - low + margin) / (high - low + 2margin)
        println(svg, """<rect x="$(left - 10)" y="$(top - 6)" width="$(right - left + 20)" height="$(height + 12)" rx="8" fill="#ffffff"/>""")
        text(left, top - 17, title; color, size=16, weight=650)
        for tick in ticks
            yy = py(tick)
            line(left, yy, right, yy)
            text(left - 17, yy + 4, tick_label(tick); color=muted, anchor="end")
        end
        for tick in xticks
            xx = px(tick)
            line(xx, top, xx, bottom)
            show_time && text(xx, bottom + 25, tick_label(tick); color=muted, anchor="middle")
        end
        line(px(middle), top, px(middle), bottom; color="#7f93a6", dash="4 5")
        line(left, py(0), right, py(0); color="#b0bdc8")
        points = join((@sprintf("%.2f,%.2f", px(t), py(v)) for (t, v) in zip(time, values)), " ")
        println(svg, """<polygon points="$left,$(py(0)) $points $right,$(py(0))" fill="$color" fill-opacity="0.10"/>""")
        println(svg, """<polyline points="$points" fill="none" stroke="$color" stroke-width="3.2" stroke-linecap="round" stroke-linejoin="round"/>""")
        dot(px(middle), py(at_middle(values)), color)
        dot(right, py(last(values)), color)
        if show_time
            text(px(middle) - 12, py(at_middle(values)) - 12, middle_label; color, anchor="end", weight=650)
            text(right - 13, py(last(values)) + 22, "Gate end"; color, anchor="end", weight=650)
            text((left + right) / 2, bottom + 51, "Time (ns)"; color=muted, anchor="middle", size=15)
        end
    end

    panel(101, "Drive envelope  A·s(t)/(2π) (MHz)", drive, envelope_ticks, teal)
    panel(319, "Excited-state population  P(1|0)", population, 0:0.25:1, blue; show_time=true)
    println(svg, "</g></svg>")
    return XGateSVG(String(take!(svg)))
end
