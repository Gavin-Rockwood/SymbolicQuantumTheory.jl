# These commands format math and text but cannot change TeX's compilation state.
const TIKZ_LABEL_COMMANDS = (
    "mathrm", "mathbb", "mathcal", "mathbf", "mathit", "mathfrak", "mathtt",
    "text", "texttt", "textbackslash", "textasciicircum", "textasciitilde", "textquotedbl",
    "scriptstyle", "displaystyle", "frac", "sqrt", "overline", "hat", "bar",
    "left", "right", "lvert", "rvert", "langle", "rangle", "lbrace", "rbrace",
    "lVert", "rVert", "operatorname", "circ", "times", "cdot", "otimes", "oplus",
    "to", "mapsto", "longrightarrow", "rightarrow", "leftarrow", "uparrow", "downarrow", "colon",
    "dagger", "pm", "mp", "ne", "neq", "le", "ge", "leq", "geq", "approx", "sim",
    "in", "notin", "subseteq", "supseteq", "land", "lor", "neg", "forall", "exists",
    "overset", "underset", "quad", "qquad", "ensuremath", "infty", "partial", "nabla",
    "alpha", "beta", "gamma", "delta", "epsilon", "zeta", "eta", "theta", "iota",
    "kappa", "lambda", "mu", "nu", "xi", "pi", "rho", "sigma", "tau", "upsilon",
    "phi", "chi", "psi", "omega", "varepsilon", "varphi", "vartheta", "varrho",
    "Gamma", "Delta", "Theta", "Lambda", "Xi", "Pi", "Sigma", "Upsilon", "Phi", "Psi", "Omega",
    "ell", "hbar", "Re", "Im", "sin", "cos", "tan", "exp", "log", "lim",
)

const TIKZ_LABEL_UNICODE = (
    'ℂ' => raw"\ensuremath{\mathbb{C}}", 'ℝ' => raw"\ensuremath{\mathbb{R}}",
    'ℕ' => raw"\ensuremath{\mathbb{N}}", 'ℤ' => raw"\ensuremath{\mathbb{Z}}",
    'ℚ' => raw"\ensuremath{\mathbb{Q}}", 'ℏ' => raw"\ensuremath{\hbar}",
    'ℓ' => raw"\ensuremath{\ell}", '∞' => raw"\ensuremath{\infty}",
    '×' => raw"\ensuremath{\times}", '⊗' => raw"\ensuremath{\otimes}",
    '∘' => raw"\ensuremath{\circ}", '·' => raw"\ensuremath{\cdot}",
    '→' => raw"\ensuremath{\rightarrow}", '↦' => raw"\ensuremath{\mapsto}",
    '↑' => raw"\ensuremath{\uparrow}", '↓' => raw"\ensuremath{\downarrow}",
    '†' => raw"\ensuremath{\dagger}", '∈' => raw"\ensuremath{\in}",
    '≤' => raw"\ensuremath{\leq}", '≥' => raw"\ensuremath{\geq}",
    '≠' => raw"\ensuremath{\neq}", '±' => raw"\ensuremath{\pm}", '−' => '-',
    'α' => raw"\ensuremath{\alpha}", 'β' => raw"\ensuremath{\beta}",
    'γ' => raw"\ensuremath{\gamma}", 'δ' => raw"\ensuremath{\delta}",
    'ε' => raw"\ensuremath{\epsilon}", 'ζ' => raw"\ensuremath{\zeta}",
    'η' => raw"\ensuremath{\eta}", 'θ' => raw"\ensuremath{\theta}",
    'ι' => raw"\ensuremath{\iota}", 'κ' => raw"\ensuremath{\kappa}",
    'λ' => raw"\ensuremath{\lambda}", 'μ' => raw"\ensuremath{\mu}",
    'ν' => raw"\ensuremath{\nu}", 'ξ' => raw"\ensuremath{\xi}",
    'π' => raw"\ensuremath{\pi}", 'ρ' => raw"\ensuremath{\rho}",
    'σ' => raw"\ensuremath{\sigma}", 'τ' => raw"\ensuremath{\tau}",
    'υ' => raw"\ensuremath{\upsilon}", 'φ' => raw"\ensuremath{\phi}",
    'χ' => raw"\ensuremath{\chi}", 'ψ' => raw"\ensuremath{\psi}",
    'ω' => raw"\ensuremath{\omega}", 'ϕ' => raw"\ensuremath{\varphi}",
    'Γ' => raw"\ensuremath{\Gamma}", 'Δ' => raw"\ensuremath{\Delta}",
    'Θ' => raw"\ensuremath{\Theta}", 'Λ' => raw"\ensuremath{\Lambda}",
    'Σ' => raw"\ensuremath{\Sigma}", 'Φ' => raw"\ensuremath{\Phi}",
    'Ψ' => raw"\ensuremath{\Psi}", 'Ω' => raw"\ensuremath{\Omega}",
    '₀' => raw"\ensuremath{{}_{0}}", '₁' => raw"\ensuremath{{}_{1}}",
    '₂' => raw"\ensuremath{{}_{2}}", '₃' => raw"\ensuremath{{}_{3}}",
    '₄' => raw"\ensuremath{{}_{4}}", '₅' => raw"\ensuremath{{}_{5}}",
    '₆' => raw"\ensuremath{{}_{6}}", '₇' => raw"\ensuremath{{}_{7}}",
    '₈' => raw"\ensuremath{{}_{8}}", '₉' => raw"\ensuremath{{}_{9}}",
    '₊' => raw"\ensuremath{{}_{+}}", '₋' => raw"\ensuremath{{}_{-}}",
    '²' => raw"\ensuremath{{}^{2}}", '³' => raw"\ensuremath{{}^{3}}",
    '"' => raw"\text{\textquotedbl}", '\u00a0' => ' ', '\u2009' => ' ',
)

function tikz_safe_label(label)
    label = replace(label, TIKZ_LABEL_UNICODE...)
    # TeX processes ^^ escapes before interpreting command names or groups.
    occursin("^^", label) && throw(ArgumentError("unsafe TeX syntax in a diagram label"))
    depth = 0
    tokens = r"\\[A-Za-z@]+|\\[^\n\r]|[\s\S]"
    for entry in eachmatch(tokens, label)
        token = entry.match
        if startswith(token, '\\')
            command = token[2:end]
            (command in TIKZ_LABEL_COMMANDS ||
             (length(command) == 1 && only(command) in ('{', '}', '%', '#', '$', '&', '_', ',', ':', ';', '!', ' '))) ||
                throw(ArgumentError("unsupported TeX command in a TikZ diagram label"))
        elseif token == "{"
            depth += 1
        elseif token == "}"
            depth -= 1
            depth >= 0 || throw(ArgumentError("unbalanced braces in a TikZ diagram label"))
        elseif occursin(r"[%#$&~\p{Cc}\p{Cf}]", token)
            throw(ArgumentError("unsafe character in a TikZ diagram label"))
        end
    end
    depth == 0 || throw(ArgumentError("unbalanced braces in a TikZ diagram label"))
    return label
end

tikz_label(value) = tikz_safe_label(sprint(diagram_tex, value))

function tikz_diagram_arrow(io, direction, map; opposite=false)
    print(io, raw" \arrow[", direction, ", \"{", tikz_label(map), "}\"",
          opposite ? "'" : "", ']')
end

function tikz_diagram_path(io, path, width)
    print(io, tikz_label(domain(first(path))))
    for (index, map) in enumerate(path)
        columns = index == length(path) ? width - length(path) + 1 : 1
        tikz_diagram_arrow(io, repeat("r", columns), map)
        print(io, repeat(raw" \& {}", columns - 1), raw" \& ", tikz_label(codomain(map)))
    end
end

function tikz_diagram_square(io, across, down)
    print(io, tikz_label(domain(first(across))))
    tikz_diagram_arrow(io, "r", first(across))
    tikz_diagram_arrow(io, "d", first(down); opposite=true)
    print(io, raw" \& ", tikz_label(codomain(first(across))))
    tikz_diagram_arrow(io, "d", last(across))
    println(io, " ", '\\', '\\')
    print(io, tikz_label(codomain(first(down))))
    tikz_diagram_arrow(io, "r", last(down); opposite=true)
    print(io, raw" \& ", tikz_label(codomain(last(across))))
end

function tikz_diagram_body(io, diagram)
    println(io, raw"\begin{tikzcd}[ampersand replacement=\&, column sep=large, row sep=large]")
    if length(diagram.paths) == 2 && all(path -> length(path) == 2, diagram.paths)
        tikz_diagram_square(io, diagram.paths...)
    else
        width = maximum(length, diagram.paths)
        for (index, path) in enumerate(diagram.paths)
            index == 1 || println(io, " ", '\\', '\\')
            tikz_diagram_path(io, path, width)
        end
        if !isempty(diagram.points)
            println(io, " ", '\\', '\\')
            for (index, point) in enumerate(diagram.points)
                index == 1 || print(io, raw" \& ")
                print(io, tikz_label(point))
                index == length(diagram.points) || print(io, raw" \arrow[r, mapsto]")
            end
        end
    end
    print(io, '\n', raw"\end{tikzcd}")
end

function tikz_diagram_caption(io, diagram)
    separator = raw"\circ "
    label(map) = tikz_safe_label(sprint(diagram_tex_composition_factor, map))
    join(io, map(label, reverse(first(diagram.paths))), separator)
    print(io, diagram.status === :open ? raw" \overset{?}{=} " :
              diagram.status === :contradicted ? raw" \ne " : " = ")
    join(io, map(label, reverse(last(diagram.paths))), separator)
    print(io, raw"\quad\text{", diagram.status, '}')
end

"""
    tikz(diagram::MapDiagram)
    tikz(map::Map)

Return TikZ-cd source without invoking TeX. Place the result in a LaTeX
document that loads `tikz-cd`, `amsmath`, and `amssymb`. To render inline or
export SVG, construct the diagram with `backend=:tikz` and install the
`latex` and `dvisvgm` executables. The local renderer also uses the
`standalone` document class and T1 text encoding for escaped punctuation.
"""
function tikz(diagram::MapDiagram)
    diagram.status in (:none, :open, :assumed, :derived, :contradicted) ||
        throw(ArgumentError("invalid diagram comparison status"))
    details = diagram_detail_lines(diagram)
    comparing = diagram.status !== :none
    return sprint() do io
        table = comparing || !isempty(details)
        table && println(io, raw"\begin{tabular}{c}")
        tikz_diagram_body(io, diagram)
        if comparing
            print(io, raw" \\[4pt] \(\displaystyle ")
            tikz_diagram_caption(io, diagram)
            print(io, raw"\)")
        end
        for line in details
            print(io, raw" \\[3pt] \(\displaystyle ", tikz_safe_label(line), raw"\)")
        end
        table && print(io, '\n', raw"\end{tabular}")
    end
end

tikz(map::Map) = tikz(diagram(map))

tikz_cli() = (Sys.which("latex"), Sys.which("dvisvgm"))

function tikz_cli_ready()
    all(!isnothing, tikz_cli()) || return false
    kpsewhich = Sys.which("kpsewhich")
    kpsewhich === nothing && return true
    check = Cmd([kpsewhich, "standalone.cls", "tikz-cd.sty"])
    return success(pipeline(check; stdout=devnull, stderr=devnull))
end

Base.showable(::MIME"image/svg+xml", diagram::MapDiagram) =
    diagram.backend === :tikz && tikz_cli_ready()

const TIKZ_DOCUMENT_PREAMBLE = raw"""
\documentclass[border=5pt]{standalone}
\def\pgfsysdriver{pgfsys-dvisvgm.def}
\usepackage[T1]{fontenc}
\usepackage{amsmath,amssymb,tikz-cd}
\begin{document}
"""

function tikz_clean_svg(output, prefix)
    bounds = findfirst("<svg", output)
    bounds === nothing && error("dvisvgm did not produce any SVG")
    svg = SubString(output, first(bounds))
    endswith(strip(svg), "</svg>") || error("dvisvgm produced incomplete SVG")
    occursin(r"<(?:script|image|foreignObject)\b"i, svg) &&
        error("dvisvgm produced an unexpected SVG element")
    occursin(r"""\bhref\s*=\s*['"](?!#)|url\((?!#)"""i, svg) &&
        error("dvisvgm produced an external SVG reference")
    svg = replace(svg,
        r"""\bid=['"]""" => (part -> part * prefix),
        r"""\bhref=['"]#""" => (part -> part * prefix),
        "url(#" => "url(#" * prefix)
    return tikz_svg_background(svg)
end

function tikz_svg_background(svg)
    opening = match(r"<svg\b[^>]*>", svg)
    opening === nothing && error("dvisvgm produced an invalid SVG header")
    geometry = match(r"""\bviewBox=['"]([^'"]+)['"]""", opening.match)
    geometry === nothing && error("dvisvgm produced SVG without a view box")
    x, y, width, height = parse.(Float64, split(only(geometry.captures)))
    padding = 4
    x, y = x - padding, y - padding
    width, height = width + 2padding, height + 2padding
    header = replace(opening.match,
        r"""\bviewBox=['"][^'"]+['"]""" => "viewBox='$x $y $width $height'",
        r"""\bwidth=['"][^'"]+['"]""" => "width='$(width)pt'",
        r"""\bheight=['"][^'"]+['"]""" => "height='$(height)pt'")
    background = "<rect x='$x' y='$y' width='$width' height='$height' fill='#fff'/>"
    return replace(svg, opening.match => header * background; count=1)
end

function render_tikz_svg(diagram)
    diagram.backend === :tikz || throw(ArgumentError("choose backend=:tikz to render a diagram as SVG"))
    latex, dvisvgm = tikz_cli()
    latex === nothing && throw(ArgumentError("TikZ SVG rendering requires latex on PATH"))
    dvisvgm === nothing && throw(ArgumentError("TikZ SVG rendering requires dvisvgm on PATH"))
    source = tikz(diagram)
    return mktempdir() do directory
        write(joinpath(directory, "diagram.tex"),
              TIKZ_DOCUMENT_PREAMBLE, source, '\n', raw"\end{document}", '\n')
        compile = Cmd(Cmd([latex, "-no-shell-escape", "-halt-on-error", "-interaction=nonstopmode",
                           "diagram.tex"]); dir=directory)
        compile = addenv(compile, "openin_any" => "p", "openout_any" => "p")
        process = run(pipeline(ignorestatus(compile); stdout=devnull, stderr=devnull))
        success(process) ||
            throw(ArgumentError("TikZ compilation failed. Check that standalone.cls and tikz-cd.sty are installed and the labels use supported LaTeX."))
        convert = Cmd(Cmd([dvisvgm, "--no-fonts", "--no-styles", "--exact-bbox", "--bbox=papersize",
                           "--no-specials=ps", "--stdout", "diagram.dvi"]); dir=directory)
        output = read(pipeline(convert; stderr=devnull), String)
        return tikz_clean_svg(output, "sqt-" * basename(directory) * "-")
    end
end

Base.show(io::IO, ::MIME"image/svg+xml", diagram::MapDiagram) = print(io, render_tikz_svg(diagram))
