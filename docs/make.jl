import Pkg

const DOCS = @__DIR__
const REPO = dirname(DOCS)
const BUILD = joinpath(DOCS, "build")

# Resolve dependencies into the depot without modifying the checked-in
# project manifest. Examples load the package from this checkout.
mktempdir() do project
    for file in ("Project.toml", "Manifest.toml")
        source = joinpath(REPO, file)
        isfile(source) && cp(source, joinpath(project, file))
    end
    Pkg.activate(project; io=devnull)
    Pkg.instantiate(; allow_autoprecomp=false)
end
Pkg.activate(DOCS; io=devnull)
Pkg.instantiate()
pushfirst!(LOAD_PATH, DOCS, REPO)

using Documenter
using DocumenterVitepress

# Documenter captures LaTeX from examples. The VitePress writer needs a
# render rule for it alongside its existing Markdown and image renderers.
DocumenterVitepress.mime_priority(::MIME"text/latex") = 1.5
function DocumenterVitepress.render_mime(io::IO, ::MIME"text/latex", node, content, page, doc; kwargs...)
    math = strip(content)
    for (opening, closing) in ((raw"$$", raw"$$"), (raw"$", raw"$"), (raw"\[", raw"\]"), (raw"\(", raw"\)"))
        startswith(math, opening) && endswith(math, closing) || continue
        math = strip(chop(math; head=length(opening), tail=length(closing)))
        break
    end
    println(io, "\n", raw"$$", '\n', math, '\n', raw"$$", '\n')
end

include("pages.jl")

const PAGES = [
    (section.title => Any[(section.landing == START_PAGE ? "Start" : section.title) => section.landing,
                          section.groups...]
     for section in SECTIONS)...,
    ARCHIVE_PAGE,
]
const ARTICLES = Set([
    (section.landing for section in SECTIONS)...,
    (last(item) for section in SECTIONS for group in section.groups for item in last(group))...,
    last(ARCHIVE_PAGE),
])

page_route(path) = "/" * replace(path, r"(^|/)index\.md$" => s"\1", r"\.md$" => "")
function nav_link(title, path; fragment="", active_match=nothing)
    link = "{ text: $(repr(title)), link: $(repr(page_route(path) * fragment))"
    active_match === nothing || (link *= ", activeMatch: $(repr(active_match))")
    return link * " }"
end

function write_navigation(path)
    open(path, "w") do io
        println(io, "export const nav = [")
        println(io, "  ", nav_link("Start", START_PAGE;
                                  active_match=raw"(?:^|/)guide(?:/index(?:\.html)?|/)?$"), ",")
        for section in SECTIONS
            section.landing == HOME_PAGE && continue
            link = section.landing == START_PAGE ?
                   nav_link(section.title, START_PAGE; fragment=GUIDE_DIRECTORY,
                            active_match=raw"(?:^|/)guide/(?!index(?:\.html)?$).+") :
                   nav_link(section.title, section.landing)
            println(io, "  ", link, ",")
        end
        println(io, "]\nexport const sidebar = {")
        for section in SECTIONS
            section.landing == HOME_PAGE && continue
            println(io, "  ", repr(page_route(section.landing)), ": [")
            title = section.landing == START_PAGE ? "Start" : section.title
            println(io, "    ", nav_link(title, section.landing), ",")
            for (group, entries) in section.groups
                links = join((nav_link(title, page) for (title, page) in entries), ", ")
                println(io, "    { text: ", repr(group), ", items: [", links, "] },")
            end
            println(io, "  ],")
        end
        println(io, "}")
    end
end

function copy_reference(path, output)
    mkpath(dirname(output))
    cp(path, output; force=true)
end

function copy_v1(source)
    archive = joinpath(REPO, "V1")
    sections = filter(isdir, (joinpath(archive, "examples"), joinpath(archive, "src")))
    for section in sections, (root, directories, files) in walkdir(section)
        filter!(name -> !startswith(name, ".") && !islink(joinpath(root, name)), directories)
        for name in files
            path = joinpath(root, name)
            startswith(name, ".") && continue
            islink(path) && continue
            splitext(name)[2] in (".jl", ".ipynb") || continue
            copy_reference(path, joinpath(source, "V1", relpath(path, archive)))
        end
    end
end

function index_directory(directory)
    open(joinpath(directory, "index.html"), "w") do io
        println(io, """<!doctype html>
            <html lang="en">
            <meta charset="utf-8">
            <title>V1 archive files</title>
            <h1>V1 archive files</h1>
            <ul>""")
        for name in readdir(directory)
            name == "index.html" && continue
            href = isdir(joinpath(directory, name)) ? name * "/" : name
            label = replace(name, '&' => "&amp;", '<' => "&lt;", '>' => "&gt;", '"' => "&quot;")
            target = replace(href, '&' => "&amp;", '"' => "&quot;")
            println(io, "<li><a href=\"$target\">$label</a></li>")
        end
        println(io, "</ul></html>")
    end
end

function stage_reference(source, relative)
    filename = endswith(relative, ".md") ? relative * ".txt" : relative
    output = joinpath("reference", filename)
    copy_reference(joinpath(REPO, relative), joinpath(source, output))
    return output
end

function stage_page(source, name)
    input = joinpath(DOCS, name)
    output = joinpath(source, name)
    mkpath(dirname(output))
    content = read(input, String)
    content = replace(content, r"(?m)^\$\$[ \t]*\n(.*?)\n\$\$[ \t]*$"s => s"```math
\1
```")
    content = replace(content, r"\]\(([^)#]+)(#[^)]*)?\)" => function (link)
        parts = split(chop(link; head=2, tail=1), '#'; limit=2)
        target = first(parts)
        anchor = length(parts) == 2 ? "#" * last(parts) : ""
        occursin(r"^[a-zA-Z][a-zA-Z0-9+.-]*:", target) && return link
        destination = normpath(joinpath(dirname(input), target))
        relative = relpath(destination, REPO)
        startswith(relative, "..") && error("Link outside the repository in $input: $target")
        docpage = relpath(destination, DOCS)
        relative = if docpage in ARTICLES
            docpage
        elseif docpage == "guide/core.md"
            "core/index.md"
        elseif docpage == "guide/diagrams.md"
            "core/diagrams.md"
        elseif docpage == "notebooks.md"
            "examples/index.md"
        elseif name == "history.md" && isdir(destination) && relative in ("V1", "V1/examples", "V1/src")
            joinpath(relative, "index.html")
        elseif name == "history.md" && isfile(destination) &&
               any(prefix -> startswith(relative, prefix), ("docs/src/", "docs/development/"))
            stage_reference(source, relative)
        elseif !startswith(docpage, "..") && isfile(destination) &&
               lowercase(splitext(docpage)[2]) in (".svg", ".png", ".jpg", ".jpeg", ".webp")
            copy_reference(destination, joinpath(source, docpage))
            docpage
        else
            error("Unsupported local link in $input: $target")
        end
        href = replace(relpath(joinpath(source, relative), dirname(output)), '\\' => '/')
        return "]($href$anchor)"
    end)
    write(output, content)
end

function stage_aliases(public_dir)
    base = "/" * strip(get(ENV, "DOCS_BASE_PATH", ""), '/')
    endswith(base, '/') || (base *= "/")
    for (alias, page) in ALIASES
        suffix = haskey(ENV, "DOCS_BASE_PATH") && !endswith(page, '/') ? ".html" : ""
        destination = base * page * suffix
        anchor_routes = if alias == "guide/core"
            extension = haskey(ENV, "DOCS_BASE_PATH") ? ".html" : ""
            join((
                "$(repr(anchor)): $(repr(base * "core/" * section * extension))"
                for (anchor, section) in (
                    "#local-relations-and-domain-checks" => "relations",
                    "#cartesian-products-and-pullbacks" => "products",
                    "#linear-and-inner-product-spaces" => "linear",
                )
            ), ", ")
        else
            ""
        end
        content = """
            <!doctype html>
            <html lang="en">
            <meta charset="utf-8">
            <meta name="robots" content="noindex">
            <link rel="canonical" href="$destination">
            <title>Page moved</title>
            <script>
            const anchors = {$anchor_routes}
            const target = anchors[location.hash.toLowerCase()]
            location.replace((target || $(repr(destination))) + location.search + (target ? '' : location.hash))
            </script>
            <p>This page moved. <a href="$destination">Open the current page</a>.</p>
            </html>
            """
        for path in (alias * ".html", joinpath(alias, "index.html"))
            output = joinpath(public_dir, path)
            mkpath(dirname(output))
            write(output, content)
        end
    end
end

function build_site(source)
    theme = joinpath(source, ".vitepress")
    cp(joinpath(DOCS, "theme", ".vitepress"), theme)
    for name in sort!(collect(ARTICLES))
        stage_page(source, name)
    end
    for relative in LEGACY_DOWNLOADS
        if endswith(relative, ".ipynb")
            snapshot = joinpath(DOCS, "reference", relative)
            isfile(snapshot) || error("Missing legacy notebook snapshot: $snapshot")
            copy_reference(snapshot, joinpath(source, "reference", relative))
        elseif isfile(joinpath(REPO, relative))
            stage_reference(source, relative)
        end
    end

    copy_v1(source)
    staged_archive = joinpath(source, "V1")
    if isdir(staged_archive)
        for (root, _, _) in walkdir(staged_archive)
            index_directory(root)
        end
    end

    makedocs(;
        root=DOCS,
        source,
        build=BUILD,
        sitename="SymbolicQuantumTheory.jl",
        remotes=nothing,
        format=MarkdownVitepress(;
            repo="github.com/Gavin-Rockwood/SymbolicQuantumTheory",
            devbranch="main",
            description="Symbolic quantum theory in Julia.",
            build_vitepress=false,
            clean_md_output=false,
            deploy_decision=Documenter.DeployDecision(
                all_ok=false, repo="github.com/Gavin-Rockwood/SymbolicQuantumTheory", subfolder=""),
        ),
        pages=PAGES,
    )
    vitepress = joinpath(BUILD, ".documenter")
    write_navigation(joinpath(vitepress, ".vitepress", "navigation.mts"))
    public_dir = joinpath(vitepress, "public")
    mkpath(public_dir)
    for directory in ("reference", "V1")
        staged = joinpath(vitepress, directory)
        isdir(staged) && mv(staged, joinpath(public_dir, directory))
    end
    stage_aliases(public_dir)
    # The writer emits bare build-root paths for validated archive assets.
    for (root, _, files) in walkdir(vitepress)
        for file in files
            endswith(file, ".md") || continue
            path = joinpath(root, file)
            write(path, replace(read(path, String), "](reference/" => "](/reference/", "](V1/" => "](/V1/"))
        end
    end
end

mktempdir(build_site)

cd(DOCS) do
    if !isfile(joinpath(DOCS, "node_modules", ".package-lock.json")) ||
       mtime(joinpath(DOCS, "package-lock.json")) > mtime(joinpath(DOCS, "node_modules", ".package-lock.json"))
        run(`npm ci --no-audit --no-fund`)
    end
    run(`npm run docs:build`)
end
