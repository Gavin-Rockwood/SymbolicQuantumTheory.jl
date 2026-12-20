import Pkg
Pkg.instantiate()

using Documenter
using DocumenterVitepress

const DOCS = @__DIR__
const REPO = dirname(DOCS)
const BUILD = joinpath(DOCS, "build")

function copy_reference(path, output)
    mkpath(dirname(output))
    cp(path, output; force=true)
end

function copy_v1(source)
    archive = joinpath(REPO, "V1")
    for section in ("examples", "src"), (root, directories, files) in walkdir(joinpath(archive, section))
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

function stage_page(source, input, name)
    output = joinpath(source, name)
    mkpath(dirname(output))
    content = read(input, String)
    if name == "index.md"
        content = replace(content, r"^# [^\n]+\n\n" => "## Getting started\n\n"; count=1)
        content = first(split(content, "\n## Maintaining this guide"; limit=2))
    end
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
        if relative == "docs/README.md"
            relative = "index.md"
        elseif relative == "examples/README.md"
            relative = "notebooks.md"
        elseif relative == "docs/history.md" || startswith(relative, "docs/guide/")
            relative = relpath(destination, DOCS)
        elseif isdir(destination) && relative in ("V1", "V1/examples", "V1/src")
            relative = joinpath(relative, "index.html")
        elseif isfile(destination) && !islink(destination) &&
               any(prefix -> startswith(relative, prefix), ("examples/", "plan/", "docs/src/", "docs/development/"))
            endswith(relative, ".md") && (relative *= ".txt")
            relative = joinpath("reference", relative)
            copy_reference(destination, joinpath(source, relative))
        else
            error("Unsupported local link in $input: $target")
        end
        href = replace(relpath(joinpath(source, relative), dirname(output)), '\\' => '/')
        return "]($href$anchor)"
    end)
    write(output, content)
end

function build_site(source)
    cp(joinpath(DOCS, "theme", ".vitepress"), joinpath(source, ".vitepress"))
    stage_page(source, joinpath(DOCS, "README.md"), "index.md")
    stage_page(source, joinpath(DOCS, "history.md"), "history.md")
    notebooks = String[]
    for name in readdir(joinpath(DOCS, "guide"))
        endswith(name, ".md") || continue
        input = joinpath(DOCS, "guide", name)
        stage_page(source, input, joinpath("guide", name))
        for link in eachmatch(r"\[([^\]\n]+)\]\(\.\./\.\./examples/([^()]+\.ipynb)\)", read(input, String))
            title, filename = link.captures
            push!(notebooks, "- [$title](reference/examples/$filename)")
        end
    end
    write(joinpath(source, "notebooks.md"), "# Notebooks referenced by the guide\n\n" *
          join(unique(notebooks), "\n") * "\n")

    copy_v1(source)
    for (root, _, _) in walkdir(joinpath(source, "V1"))
        index_directory(root)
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
        pages=[
            "Home" => "index.md",
            "Guide" => [
                "Spaces and maps" => "guide/core.md",
                "Expressions and algebras" => "guide/quantum.md",
                "Measurements" => "guide/measurements.md",
                "Finite representations" => "guide/representations.md",
                "Diagrams" => "guide/diagrams.md",
            ],
            "Notebooks" => "notebooks.md",
            "V1 archive" => "history.md",
        ],
    )
    vitepress = joinpath(BUILD, ".documenter")
    public_dir = joinpath(vitepress, "public")
    mkpath(public_dir)
    for directory in ("reference", "V1")
        mv(joinpath(vitepress, directory), joinpath(public_dir, directory))
    end
    # The VitePress writer emits bare build-root paths for validated local assets.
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
