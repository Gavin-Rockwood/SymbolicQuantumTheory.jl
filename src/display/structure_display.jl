structure_label_text(label::AbstractString) =
    replace(label, r"[\p{Cc}\p{Cf}]" => " ")

function structure_label_lines(label; columns=34)
    lines = String[]
    line = ""
    for word in split(structure_label_text(label))
        if !isempty(line) && length(line) + length(word) + 1 > columns
            push!(lines, line)
            line = ""
        end
        if length(word) > columns
            chunks = map(join, collect(Iterators.partition(word, columns)))
            append!(lines, chunks[1:end-1])
            word = last(chunks)
        end
        line = isempty(line) ? String(word) : line * " " * word
    end
    isempty(line) || push!(lines, line)
    return lines
end

function mermaid_escape(label)
    safe = structure_label_text(label)
    # Protect both Mermaid's syntax and HTML-sensitive label characters.
    return replace(safe, r"""["\x27\x60\[\]{}<>|&;#%\\]""" =>
        (special -> "#" * string(Int(only(special))) * ";"))
end

function mermaid_node_label(node)
    title = structure_label_lines(node.title)
    details = Iterators.flatten(map(structure_label_lines, node.details))
    return join(map(mermaid_escape, (title..., details...)), "<br/>")
end

"""
    mermaid(view::StructureDiagram)

Return a Mermaid flowchart with undirected links for structural relationships.
The source is deterministic and can be reused in a Mermaid-compatible viewer.
"""
function mermaid(view::StructureDiagram)
    return sprint() do io
        println(io, "flowchart TB")
        for (id, node) in enumerate(view.nodes)
            println(io, "    n", id, "[\"", mermaid_node_label(node), "\"]")
        end
        for edge in view.edges
            print(io, "    n", edge.from, " ---")
            isempty(edge.label) || print(io, "|\"", mermaid_escape(edge.label), "\"|")
            println(io, " n", edge.to)
        end
    end
end

const StructureMermaidMIME = MIME"text/vnd.mermaid"

Base.showable(::StructureMermaidMIME, view::StructureDiagram) = view.backend === :mermaid

function Base.show(io::IO, ::StructureMermaidMIME, view::StructureDiagram)
    view.backend === :mermaid ||
        throw(ArgumentError("choose backend=:mermaid for Mermaid notebook display"))
    print(io, mermaid(view))
end

function structure_outline(io, view, index, prefix, indent, seen)
    node = view.nodes[index]
    print(io, prefix, structure_label_text(node.title))
    if index in seen
        print(io, " [see above]")
        return
    end
    push!(seen, index)
    for detail in node.details
        print(io, '\n', indent, "• ", structure_label_text(detail))
    end
    edges = filter(edge -> edge.from == index, view.edges)
    for (position, edge) in enumerate(edges)
        last_edge = position == length(edges)
        arm = last_edge ? "└─ " : "├─ "
        trail = last_edge ? "   " : "│  "
        role = isempty(edge.label) ? "" : structure_label_text(edge.label) * " · "
        print(io, '\n')
        structure_outline(io, view, edge.to, indent * arm * role, indent * trail, seen)
    end
end

Base.show(io::IO, view::StructureDiagram) =
    structure_outline(io, view, view.root, "", "", Set{Int}())

Base.show(io::IO, ::MIME"text/plain", view::StructureDiagram) = show(io, view)
