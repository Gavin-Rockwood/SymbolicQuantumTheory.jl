function latex_text(value)
    return replace(string(value),
                   '\\' => raw"\textbackslash{}", '{' => raw"\{", '}' => raw"\}",
                   '$' => raw"\$", '&' => raw"\&", '#' => raw"\#", '%' => raw"\%",
                   '_' => raw"\_", '^' => raw"\textasciicircum{}",
                   '~' => raw"\textasciitilde{}", '\n' => ' ', '\r' => ' ')
end

function latex_label(name::Symbol)
    name === :↑ && return raw"\uparrow"
    name === :↓ && return raw"\downarrow"
    name === :J₊ && return raw"\mathrm{J}_{+}"
    name === :J₋ && return raw"\mathrm{J}_{-}"
    return raw"\mathrm{" * latex_text(name) * "}"
end

function latex_label(indices::Tuple)
    return sprint() do io
        print(io, '{')
        for (position, index) in pairs(indices)
            position == 1 || print(io, ',')
            if index isa Symbol
                print(io, latex_label(index))
            else
                show_latex_atom(io, index)
            end
        end
        print(io, '}')
    end
end

function display_space_label(space)
    current = space
    while current isa Space
        if current.method === identity && length(current.arguments) == 1 &&
           only(current.arguments) isa Symbol
            return only(current.arguments)
        end
        current = current.underlying
    end
    return string(space)
end
