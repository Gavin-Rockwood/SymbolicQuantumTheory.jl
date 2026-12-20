"""
    StateNotation(; qualifier=nothing, roman=true, show_name=false)

Display labels inside a ket, with an optional family qualifier outside it.
`qualifier` is a Symbol or `nothing`. `roman=true` uses upright LaTeX lettering
for descriptive qualifiers; use `roman=false` for mathematical labels such as
`x` and `p`. Use `show_name=true` to display the state name in place of labels.
This metadata does not define state identity or algebraic behavior.
"""
struct StateNotation
    qualifier::Union{Nothing,Symbol}
    roman::Bool
    show_name::Bool
end

StateNotation(qualifier, roman) = StateNotation(qualifier, roman, false)
StateNotation(; qualifier=nothing, roman=true, show_name=false) = StateNotation(qualifier, roman, show_name)
