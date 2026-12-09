"""
    StateNotation(; qualifier=nothing, roman=true)

Display labels inside a ket, with an optional family qualifier outside it.
`qualifier` is a Symbol or `nothing`. `roman=true` uses upright LaTeX lettering
for descriptive qualifiers; use `roman=false` for mathematical labels such as
`x` and `p`. This metadata does not define state identity or algebraic behavior.
"""
struct StateNotation
    qualifier::Union{Nothing,Symbol}
    roman::Bool
end

StateNotation(; qualifier=nothing, roman=true) = StateNotation(qualifier, roman)
