const DeltaIndex = Union{Number,Symbol,Point,ScalarQuotient}
const ConcreteDeltaIndex = Union{Integer,Rational,AbstractFloat}

delta_label(value) = value
function delta_label(value::Symbolics.Num)
    literal = Symbolics.value(value)
    return literal isa Number ? literal : value
end

"""
    delta(i, j)

The Kronecker delta of two labels. Equal labels give one and established
distinct labels give zero. An undecided comparison stays symbolic. For two
tuples of labels, take the product of the coordinate deltas.
"""
function delta(i::DeltaIndex, j::DeltaIndex)
    i, j = delta_label(i), delta_label(j)
    isequal(i, j) && return 1
    if i isa Number && j isa Number
        difference = basis_reduce(i - j)
        if difference isa Number && is_concrete_scalar(difference)
            return Int(iszero(difference))
        end
    elseif (i isa Symbol && j isa Union{Symbol,Number}) || (j isa Symbol && i isa Number)
        return 0
    end
    return Point(delta, (i, j), ComplexField(), (Membership(RealField()), Nonnegative()))
end

delta(i::ConcreteDeltaIndex, j::ConcreteDeltaIndex) = Int(i == j)
delta(i::Symbol, j::Symbol) = Int(i === j)

function delta(left::Tuple, right::Tuple)
    length(left) == length(right) || return 0
    isequal(left, right) && return 1
    length(left) == 1 && return delta(only(left), only(right))
    factors = ScalarValue[]
    for (i, j) in zip(left, right)
        factor = delta(i, j)
        is_additive_zero(factor) && return 0
        is_scalar_unit(factor) || push!(factors, factor)
    end
    return something(indexed_coefficients(factors, ComplexField(), Relations()), 1)
end

point_identity_arguments(::typeof(delta), arguments) = Set(arguments)

rebuild_constructed(::typeof(delta), value::Point, arguments, relations) = delta(arguments...)
construct_core_term(::typeof(delta), arguments::Tuple{DeltaIndex,DeltaIndex}) = delta(arguments...)

function simplify_scalar_point(::typeof(delta), value, relations, max_terms)
    i, j = value.arguments
    for equation in relations.equations
        left, right = equation.left, equation.right
        (isequal(i, left) && isequal(j, right) || isequal(i, right) && isequal(j, left)) && return 1
    end
    return delta(related_quantum_scalar(i, relations), related_quantum_scalar(j, relations))
end

function show_constructed(io::IO, ::typeof(delta), value::Point)
    print(io, "δ(")
    join(io, value.arguments, ", ")
    print(io, ')')
end

function show_latex_point(io, ::typeof(delta), value)
    i, j = value.arguments
    print(io, raw"\delta_{")
    show_latex_atom(io, i)
    print(io, ',')
    show_latex_atom(io, j)
    print(io, '}')
end
