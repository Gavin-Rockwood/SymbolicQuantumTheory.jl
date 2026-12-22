function prepare_basis_overlap(algebra, target::Symbol, source::Symbol, data; rows=nothing, cols=nothing)
    target = finite_basis_family(algebra, target)
    source = finite_basis_family(algebra, source)
    check_basis_compatibility(target, source)
    isequal(target.reference, source.reference) &&
        throw(ArgumentError("a cross-basis overlap needs two different basis declarations"))
    rows, cols = basis_order(target, rows; complete=false), basis_order(source, cols; complete=false)
    matrix = finite_overlap_data(data, rows, cols)
    if basis_order_complete(target, rows) && basis_order_complete(source, cols)
        check_basis_unitarity(matrix)
        check_basis_operator_actions(algebra, target, source, rows, cols, matrix)
    else
        check_partial_basis_overlaps(matrix)
    end
    known = basis_overlap_matrix(algebra, target, source, rows, cols)
    for index in eachindex(matrix, known)
        exact_basis_scalar(known[index]) && !basis_exact_equal(known[index], matrix[index]) &&
            throw(ArgumentError("the proposed overlap contradicts an established overlap"))
    end
    return rows, cols, Tuple(Tuple(matrix[i, :]) for i in axes(matrix, 1))
end

function overlap_factory(algebra, target, source, rows, cols, data)
    original = getfield(algebra, :_factory)
    original isa QuantumDeclarationFactory || return nothing
    build = function (space, factory, captures)
        prior = QuantumDeclarationFactory(original.build, captures, factory.instance_name)
        rebuilt = build_quantum_declaration(CanonicalQuantumMechanics, prior, space)
        return with_overlaps(rebuilt, target, source, data; rows, cols)
    end
    return QuantumDeclarationFactory(build, original.captures, original.instance_name)
end

function attach_basis_overlaps(algebra, target, source, data; rows=nothing, cols=nothing, rebuild=true)
    target === source && throw(ArgumentError("an overlap declaration requires two different bases"))
    declared_basis_overlap(algebra, target, source) === nothing ||
        throw(ArgumentError("this pair of bases already has an overlap declaration"))
    rows, cols, data = prepare_basis_overlap(algebra, target, source, data; rows, cols)
    check_defining_data((rows, cols, data))
    members = getfield(algebra, :_members).families
    rule = BasisOverlapRule(getproperty(members, target), getproperty(members, source), rows, cols, data)
    factory = rebuild ? overlap_factory(algebra, target, source, rows, cols, data) : getfield(algebra, :_factory)
    return with_state_rules(algebra, algebra.space, (rule,); factory)
end

"""
    with_overlaps(algebra, target, source, data; rows=nothing, cols=nothing)

Return a new algebra instance with the declared overlaps from `source` to
`target`. The table entry at `(i, j)` is the overlap of the target ket in
row `i` with the source ket in column `j`. A callback supplies values in
the same order. The reverse overlap is inferred by conjugation.
"""
function with_overlaps(algebra::QAlgebra{CanonicalQuantumMechanics}, target::Symbol, source::Symbol,
                       data; rows=nothing, cols=nothing)
    return attach_basis_overlaps(algebra, target, source, data; rows, cols)
end
