"""Construct the Pauli algebra with generators `sx`, `sy`, and `sz`."""
function pauli_algebra()
    square = SymbolicUtils.@rule (~a * ~b) => pauli_square(~a, ~b)
    power = SymbolicUtils.@rule ((~a) ^ (~n)) => pauli_power(~a, ~n)
    return Algebra(; product_rule=pauli_product, generators=(:sx, :sy, :sz), adjoints=(sx=:sx, sy=:sy, sz=:sz),
        invertible_generators=(:sx, :sy, :sz),
        rules=QAlgebraRules(constructor_rules=(square, power)),
        generator_notation=pauli_notation,spin_basis=(:sx,:sy,:sz))
end

function pauli_notation(name,latex)
    name in (:sx,:sy,:sz) || return nothing
    axis=string(last(string(name)))
    (label=math_hat(latex ? "\\sigma" : "σ",latex)*(latex ? "_{"*axis*"}" : axis),scripted=false)
end

function pauli_square(a, b)
    same_algebra_generators(a, b, pauli_product) && isequal(a, b) || return nothing
    return identityoperator(a.atom.data.space)
end

function pauli_power(a, n)
    owns_generator(a, pauli_product) && n isa Integer || return nothing
    return iseven(n) ? identityoperator(a.sig.left) : a
end

function pauli_product(a, b)
    same_algebra_generators(a, b, pauli_product) || return nothing
    h = a.atom.data.space
    a.atom.name === b.atom.name && return identityoperator(h)
    cyclic = (:sx, :sy, :sz)
    i = findfirst(==(a.atom.name), cyclic)
    j = findfirst(==(b.atom.name), cyclic)
    k = 6 - i - j
    sign = mod(j - i, 3) == 1 ? 1 : -1
    return sign * im * generator(h, cyclic[k])
end
