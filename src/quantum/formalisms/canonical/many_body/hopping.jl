function check_hopping_weight(weight)
    (weight isa ScalarQuotient || conjugatable_scalar(weight)) &&
        (!(weight isa Number) || !is_concrete_scalar(weight) || isfinite(weight)) ||
        throw(ArgumentError("each hopping amplitude must be a finite scalar or symbolic coefficient"))
    return weight
end

function hopping_weight(amplitude, geometry, link)
    amplitude isa ScalarValue && return check_hopping_weight(amplitude)
    applicable(amplitude, geometry, link) ||
        throw(ArgumentError("the hopping amplitude must be a scalar or callable as amplitude(geometry, link)"))
    return check_hopping_weight(amplitude(geometry, link))
end

function hopping_ladder(modes, geometry)
    basis = occupation_mode_family(modes)
    basis === nothing && throw(ArgumentError("hopping requires an occupation mode algebra"))
    count = basis.check_labels.count
    count isa Int && count != length(geometry) &&
        throw(DimensionMismatch("the geometry and mode algebra must have the same site count"))
    return hasproperty(modes, :c) ? modes.c : modes.a
end

oriented_hopping(ladder, link, weight) =
    weight * ladder[link.target]' * ladder[link.source]

"""
    hopping_hamiltonian(modes, geometry::LatticeGeometry, amplitude=1)

Build a Hermitian hopping Hamiltonian on one boson, fermion, or
`multiparticle` mode algebra. Each oriented link from `source` to
`target` contributes `t * a[target]' * a[source]` and its adjoint,
where `a` is the annihilation family of the mode algebra. The
amplitude `t` is either the supplied scalar or the value of
`amplitude(geometry, link)`. Include any overall minus sign or
boundary phase in this amplitude.

Each link is used once, including distinct periodic images with the
same site labels. A link from a site to a periodic image of itself
contributes both orientations to the site's occupation. The geometry
must have the declared site count if the mode count is fixed.
"""
function hopping_hamiltonian(modes::QAlgebra{CanonicalQuantumMechanics},
                             geometry::LatticeGeometry, amplitude=1)
    ladder = hopping_ladder(modes, geometry)
    constant = amplitude isa ScalarValue
    constant && check_hopping_weight(amplitude)
    terms = CanonicalExpr[]
    for link in links(geometry)
        weight = constant ? amplitude : hopping_weight(amplitude, geometry, link)
        is_additive_zero(weight) && continue
        forward = oriented_hopping(ladder, link, weight)
        push!(terms, forward, forward')
    end
    isempty(terms) && return 0 * modes.I
    return ordered_sum(terms, modes)
end

"""
    bond_current(modes, geometry::LatticeGeometry, link, amplitude=1; hbar=1)

Return the particle current on one link, with positive flow from source
to target. For the forward term `F = t * a[target]' * a[source]`, the
current is `im * (F' - F) / hbar`. This is the negative phase derivative
of the link Hamiltonian divided by `hbar` when the forward amplitude is
multiplied by `exp(im * phase)`.

Select a stored link by its signed index or by an oriented `LatticeLink`.
Reversing the selection negates the current and still evaluates the amplitude
in the stored orientation. Parallel images give separate currents. An image
link from a site to itself can carry current while giving zero net inflow to
that site. The site continuity equation sums incoming currents and subtracts
outgoing currents. Symbolic `hbar` retains its nonzero requirement.
"""
function bond_current(modes::QAlgebra{CanonicalQuantumMechanics}, geometry::LatticeGeometry,
                      link, amplitude=1; hbar=1)
    finite_real_parameter(hbar) && !(Symbolics.value(hbar) isa Bool) ||
        throw(ArgumentError("hbar must be a finite real scalar"))
    index = lattice_path_index(geometry, link)
    direction = index < 0 ? -im : im
    scale = is_scalar_unit(hbar) ? direction : guarded_divide(direction, hbar)
    ladder = hopping_ladder(modes, geometry)
    stored = links(geometry)[abs(index)]
    weight = hopping_weight(amplitude, geometry, stored)
    is_additive_zero(weight) && return scale * (0 * modes.I)
    forward = oriented_hopping(ladder, stored, weight)
    return scale * (forward' - forward)
end

hopping_conjugate(weight) = conjugated_scalar(weight)
hopping_conjugate(weight::ScalarQuotient) =
    guarded_divide(map(hopping_conjugate, weight.arguments)...)

function hopping_loop_weights(path::LatticePath, amplitude)
    path.source == path.target || throw(ArgumentError("a hopping loop must close in site labels"))
    amplitude isa ScalarValue && check_hopping_weight(amplitude)
    geometry = path.geometry
    declared = links(geometry)
    cache = Dict{Int,ScalarValue}()
    return map(path.indices) do index
        physical = abs(index)
        weight = get!(cache, physical) do
            hopping_weight(amplitude, geometry, declared[physical])
        end
        return index < 0 ? hopping_conjugate(weight) : weight
    end
end

function loop_multiply(left, right)
    left isa Integer && right isa Integer && return Base.Checked.checked_mul(left, right)
    left isa Number && right isa Number && return left * right
    is_scalar_unit(left) && return right
    is_scalar_unit(right) && return left
    # Keep pending conditions even when another factor is zero.
    return algebra_value(*, (left, right), ComplexField())
end

"""
    hopping_loop_product(path::LatticePath, amplitude=1)

Multiply the hopping amplitudes on a path closed in site labels, including a
path with nonzero winding. The amplitude uses the same scalar or
`amplitude(geometry, link)` convention as [`hopping_hamiltonian`](@ref).
Evaluate each distinct used link in its declared orientation once, and
conjugate its amplitude for reverse traversal. The empty loop gives one.
"""
function hopping_loop_product(path::LatticePath, amplitude=1)
    return foldl(loop_multiply, hopping_loop_weights(path, amplitude); init=1)
end

function concrete_hopping_phase(weight)
    value = float(weight)
    scale = max(abs(real(value)), abs(imag(value)))
    iszero(scale) && throw(DomainError(weight, "a zero hopping amplitude has no flux phase"))
    scaled = value / scale
    return scaled / abs(scaled)
end

"""
    hopping_flux_phase(path::LatticePath, amplitude=1)

Return the unit complex phase of the oriented hopping loop product. Zero
amplitudes have no phase. For numerical amplitudes, normalize each factor
before multiplying so that their magnitudes do not enter the calculation.
For symbolic numerical products, guard division by the modulus until it is
known to be nonzero. Resolve scalar points and guarded hopping quotients
to numbers before requesting their phase.
"""
function hopping_flux_phase(path::LatticePath, amplitude=1)
    weights = hopping_loop_weights(path, amplitude)
    if all(weight -> weight isa Number && is_concrete_scalar(weight), weights)
        return prod(concrete_hopping_phase, weights; init=1)
    end
    any(is_additive_zero, weights) &&
        throw(DomainError(0, "a zero hopping amplitude has no flux phase"))
    product = foldl(loop_multiply, weights; init=1)
    product isa Number ||
        throw(ArgumentError("resolve loop amplitudes to numbers or symbolic numerical scalars before normalizing"))
    return guarded_divide(product, sqrt(real(product)^2 + imag(product)^2))
end

function peierls_scalar_arithmetic(operation, left, right)
    value = contraction_arithmetic(operation, left, right)
    value === nothing && throw(ArgumentError("projected probe coefficients must be finite"))
    return value
end

function peierls_projection(direction, delta)
    projection = 0
    for (component, offset) in zip(direction, delta)
        product = peierls_scalar_arithmetic(*, component, offset)
        projection = peierls_scalar_arithmetic(+, projection, product)
    end
    return projection
end

"""
    peierls_probe(modes, geometry::LatticeGeometry, direction, amplitude=1)

Return the hopping Hamiltonian and the first two longitudinal Peierls
response operators as (; H0, J, K). A uniform probe A changes the
forward amplitude of each link by exp(im*A*d), where d is the projection
of its image displacement onto direction. The convention is
H(A) = H0 − A*J + A^2*K/2 to second order. In units where ħ = 1, J
is the sum of the bond currents weighted by d.

Use real direction components in the geometry's coordinate order.
A scalar direction is accepted in one dimension. The direction is used
as given, so its scale sets the strength of the probe. The hopping
amplitude uses the scalar or callback convention of hopping_hamiltonian.
"""
function peierls_probe(modes::QAlgebra{CanonicalQuantumMechanics},
                       geometry::LatticeGeometry, direction, amplitude=1)
    components = lattice_vector(direction)
    vectors = isempty(geometry.coordinates) ? geometry.periods : geometry.coordinates
    isempty(vectors) || length(components) == length(first(vectors)) ||
        throw(DimensionMismatch("the probe direction must match the geometry dimension"))
    ladder = hopping_ladder(modes, geometry)
    constant = amplitude isa ScalarValue
    constant && check_hopping_weight(amplitude)
    hamiltonian, current, diamagnetic = CanonicalExpr[], CanonicalExpr[], CanonicalExpr[]
    for link in links(geometry)
        weight = constant ? amplitude : hopping_weight(amplitude, geometry, link)
        is_additive_zero(weight) && continue
        forward = oriented_hopping(ladder, link, weight)
        backward = forward'
        push!(hamiltonian, forward, backward)
        d = peierls_projection(components, displacement(geometry, link))
        is_additive_zero(d) && continue
        current_scale = basis_literal(peierls_scalar_arithmetic(*, im, d))
        square = peierls_scalar_arithmetic(*, d, d)
        diamagnetic_scale = basis_literal(-square)
        push!(current, current_scale * (backward - forward))
        push!(diamagnetic, diamagnetic_scale * (forward + backward))
    end
    assemble(terms) = isempty(terms) ? 0 * modes.I : ordered_sum(terms, modes)
    return (; H0=assemble(hamiltonian), J=assemble(current), K=assemble(diamagnetic))
end
