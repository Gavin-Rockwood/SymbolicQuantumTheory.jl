function conductivity_matrix(matrix, name)
    return map(matrix) do value
        value isa Number && !is_concrete_scalar(value) && (value = numerical(value))
        value isa Number && is_concrete_scalar(value) && isfinite(value) ||
            throw(ArgumentError("$name must contain finite numerical entries"))
        return float(value)
    end
end

function conductivity_hermitian(matrix, name, atol)
    tolerance = atol === nothing ? 64eps(real(eltype(matrix))) * LinearAlgebra.opnorm(matrix, Inf) : atol
    isapprox(matrix, matrix'; atol=tolerance, rtol=0) ||
        throw(ArgumentError("$name must be Hermitian to the stated tolerance"))
    return LinearAlgebra.Hermitian(matrix)
end

conductivity_real(value) = value isa Real && !(value isa Bool) && is_concrete_scalar(value) && isfinite(value)

"""
    longitudinal_conductivity(H, J, K, omega; eta, hbar=1, volume=1, atol=nothing)
    longitudinal_conductivity(H, J, K, basis, omega; labels=nothing,
                              relations=Relations(), eta, hbar=1, volume=1, atol=nothing)

Return the zero-temperature longitudinal response in a finite sector with a
unique ground state. The Hermitian matrices follow `H(A) = H - A*J + A^2*K/2 + …`.
In a Peierls probe, `A` times the projected link displacement is the hopping
phase, and `J` is the observable conjugate to `A`. The field is
`E = -∂ₜA`. The second method obtains the three matrices from canonical
operators in a selected finite basis or occupation sector.

For complex angular frequency `z = omega + im*eta` with `eta > 0`, the
retarded `susceptibility` sums
`abs2(J[n,0]) * (1/(hbar*z - Δ_n) - 1/(hbar*z + Δ_n))` over excited states.
The returned `conductivity` is `im*(diamagnetic + susceptibility)/(volume*z)`,
where `diamagnetic` is the ground-state expectation of `K`. The returned
`stiffness` is the ground-state energy curvature `diamagnetic + χ(0)` before
volume normalization. The returned `gap` is the lowest excitation energy,
or infinity for a one-dimensional sector. A vector or range of frequencies
uses one eigendecomposition and returns vectors of conductivity and susceptibility.

A degenerate ground state raises an error. Optional `atol` sets the absolute
tolerance for Hermiticity and ground-state degeneracy. The default tolerances
use the matrix precision and the matrix or energy scale of each check.
All matrix entries must be numerical after any substitutions. The
eigensolver works in Float32 or Float64, including complex matrices.
"""
function longitudinal_conductivity(H::AbstractMatrix, J::AbstractMatrix, K::AbstractMatrix,
                                   omega::Union{Real,AbstractVector}; eta, hbar=1, volume=1, atol=nothing)
    size(H, 1) > 0 && size(H, 1) == size(H, 2) && size(H) == size(J) == size(K) ||
        throw(DimensionMismatch("H, J, and K must be nonempty square matrices of the same size"))
    (omega isa Real ? conductivity_real(omega) : all(conductivity_real, omega)) ||
        throw(ArgumentError("frequencies must be finite real scalars"))
    all(conductivity_real, (eta, hbar, volume)) && eta > 0 && hbar > 0 && volume > 0 ||
        throw(ArgumentError("eta, hbar, and volume must be finite positive real scalars"))
    atol === nothing || conductivity_real(atol) && atol >= 0 ||
        throw(ArgumentError("atol must be a finite nonnegative real scalar"))

    h, j, k = map(conductivity_matrix, (H, J, K), ("H", "J", "K"))
    T = mapreduce(typeof, promote_type, Iterators.flatten((h, j, k)); init=Float32)
    R = real(T)
    R in (Float32, Float64) ||
        throw(ArgumentError("conductivity matrices require machine floating-point precision"))
    h, j, k = map(Matrix{T}, (h, j, k))
    # Shift the energy origin before diagonalizing and testing the gap.
    h -= real(h[1, 1]) * LinearAlgebra.I
    h, j, k = map((matrix, name) -> conductivity_hermitian(matrix, name, atol), (h, j, k), ("H", "J", "K"))
    spectrum = LinearAlgebra.eigen(h)
    energies, vectors = spectrum.values, spectrum.vectors
    ground = view(vectors, :, 1)
    gaps = view(energies, 2:length(energies)) .- first(energies)
    gap = isempty(gaps) ? R(Inf) : first(gaps)
    threshold = atol === nothing ? 64eps(R) * maximum(abs, energies) : atol
    gap > threshold || throw(ArgumentError("the ground state must be nondegenerate to the stated tolerance"))

    diamagnetic = real(LinearAlgebra.dot(ground, k, ground))
    matrix_elements = view(vectors, :, 2:length(energies))' * (j * ground)
    weights = abs2.(matrix_elements)
    stiffness = diamagnetic - 2sum((weight / delta for (weight, delta) in zip(weights, gaps)); init=zero(R))

    function response(frequency)
        z = complex(float(frequency), float(eta))
        energy = hbar * z
        susceptibility = sum(zip(weights, gaps); init=zero(energy)) do (weight, delta)
            weight * (inv(energy - delta) - inv(energy + delta))
        end
        conductivity = im * (diamagnetic + susceptibility) / (volume * z)
        return (; conductivity, susceptibility)
    end
    if omega isa Real
        (; conductivity, susceptibility) = response(omega)
    else
        samples = map(response, omega)
        conductivity = map(sample -> sample.conductivity, samples)
        susceptibility = map(sample -> sample.susceptibility, samples)
    end
    return (; conductivity, stiffness, diamagnetic, susceptibility, gap)
end

function longitudinal_conductivity(H::CanonicalExpr, J::CanonicalExpr, K::CanonicalExpr,
                                   basis::Union{BoundQuantumFamily,Tuple,OccupationSector}, omega;
                                   labels=nothing, relations=Relations(), kwargs...)
    matrices = map((H, J, K)) do expr
        map(value -> value isa Number && !is_concrete_scalar(value) ? numerical(value, relations) : value,
            operator_matrix(expr, basis; labels, relations))
    end
    return longitudinal_conductivity(matrices..., omega; kwargs...)
end
