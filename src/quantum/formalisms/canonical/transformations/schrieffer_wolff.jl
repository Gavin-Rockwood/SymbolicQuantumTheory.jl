"""A Schrieffer–Wolff expansion in an operator algebra or a declared finite basis."""
struct SchriefferWolffResult{T,P,B,G,H,L,R,C,D,Q,O}
    parameter::P
    order::Int
    discarded_order::Int
    blocks::B
    generator::CanonicalExpr
    effective_hamiltonian::CanonicalExpr
    generator_coefficients::G
    hamiltonian_coefficients::H
    basis::T
    relations::Relations
    conserve::C
    occupation::O
    time::D
    hbar::Q
    max_terms::L
    replay_coefficients::R
end

function Base.show(io::IO, result::SchriefferWolffResult)
    print(io, "SchriefferWolffResult(order=", result.order, ", parameter=")
    show(io, result.parameter)
    print(io, ")")
end

function sw_polynomial(coefficients, public_coefficients, parameter, backend, zero, template, first_degree; relations)
    nonzero = ntuple(length(coefficients)) do i
        return backend.equal(coefficients[i], zero, i + first_degree - 1) ? nothing : public_coefficients[i]
    end
    ordered = first_degree == 0 ? nonzero : (nothing, nonzero...)
    return frame_reconstruct(ordered, parameter, template; relations)
end

sw_present(coefficient, zero) = coefficient === nothing ? zero : coefficient

function sw_frame(A, S, order, backend, zero; derivative=nothing, hbar=1)
    derivatives = derivative === nothing ? nothing :
                  map(value -> value === nothing ? nothing : derivative(value), S)
    raw = frame_coefficients(A, S, order, backend.bracket; degree_bracket=true,
                             normalize=backend.normalize, max_terms=backend.max_terms,
                             derivative=derivatives, hbar)
    return map(value -> sw_present(value, zero), raw)
end

function sw_solve(A, backend, zero, order; derivative=nothing, hbar=1)
    _, off = backend.split(first(A), 0)
    backend.equal(off, zero, 0) ||
        throw(ArgumentError("H0 must preserve the retained sectors"))
    S = ()
    H = (first(A),)
    for n in 1:order
        current = sw_frame(A, S, n, backend, zero; derivative, hbar)
        remainder = last(current)
        kept, off = backend.split(remainder, n)
        if backend.equal(off, zero, n)
            backend.equal(remainder, kept, n) ||
                throw(ArgumentError("the sector split changed the retained coefficient at degree $n"))
            all(i -> backend.equal(H[i], current[i], i - 1), eachindex(H)) ||
                throw(ArgumentError("frame replay changed a lower coefficient at degree $n"))
            S = (S..., nothing)
            H = current
            continue
        end
        candidate = backend.normalize(backend.solve(off, n), n)
        backend.equal(candidate, -backend.adjoint(candidate), n) ||
            throw(ArgumentError("the degree $n generator is not anti-Hermitian"))
        diagonal, _ = backend.split(candidate, n)
        backend.equal(diagonal, zero, n) ||
            throw(ArgumentError("the degree $n generator has a retained component"))
        generator_equation = backend.bracket(first(A), candidate, n)
        if derivative !== nothing
            generator_equation -= frame_connection(derivative(candidate), hbar)
        end
        backend.equal(generator_equation, off, n) ||
            throw(ArgumentError("the generator equation failed at degree $n"))
        S = (S..., candidate)
        replay = sw_frame(A, S, n, backend, zero; derivative, hbar)
        all(i -> backend.equal(H[i], replay[i], i - 1), eachindex(H)) ||
            throw(ArgumentError("installing the degree $n generator changed a lower coefficient"))
        _, residual = backend.split(last(replay), n)
        backend.equal(last(replay), kept, n, remainder) && backend.equal(residual, zero, n, remainder) ||
            throw(ArgumentError("the transformed Hamiltonian has an unresolved residual at degree $n"))
        H = replay
    end
    return S, H
end

function sw_validate_parameter(parameter)
    parameter isa Real && (!is_concrete_scalar(parameter) || isfinite(parameter)) ||
        throw(ArgumentError("the perturbation parameter must be a finite real scalar"))
    if parameter isa Symbolics.Num && !is_concrete_scalar(parameter)
        SymbolicUtils.issym(Symbolics.value(parameter)) ||
            throw(ArgumentError("a symbolic perturbation parameter must be a single variable"))
    end
    return parameter
end

function sw_algebraic_backend(H0, V, conserve, relations, max_terms)
    ctx = _algebraic_sw_backend(H0, V, relations, conserve, max_terms)
    return merge(sw_algebraic_frame(ctx, max_terms),
                 (; split=(A,n) -> _transition_split(ctx, A, n),
                    solve=(A,n) -> _transition_solve(ctx, A, n), adjoint=lazy_quantum_adjoint))
end

function sw_algebraic_frame(ctx, max_terms)
    return (; normalize=(A,n) -> _transition_normalize(ctx, A, n),
            bracket=(A,B,n) -> _transition_bracket(ctx, A, B, n),
            equal=(A,B,n,scale=nothing) -> _transition_zero(ctx, A-B, n),
            max_terms, input=identity, output=identity)
end

"""
    schrieffer_wolff(H0, V; basis=nothing, conserve=nothing, parameter=λ, order=2, time=nothing, hbar=1, occupation=nothing, relations=Relations(), max_terms=4096)

Solve the frame generated by S for H0 + parameter*V through degrees
one to four. With an explicit complete orthonormal basis, H0 must be
diagonal. In this case `max_terms` bounds the number of matrix entries.
Optional labels set the basis order, and optional blocks give one
retained block ID per state. By default each state forms its own block.

Without a basis, use the declared operator algebra and retain transitions
with zero gap, or retain transitions preserving every charge in the tuple
`conserve`. Eliminated transitions require a proved nonzero energy gap. Here
`max_terms` bounds the symbolic expansion.

With `time=t`, the algebraic solver accepts finite scalar harmonics in V,
with time-independent H0 and charges. For exp(-im*ν*t) times a transition
of gap Δ, it uses the divisor Δ-hbar*ν. By default an exact zero divisor
belongs to the retained sector. Use rational or symbolic coefficients,
frequencies and hbar. The algebraic residual checks use exact equality,
so floating-point roundoff can cause a solve to fail.

Supply `occupation=(basis=family, levels=labels)` to obtain a finite
occupation-sector expansion including the virtual stencil of those levels.

Generator coefficient n has degree n. Hamiltonian coefficient n+1 has
degree n. The first omitted degree is recorded in `discarded_order`.
"""
function schrieffer_wolff(H0::CanonicalExpr, V::CanonicalExpr;
                          basis=nothing, labels=nothing, blocks=nothing, conserve=nothing,
                          parameter=Symbolics.variable(:λ), order::Int=2, time=nothing, hbar=1,
                          occupation=nothing, relations::Relations=Relations(), max_terms::Integer=4096)
    1 <= order <= 4 || throw(ArgumentError("Schrieffer–Wolff supports orders 1 through 4"))
    max_terms > 0 || throw(ArgumentError("max_terms must be positive"))
    sw_validate_parameter(parameter)
    derivative = nothing
    algebraic = basis === nothing && occupation === nothing
    if occupation !== nothing
        basis === nothing && labels === nothing && conserve === nothing && time === nothing ||
            throw(ArgumentError("occupation requires static single-mode selection via occupation.basis and occupation.levels"))
    end
    if algebraic
        labels === nothing && blocks === nothing ||
            throw(ArgumentError("labels and blocks require a finite basis"))
        check_frame_operators(H0, V)
        sw_check_expression_parameter(parameter, (H0, V, conserve))
        if time === nothing
            backend = sw_algebraic_backend(H0, V, conserve, relations, max_terms)
        else
            sw_check_driven_inputs(H0, conserve, parameter, time, hbar, relations)
            backend = sw_driven_backend(H0, V, conserve, time, hbar, relations, max_terms)
            derivative = sw_harmonic_derivative
        end
        H, M = backend.normalize(backend.input(H0), 0), backend.normalize(backend.input(V), 1)
        zero = backend.normalize(backend.input(0 * (H0 + V)), 0)
        if derivative !== nothing
            backend.equal(M, backend.adjoint(M), 1) ||
                throw(ArgumentError("V must be Hermitian"))
        end
        selection, ids = nothing, nothing
    else
        time === nothing || throw(ArgumentError("driven Schrieffer–Wolff requires the algebraic solver"))
        conserve === nothing || throw(ArgumentError("conserve requires the algebraic solver"))
        if occupation === nothing
            selection = sw_complete_basis(basis, labels, max_terms)
            H, M = sw_matrix(H0, selection, relations), sw_matrix(V, selection, relations)
        else
            sw_check_expression_parameter(parameter, (H0, V))
            selection = sw_occupation_selection(H0, V, occupation, order, relations, max_terms)
            H, M = sw_occupation_coefficients(selection)
            selection = (; selection.states, selection.boundaries, selection.levels, selection.requested_levels)
        end
        sw_check_parameter(parameter, H, M)
        sw_check_hermitian(H, "H0")
        sw_check_hermitian(M, "V")
        n = size(H, 1)
        all(iszero(H[i, j]) for i in 1:n for j in 1:n if i != j) ||
            throw(ArgumentError("H0 must be diagonal in the selected basis"))
        ids = blocks === nothing ? Tuple(1:n) : Tuple(blocks)
        length(ids) == n || throw(ArgumentError("supply one block identifier per selected state"))
        backend = occupation === nothing ? sw_finite_backend(H, selection, ids, relations, max_terms) :
                  sw_occupation_backend(H, selection, ids, relations, max_terms)
        zero = zeros(Int, size(H))
    end
    S, transformed = sw_solve((H, M), backend, zero, order; derivative, hbar)
    typed_generators = map(value -> sw_present(value, zero), S)
    generators = map(backend.output, typed_generators)
    hamiltonians = map(backend.output, transformed)
    template = backend.output(zero)
    generator = sw_polynomial(typed_generators, generators, parameter, backend, zero, template, 1; relations)
    effective = sw_polynomial(transformed, hamiltonians, parameter, backend, zero, template, 0; relations)
    replay_frame = if algebraic
        function (A)
            check_frame_operators(A, template)
            support = A + template
            ctx = _transition_context(support, relations, max_terms)
            frame = time === nothing ? sw_algebraic_frame(ctx, max_terms) :
                    sw_driven_frame(ctx, time, max_terms)
            return frame, frame.normalize(frame.input(0 * support), 0), support
        end
    else
        _ -> (backend, zero, template)
    end
    function replay_coefficients(coefficients, replay_template, connection)
        frame, frame_zero, support = replay_frame(replay_template)
        inputs = map(A -> A === nothing ? nothing : frame.input(A), coefficients)
        algebraic || sw_check_parameter(parameter, filter(!isnothing, inputs)...)
        rotated = sw_frame(inputs, S, order, frame, frame_zero;
                           derivative=connection ? derivative : nothing, hbar)
        public_rotated = map(frame.output, rotated)
        return sw_polynomial(rotated, public_rotated, parameter, frame, frame_zero, support, 0; relations)
    end
    return SchriefferWolffResult(parameter, order, order + 1, ids, generator, effective,
                                 generators, hamiltonians, selection, relations, conserve, occupation, time, hbar,
                                 backend.max_terms, replay_coefficients)
end

"""Conjugate an operator independent of the perturbation parameter through the stored order."""
function transform(A::CanonicalExpr, result::SchriefferWolffResult)
    sw_check_replay_parameter((A,), result)
    return result.replay_coefficients((A,), A, false)
end

"""Replay a solved frame with Hamiltonian coefficients at degrees zero and one."""
function frame_transform(H0::CanonicalExpr, V::CanonicalExpr, result::SchriefferWolffResult)
    sw_check_replay_parameter((H0, V), result)
    return result.replay_coefficients((H0, V), H0 + V, true)
end

function sw_symbolic_parameter(parameter)
    return parameter isa Symbolics.Num && !is_concrete_scalar(parameter)
end

function sw_check_expression_parameter(parameter, expressions)
    sw_symbolic_parameter(parameter) || return nothing
    frame_depends(expressions, parameter) &&
        throw(ArgumentError("Schrieffer–Wolff coefficients must be independent of the perturbation parameter"))
    return nothing
end

sw_check_replay_parameter(expressions, result) =
    sw_check_expression_parameter(result.parameter, expressions)

"""Replay a solved frame on a Hamiltonian polynomial in the stored symbolic parameter."""
function frame_transform(H::CanonicalExpr, result::SchriefferWolffResult)
    sw_symbolic_parameter(result.parameter) ||
        throw(ArgumentError("replay a numeric solve using frame_transform(H0, V, result)"))
    coefficients = frame_polynomial(H, result.parameter, result.order;
                                    relations=result.relations, max_terms=result.max_terms)
    return result.replay_coefficients(coefficients, H, true)
end
