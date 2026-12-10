"""
The result of a zero-centered Schrieffer-Wolff calculation. All expression
fields are ordinary QExpr values. `residual` is the off-diagonal polynomial through
`order`, not a statement that the exact residual vanishes. Each `denominators`
entry is a scalar nonzero condition, an `OccupationDenominator`, or a
`TransitionDenominator` with a source-transition domain. No retained-space basis reduction is
performed. `generator_coefficients[n]` is S_n in S=sum(parameter^n*S_n).
"""
struct SWResult{D}
    generator::QExpr
    transformed_hamiltonian::QExpr
    effective_hamiltonian::QExpr
    residual::QExpr
    generator_coefficients::Tuple
    parameter::Any
    order::Int
    decomposition::D
    denominators::Tuple
    time::Any
    hbar::Any
end

function sw_context(parameter,order,space;max_steps=100000,max_terms=10000,max_depth=256)
    # Reuse the public series engine's validation, including parameter and budget
    # contracts. Independent input makes this a cheap validation-only call.
    power_series(zerooperator(space);parameter,order,max_steps,max_terms,max_depth)
    ctx=SeriesContext(parameter,0,Int(order),(),max_steps,max_terms,max_depth,0,0,
        Dict{Any,Vector{Any}}(),true)
    space isa StateSpaceModel && series_depends(space,ctx) && throw(ArgumentError("parameter-dependent model requires explicit fixed-fiber transport"))
    ctx
end

function sw_coefficients(x,parameter,order,space;kwargs...)
    ctx=sw_context(parameter,order,space;kwargs...)
    map(c->sw_normal(c,space;kwargs...),series_coefficients(x,ctx))
end

function sw_reconstruct(coefficients,parameter,space)
    result=zerooperator(space)
    for (i,c) in enumerate(coefficients)
        result += parameter^(i-1)*c
    end
    result
end

function sw_conjugate(H,S,parameter,order,space;kwargs...)
    polynomial=power_series(exp(S)*H*exp(-S);parameter,order,kwargs...)
    sw_coefficients(polynomial,parameter,order,space;kwargs...)
end

"""
    schrieffer_wolff(H; parameter, order, decomposition,
                    solver=EigenoperatorSolver(), time=nothing, hbar=1, max_steps=100000,
                    max_terms=10000, max_depth=256)

Construct S=sum(parameter^n*S_n) so exp(S)*H*exp(-S) is block diagonal through
`order` about parameter=0. H0 is the zeroth Taylor coefficient. Both H and H0's
block membership are verified through the retained order; S_n is required to be
anti-Hermitian and block off-diagonal. At each step solve [H0,S_n]=off(R_n) and
independently verify cancellation at every order already calculated.

The decomposition supplies the full ambient space. The default solver attempts
to infer monomial eigenoperators; supply an EigenoperatorSolver basis or extend
solve_generator for other Hamiltonians. Symbolic denominator conditions are
returned, not numerically certified. Resonant, unverified, or uncovered terms
raise errors. With `time`, the same driver solves [H0,Sn]-im*hbar*∂t(Sn)=off(Rn)
and uses the connection term for |ψ′⟩=exp(S)|ψ⟩. Use HarmonicSolver or extend
solve_time_generator. Finite matrix truncation is not performed.
"""
function schrieffer_wolff(H::QExpr;parameter,order,decomposition::BlockDecomposition,
        solver=EigenoperatorSolver(),time=nothing,hbar=1,max_steps=100000,max_terms=10000,max_depth=256)
    full=decomposition.space
    limits=(;max_steps,max_terms,max_depth)
    filter_time=block_time(decomposition.diagonal)
    filter_time===nothing || isequal(filter_time,time) || throw(ArgumentError("harmonic transition selection requires the same SW time variable"))
    ctx=sw_context(parameter,order,full;limits...)
    time===nothing || frame_parameters(time,parameter,hbar,full;limits...)
    clean(x)=time===nothing ? sw_normal(x,full;limits...) : time_clean(x,time,full;limits...)
    function transformed_coefficients(h,s,n)
        time===nothing && return sw_conjugate(h,s,parameter,n,full;limits...)
        p=frame_transform(h,exp(s);time,parameter,order=n,hbar,space=full,limits...)
        map(clean,sw_coefficients(p,parameter,n,full;limits...))
    end
    original=clean(H)
    hc=sw_coefficients(original,parameter,order,full;limits...)
    h0=hc[1]
    identity=identityoperator(full)
    diagonalpart(identity,decomposition;limits...)==identity ||
        throw(ArgumentError("block map must preserve the ambient identity"))
    diagonalpart(zerooperator(full),decomposition;limits...).op===:zero ||
        throw(ArgumentError("block map must preserve zero"))
    for (i,c) in enumerate(hc)
        clean(c-adjoint(c)).op===:zero ||
            throw(ArgumentError("Hamiltonian coefficient of order $(i-1) is not provably Hermitian"))
        check_block_map(c,decomposition;limits...)
    end
    offdiagonalpart(h0,decomposition;limits...).op===:zero ||
        throw(ArgumentError("H0 must be block diagonal under the supplied decomposition"))
    # Operate on the retained polynomial; omitted higher input coefficients cannot
    # affect lower orders because the generator has zero constant term.
    h=sw_reconstruct(hc,parameter,full)
    generator=zerooperator(full)
    coefficients=QExpr[]
    conditions=Any[]
    transformed=hc
    for n in 1:order
        previous=transformed_coefficients(h,generator,n)
        _,off=check_block_map(previous[n+1],decomposition;limits...)
        sn=zerooperator(full)
        if off.op!==:zero
            solution=time===nothing ? solve_generator(solver,h0,off,decomposition;limits...) :
                solve_time_generator(solver,h0,off,decomposition;time,hbar,limits...)
            solution isa QExpr && (solution=GeneratorSolution(solution))
            solution isa GeneratorSolution || throw(ArgumentError("generator solver must return QExpr or GeneratorSolution"))
            isequal(solution.generator.sig,ambient_signature(full)) ||
                throw(ArgumentError("generator solver changed the ambient signature at order $n"))
            series_depends(solution.generator,ctx) &&
                throw(ArgumentError("generator coefficient S_$n must be independent of the expansion parameter"))
            sn=clean(solution.generator)
            clean(sn+adjoint(sn)).op===:zero ||
                throw(ArgumentError("generator coefficient S_$n is not provably anti-Hermitian"))
            diagonalpart(sn,decomposition;limits...).op===:zero ||
                throw(ArgumentError("generator coefficient S_$n violates the off-diagonal gauge"))
            connection=time===nothing ? zerooperator(full) : im*hbar*differentiate(sn,time;limits...)
            clean(h0*sn-sn*h0-connection-off).op===:zero ||
                throw(ArgumentError("generator solver failed the generator equation at order $n"))
            for denominator in solution.denominators
                series_depends(denominator,ctx) &&
                    throw(ArgumentError("generator denominator must be independent of the expansion parameter"))
                sw_condition!(conditions,denominator)
            end
        end
        push!(coefficients,sn)
        generator += parameter^n*sn
        transformed=transformed_coefficients(h,generator,n)
        for (k,c) in enumerate(transformed)
            clean(c-adjoint(c)).op===:zero ||
                throw(ArgumentError("transformed coefficient of order $(k-1) lost Hermiticity"))
            _,residual=check_block_map(c,decomposition;limits...)
            residual.op===:zero || throw(ArgumentError(
                "SW cancellation failed at order $(k-1) after computing S_$n"))
        end
    end
    effective=map(c->diagonalpart(c,decomposition;limits...),transformed)
    hp=sw_reconstruct(transformed,parameter,full)
    heff=sw_reconstruct(effective,parameter,full)
    residual=clean(hp-heff)
    SWResult(generator,hp,heff,residual,Tuple(coefficients),parameter,Int(order),
        decomposition,Tuple(conditions),time,hbar)
end

"""
    transform(A, result::SWResult; order=result.order, kwargs...)

Apply the same exp(S)*A*exp(-S) transformation used for the Hamiltonian. A may
contain the expansion parameter. The requested order must not exceed the known
generator order. A must be an endomorphism supported in the result's ambient
space. This does not project the observable or transform a state.
"""
function transform(A::QExpr,result::SWResult;order=result.order,
        max_steps=100000,max_terms=10000,max_depth=256)
    order isa Integer && !(order isa Bool) && 0<=order<=result.order ||
        throw(ArgumentError("observable order must be between zero and the calculated generator order"))
    limits=(;max_steps,max_terms,max_depth)
    full=result.decomposition.space
    input=sw_normal(A,full;limits...)
    coeffs=sw_conjugate(input,result.generator,result.parameter,order,full;limits...)
    sw_reconstruct(coeffs,result.parameter,full)
end
