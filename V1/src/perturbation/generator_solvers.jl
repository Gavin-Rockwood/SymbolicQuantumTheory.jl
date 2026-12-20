"""A solved SW generator and scalar or occupation-dependent nonzero conditions."""
struct GeneratorSolution
    generator::QExpr
    denominators::Tuple
end
GeneratorSolution(generator::QExpr;denominators=()) = GeneratorSolution(generator,Tuple(denominators))

"""
    EigenoperatorSolver()
    EigenoperatorSolver((T1=>gap1, T2=>gap2, ...))

Solve [H0,S]=R from eigenoperators satisfying [H0,T]=gap*T. With no declarations,
attempt to infer gaps for each normal-form monomial of R. A declared basis may
contain linear combinations (e.g. spin raising/lowering operators); its span is
solved by exact scalar elimination. Every eigenrelation and eliminated-sector
membership is verified. Unknown scalar denominators are recorded as nonzero
conditions. This solver does not treat operator-valued gaps as scalars.
"""
struct EigenoperatorSolver
    pairs::Tuple
    function EigenoperatorSolver(pairs=())
        entries=Tuple(pairs)
        all(p->p isa Pair && first(p) isa QExpr && last(p) isa Number,entries) ||
            throw(ArgumentError("eigenoperator declarations must be operator=>scalar_gap pairs"))
        new(entries)
    end
end

function sw_terms(x)
    result=Dict{QExpr,Any}()
    x.op===:zero && return result
    for term in (x.op===:add ? x.args : (x,))
        c,base=term.op===:scale ? term.args : (1,term)
        result[base]=rational_scalar(get(result,base,0)+c)
        rational_scalar_zero(result[base]) && delete!(result,base)
    end
    result
end

function sw_condition!(conditions,value;reason="denominator")
    value isa Number || throw(ArgumentError("$reason must be scalar"))
    value=rational_scalar(value)
    rational_scalar_zero(value) && throw(ArgumentError("zero $reason: resonant terms cannot be eliminated; retain them in a block"))
    raw=SymbolicUtils.unwrap(value)
    concrete = value isa Symbolics.Num ?
        (SymbolicUtils.isconst(raw) ? SymbolicUtils.unwrap_const(raw) : nothing) :
        value isa Complex{<:Symbolics.Num} ? nothing : value
    if concrete !== nothing
        isfinite(concrete) || throw(ArgumentError("$reason must be finite"))
    elseif !any(d->isequal(d,value),conditions)
        push!(conditions,value)
    end
    value
end

# Solve the scalar span of the eigenoperators, not just exact monomial matches.
# Free coordinates in an overcomplete basis are set to zero deterministically.
function sw_coordinates(columns,rhs,conditions)
    keys_all=Set{QExpr}(keys(rhs))
    for column in columns
        union!(keys_all,keys(column))
    end
    rows=sort!(collect(keys_all);by=structuralkey)
    m,n=length(rows),length(columns)
    matrix=Any[get(columns[j],rows[i],0) for i in 1:m,j in 1:n]
    values=Any[get(rhs,row,0) for row in rows]
    pivots=Pair{Int,Int}[]
    nextrow=1
    for col in 1:n
        nextrow>m && break
        available=[i for i in nextrow:m if !rational_scalar_zero(matrix[i,col])]
        isempty(available) && continue
        pivot=first(available)
        if pivot!=nextrow
            matrix[nextrow,:],matrix[pivot,:]=copy(matrix[pivot,:]),copy(matrix[nextrow,:])
            values[nextrow],values[pivot]=values[pivot],values[nextrow]
        end
        divisor=sw_condition!(conditions,matrix[nextrow,col];reason="basis pivot")
        matrix[nextrow,:]=Any[rational_scalar(v*exactinv(divisor)) for v in matrix[nextrow,:]]
        values[nextrow]=rational_scalar(values[nextrow]*exactinv(divisor))
        for i in 1:m
            i==nextrow && continue
            factor=matrix[i,col]
            rational_scalar_zero(factor) && continue
            matrix[i,:]=Any[rational_scalar(matrix[i,j]-factor*matrix[nextrow,j]) for j in 1:n]
            values[i]=rational_scalar(values[i]-factor*values[nextrow])
        end
        push!(pivots,nextrow=>col)
        nextrow+=1
    end
    for i in 1:m
        all(rational_scalar_zero,matrix[i,:]) && !rational_scalar_zero(values[i]) &&
            throw(ArgumentError("eliminated term $(rows[i]) is outside the eigenoperator span; extend the solver basis"))
    end
    result=Any[0 for _ in 1:n]
    for (row,col) in pivots
        result[col]=values[row]
    end
    result
end

"""
    solve_generator(solver, H0, remainder, decomposition; kwargs...)

Extension protocol for [H0,S]=remainder. Return `GeneratorSolution(S;
 denominators=(...))`, or a QExpr if no denominator conditions are introduced.
The SW driver independently validates signature, equation, gauge, parameter
independence and anti-Hermiticity. A callable solver receives `(H0, remainder,
 decomposition)`; custom solver types may extend this method directly.
"""
function solve_generator(solver,H0::QExpr,rhs::QExpr,decomposition::BlockDecomposition;kwargs...)
    solver(H0,rhs,decomposition)
end

function solve_generator(solver::EigenoperatorSolver,H0::QExpr,rhs::QExpr,
                         decomposition::BlockDecomposition;kwargs...)
    full=decomposition.space
    clean(x)=ordered_coefficient_normalize(x,full;kwargs...)
    remainder=clean(rhs)
    remainder.op===:zero && return GeneratorSolution(remainder)
    entries=solver.pairs
    if isempty(entries)
        inferred=Pair[]
        for base in sort!(collect(keys(sw_terms(remainder)));by=structuralkey)
            action=sw_terms(clean(H0*base-base*H0))
            isempty(action) && throw(ArgumentError("resonant eliminated term $base commutes with H0"))
            length(action)==1 && haskey(action,base) || throw(ArgumentError(
                "$base is not an eigenoperator of [H0,⋅]; supply raising/lowering combinations in EigenoperatorSolver"))
            push!(inferred,base=>action[base])
        end
        entries=Tuple(inferred)
    end
    operators=QExpr[]
    gaps=Any[]
    for (operator,gap) in entries
        op=clean(operator)
        op.op!==:zero || throw(ArgumentError("an eigenoperator must be nonzero"))
        clean(H0*op-op*H0-gap*op).op===:zero ||
            throw(ArgumentError("declared eigenoperator does not satisfy [H0,T]=gap*T: $operator"))
        diagonalpart(op,decomposition;kwargs...).op===:zero ||
            throw(ArgumentError("eigenoperator must belong to the eliminated sector: $operator"))
        push!(operators,op);push!(gaps,rational_scalar(gap))
    end
    conditions=Any[]
    coefficients=sw_coordinates(sw_terms.(operators),sw_terms(remainder),conditions)
    result=zerooperator(full)
    for (coefficient,op,gap) in zip(coefficients,operators,gaps)
        rational_scalar_zero(coefficient) && continue
        denominator=sw_condition!(conditions,gap;reason="transition gap")
        result += rational_scalar(coefficient*exactinv(denominator))*op
    end
    GeneratorSolution(clean(result);denominators=conditions)
end
