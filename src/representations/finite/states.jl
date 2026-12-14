function ket(name::Symbol,m::StateSpaceModel;amplitudes,normalized=true,atol=0)
    require_finite_basis(m)
    v=collect(amplitudes)
    length(v)==m.dimension || throw(ArgumentError("one amplitude per basis vector required"))
    a=reshape(v,:,1);freeze_geometry_matrix(a,m.dimension,1)
    atol isa Real && !(atol isa Symbolics.Num) && isfinite(atol) && atol>=0 || throw(ArgumentError("atol must be concrete, finite and nonnegative"))
    normalized && abs(sum(abs2,v)-1)>atol && throw(ArgumentError("state is not unit normalized to the requested tolerance"))
    finite_map(name,tensor_unit_model(mapcontext(m)),m,a)
end
function finite_expectation(a,k,m)
    require_finite_basis(m)
    v=finite_matrix(k,tensor_unit_model(mapcontext(m)),m)
    rational_scalar(only(adjoint(v)*finite_matrix(a,m)*v))
end
function density(k::QExpr;model::StateSpaceModel)
    finite_matrix(k,tensor_unit_model(mapcontext(model)),model)
    k*adjoint(k)
end
function density(name::Symbol,m::StateSpaceModel,a::AbstractMatrix;atol=0)
    require_finite_basis(m);freeze_geometry_matrix(a,m.dimension,m.dimension)
    atol isa Real && !(atol isa Symbolics.Num) && isfinite(atol) && atol>=0 || throw(ArgumentError("atol must be concrete, finite and nonnegative"))
    maximum(abs,a-adjoint(a))<=atol && abs(LinearAlgebra.tr(a)-1)<=atol || throw(ArgumentError("density matrix must be Hermitian and have unit trace"))
    minimum(LinearAlgebra.eigvals(LinearAlgebra.Hermitian(complex.(float.(a)))))>=-atol || throw(ArgumentError("density matrix is not positive to the requested tolerance"))
    finite_map(name,m,m,a)
end
# Model-explicit queries leave the existing legacy predicate meanings unchanged.
function finite_kind(x,m,kind)
    require_finite_basis(m)
    ismorphism(x) || return false
    kind===:isoperator && return domain(x)==codomain(x)==m.object
    unit=tensor_unit_model(mapcontext(m)).object
    kind===:isket && return domain(x)==unit && codomain(x)==m.object
    kind===:isbra && return domain(x)==m.object && codomain(x)==unit
    kind===:isscalar && return domain(x)==codomain(x)==unit
    false
end
function finite_overlap(a,b,m)
    unit=tensor_unit_model(mapcontext(m))
    va=finite_matrix(a,unit,m);vb=finite_matrix(b,unit,m)
    finite_coefficient(rational_scalar(only(adjoint(va)*vb)))
end
function finite_normalization(x,m)
    norm=finite_overlap(x,x,m)
    norm isa Symbolics.Num && return nothing
    norm isa Complex{Symbolics.Num} && return nothing
    isone(norm)
end
