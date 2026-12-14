"""A theory declaration joins optional structures; it does not quantize geometry."""
struct QuantumTheory
    id::UUID
    name::Symbol
    role::Symbol
    geometry::Any
    history_base::Union{Nothing,AbstractBase}
    state_model::Union{Nothing,StateSpaceModel}
    algebra::Union{Nothing,AlgebraPresentation}
    representation::Any
    conditions::Tuple
    data::NamedTuple
end
function QuantumTheory(name::Symbol;role=:algebraic,geometry=nothing,history_base=nothing,
        state_model=nothing,algebra=nothing,representation=nothing,conditions=(),data=(;))
    role in (:algebraic,:mechanics,:lattice,:field,:parameter_family) || throw(ArgumentError("unknown theory role"))
    geometry===nothing || geometry isa Union{AbstractBase,Bundle} || throw(ArgumentError("geometry must be an explicit base or bundle"))
    history_base===nothing || history_base isa AbstractBase || throw(ArgumentError("history base must be geometric"))
    state_model===nothing || state_model isa StateSpaceModel || throw(ArgumentError("expected a state-space model"))
    algebra===nothing || algebra isa AlgebraPresentation || throw(ArgumentError("expected an algebra presentation"))
    if representation!==nothing
        representation isa Union{MatrixRepresentation,OperatorRepresentation} || throw(ArgumentError("unsupported theory representation"))
        algebra===nothing && (algebra=representation.presentation)
        algebra.id==representation.presentation.id || throw(ArgumentError("representation belongs to a different presentation"))
        if state_model!==nothing
            if representation isa MatrixRepresentation
                require_finite_basis(state_model)
                state_model.dimension==representation.dimension || throw(ArgumentError("representation and model dimensions differ"))
            else
                space_model(representation.space)==state_model || throw(ArgumentError("operator representation belongs to a different model"))
            end
        end
    end
    if state_model!==nothing && geometry isa Bundle && geometric_origin(state_model)!==nothing
        geometric_origin(state_model)==geometry || throw(ArgumentError("model and declared bundle origins differ"))
    end
    origin=geometry===nothing && state_model!==nothing ? geometric_origin(state_model) : geometry
    configuration=origin isa Bundle ? origin.base : origin
    role===:mechanics && history_base!==nothing && configuration==history_base && throw(ArgumentError("mechanics history and configuration bases must be distinct declarations"))
    all(c->c isa GeometryCondition,conditions) || throw(ArgumentError("theory conditions must be explicit GeometryCondition records"))
    data isa NamedTuple || throw(ArgumentError("theory data must be an immutable named tuple"))
    QuantumTheory(uuid4(),name,role,geometry,history_base,state_model,algebra,representation,Tuple(conditions),data)
end
geometry_conditions(t::QuantumTheory)=Tuple(unique((t.conditions...,
    (t.state_model===nothing ? () : geometry_conditions(t.state_model))...)))

struct AlgebraicState
    representation::MatrixRepresentation
    density::FrozenMatrix
    atol::Real
end
function AlgebraicState(r::MatrixRepresentation,rho::AbstractMatrix;atol=0)
    r.presentation.object.context.dagger || throw(ArgumentError("a positive algebraic state requires a star/dagger presentation"))
    m=finite_hilbert_model(:state_carrier,r.dimension)
    density(:state,m,rho;atol) # Reuse the explicit finite positivity/normalization checks.
    AlgebraicState(r,FrozenMatrix(rho),atol)
end
state_value(s::AlgebraicState,x::QExpr)=finite_coefficient(rational_scalar(LinearAlgebra.tr(materialize(s.density)*represent(x,s.representation))))

function lattice_theory(name::Symbol,sites::DiscreteBase,local_model::StateSpaceModel)
    require_finite_basis(local_model)
    has_fermionic_structure(local_model) && throw(ArgumentError("this lattice helper uses ordinary local tensors; use explicit Fock constructions for fermions"))
    mapcontext(local_model).symmetric || throw(ArgumentError("ordinary lattice helper requires declared symmetry"))
    factors=Tuple(occurrence(local_model;name=Symbol(name,"_",i)) for i in eachindex(sites.sites))
    model=tensor_model(factors...)
    QuantumTheory(name;role=:lattice,geometry=sites,state_model=model,
        data=(sites=sites,site_models=factors,local_model=local_model))
end
function lattice_position(t::QuantumTheory,site)
    t.role===:lattice && hasproperty(t.data,:site_models) || throw(ArgumentError("expected a constructed lattice theory"))
    i=findfirst(x->isequal(x,site),t.data.sites.sites)
    i===nothing && throw(ArgumentError("site is outside this lattice"))
    i
end
site_model(t::QuantumTheory,site)=t.data.site_models[lattice_position(t,site)]
function lattice_operator(t::QuantumTheory,site,matrix;name=:local)
    i=lattice_position(t,site);local_model=t.data.site_models[i]
    x=finite_map(name,local_model,local_model,matrix)
    length(t.data.site_models)==1 ? x : embed(x,t.state_model,i)
end

"""Verified invertible finite change of frame; endpoints are fixed explicit models."""
struct FiberTransport
    source::StateSpaceModel
    target::StateSpaceModel
    forward::QExpr
    inverse::QExpr
    unitary::Bool
end
function FiberTransport(source::StateSpaceModel,target::StateSpaceModel,forward::QExpr,inverse::QExpr;unitary=false)
    require_finite_basis(source);require_finite_basis(target)
    ismorphism(forward) && forward.sig==MorphismSignature(source.object,target.object) || throw(ArgumentError("transport forward endpoints differ"))
    ismorphism(inverse) && inverse.sig==MorphismSignature(target.object,source.object) || throw(ArgumentError("transport inverse endpoints differ"))
    expand(inverse*forward-identityoperator(source);space=source).op===:zero &&
        expand(forward*inverse-identityoperator(target);space=target).op===:zero || throw(ArgumentError("transport maps are not verified inverses"))
    unitary && !all(rational_scalar_zero,finite_matrix(inverse,target,source)-adjoint(finite_matrix(forward,source,target))) && throw(ArgumentError("transport is not verified unitary"))
    FiberTransport(source,target,forward,inverse,unitary)
end
domain(t::FiberTransport)=t.source
codomain(t::FiberTransport)=t.target
function transport(x::QExpr,t::FiberTransport)
    ismorphism(x) || throw(ArgumentError("transport requires typed expressions"))
    x.sig==MorphismSignature(t.source.object,t.source.object) && return t.forward*x*t.inverse
    x.sig==MorphismSignature(tensorunit(mapcontext(t.source)),t.source.object) && return t.forward*x
    throw(ArgumentError("transport needs a source operator or source ket"))
end
function pullback(x::QExpr,t::FiberTransport)
    transport(x,FiberTransport(t.target,t.source,t.inverse,t.forward;unitary=t.unitary))
end
transport_connection(t::FiberTransport,parameter)=t.inverse*differentiate(t.forward,parameter)
function compose(g::FiberTransport,f::FiberTransport)
    f.target==g.source || throw(ArgumentError("transport endpoints do not compose"))
    FiberTransport(f.source,g.target,g.forward*f.forward,f.inverse*g.inverse;unitary=f.unitary && g.unitary)
end
identitymap(m::StateSpaceModel)=identitymap(m.object)
