const FORMAL_DIFFERENTIAL_CONTEXT=MapContext(:coordinate_differential_actions;linear=true)

# Coordinate order is presentation data for returning generators or arranging a
# Jacobian, not part of the algebra's identity. Individual derivatives store
# the differentiated symbol rather than a slot in a caller's tuple.
struct FormalCoordinateKey
    coordinates::Tuple
end
Base.isequal(a::FormalCoordinateKey,b::FormalCoordinateKey)=
    length(a.coordinates)==length(b.coordinates) &&
        all(q->any(p->isequal(p,q),b.coordinates),a.coordinates)
Base.:(==)(a::FormalCoordinateKey,b::FormalCoordinateKey)=isequal(a,b)
Base.hash(k::FormalCoordinateKey,h::UInt)=hash((:coordinate_differential,sort!([hash(q) for q in k.coordinates])),h)

struct FormalCoordinates
    coordinates::Tuple
    object::MapObject
    function FormalCoordinates(coordinates::Tuple)
        !isempty(coordinates) && all(is_coordinate_symbol,coordinates) && allunique(coordinates) ||
            throw(ArgumentError("coordinates must be distinct real symbolic variables"))
        new(coordinates,MapObject(FORMAL_DIFFERENTIAL_CONTEXT,
            FormalCoordinateKey(coordinates),:coordinates,nothing))
    end
end
Base.isequal(a::FormalCoordinates,b::FormalCoordinates)=a.object==b.object
Base.:(==)(a::FormalCoordinates,b::FormalCoordinates)=isequal(a,b)
Base.hash(c::FormalCoordinates,h::UInt)=hash(c.object,h)
local_coordinates(c::FormalCoordinates)=c.coordinates

function formal_differential_text(atom,leaf,latex)
    d=atom.data
    hasproperty(d,:local_carrier) && d.local_carrier isa FormalCoordinates || return nothing
    value=leaf(d.local_value)
    d.local_kind===:derivative &&
        return latex ? "\\partial_{"*value*"}" : "∂_"*value
    d.local_kind===:multiplier || return nothing
    label=leaf(atom.name)
    latex ? label*"\\!\\left["*value*"\\right]" : label*"["*value*"]"
end

"""Formal local scalar realization of one physical configuration section model."""
struct ChartSectionModel
    model::StateSpaceModel
    chart::SmoothChart
    object::MapObject
    metric::Tuple
    density::Any
    measure_mode::Symbol
    test_domain::Symbol
    conditions::Tuple
end
Base.isequal(a::ChartSectionModel,b::ChartSectionModel)=a.object==b.object
Base.:(==)(a::ChartSectionModel,b::ChartSectionModel)=isequal(a,b)
Base.hash(c::ChartSectionModel,h::UInt)=hash(c.object,h)
geometry_conditions(c::ChartSectionModel)=c.conditions
local_coordinates(c::ChartSectionModel)=c.chart.coordinates
Base.show(io::IO,c::ChartSectionModel)=print(io,c.chart.name," sections (",c.measure_mode,")")

"""One physical configuration space, without a preferred chart or oscillator."""
function configuration_model(base::ContinuousBase;name=base.name)
    base.dimension!==nothing || throw(ArgumentError("configuration geometry requires a declared dimension"))
    bundle=Bundle(name,base;fiber_model=FiberModel(1;pairing=:standard),
        role=:wavefunction,triviality=:trivial)
    section_model(bundle;regularity=:smooth)
end

function chart_sections(model::StateSpaceModel,chart::SmoothChart;metric,density,
                        measure_mode=:weighted,positive=false,metric_positive=false,
                        test_domain=:smooth_local)
    b=model.geometry
    b!==nothing && b.base==chart.base && b.triviality===:trivial &&
        b.dimension==1 && b.fiber_model.scalar===:complex && b.fiber_model.pairing===:standard &&
        model.construction in (:sections,:hilbert_sections,:configuration_line) ||
        throw(ArgumentError("chart sections require a compatible trivial standard-paired complex line model"))
    n=length(chart.coordinates)
    metric isa AbstractMatrix && size(metric)==(n,n) ||
        throw(ArgumentError("metric dimensions must match chart dimension"))
    g=Tuple(Tuple(metric[i,j] for j in 1:n) for i in 1:n)
    all(x->x isa Real,(v for row in g for v in row)) &&
        all(isequal(g[i][j],g[j][i]) for i in 1:n for j in 1:n) ||
        throw(ArgumentError("chart metric must be a real symmetric matrix"))
    all(v->scalar_expression_finite(v),(v for row in g for v in row)) ||
        throw(ArgumentError("chart metric must be finite"))
    metric_numeric=all(smooth_isconstant,(v for row in g for v in row))
    if metric_numeric
        LinearAlgebra.isposdef(LinearAlgebra.Symmetric([float(smooth_concrete(g[i][j])) for i in 1:n,j in 1:n])) ||
            throw(ArgumentError("chart metric must be positive definite"))
    else
        metric_positive || throw(ArgumentError("symbolic metric needs an explicit positivity condition on the chart"))
        smooth_iszero(smooth_scalar(smooth_det([g[i][j] for i in 1:n,j in 1:n]))) &&
            throw(ArgumentError("chart metric is singular"))
    end
    measure_mode in (:weighted,:flat) || throw(ArgumentError("measure mode must be :weighted or :flat"))
    test_domain in (:smooth_local,:compact_support_inside_patch) ||
        throw(ArgumentError("local differential domain must be :smooth_local or :compact_support_inside_patch"))
    density isa Real || throw(ArgumentError("measure density must be real"))
    d=SymbolicUtils.unwrap(density)
    concrete=!(d isa SymbolicUtils.BasicSymbolic) || SymbolicUtils.isconst(d)
    if concrete
        value=SymbolicUtils.unwrap_const(d)
        value isa Real && isfinite(value) && value>0 || throw(ArgumentError("density must be positive and finite"))
    else
        positive || throw(ArgumentError("symbolic density requires an explicit positivity condition on the chart"))
    end
    measure_mode===:flat && !scalarone(density) && throw(ArgumentError("flat coordinate measure requires unit density"))
    p=(measure_mode,positive,metric_positive,test_domain)
    key=(:chart_sections,model.object.key,chart,g,density,p)
    o=MapObject(model.object.context,key,chart.name,nothing)
    conditions=(geometry_conditions(model)...,geometry_conditions(chart)...,
        GeometryCondition(:local_differential_domain_declared,(chart,test_domain)),
        (metric_numeric ? () : (GeometryCondition(:positive_chart_metric_declared,(chart,g)),))...,
        (concrete ? () : (GeometryCondition(:positive_chart_density_declared,(chart,density)),))...)
    ChartSectionModel(model,chart,o,g,density,measure_mode,test_domain,conditions)
end

"""A smooth local expression, not a pointwise representative of arbitrary L² classes."""
struct LocalSection
    carrier::ChartSectionModel
    expression::Number
    conditions::Tuple
end
LocalSection(c::ChartSectionModel,f::Number)=LocalSection(c,f,geometry_conditions(c))
section(c::ChartSectionModel,f::Number)=LocalSection(c,f)
geometry_conditions(s::LocalSection)=s.conditions
Base.show(io::IO,s::LocalSection)=print(io,s.expression," on ",s.carrier)
function point_value(s::LocalSection,q)
    point_status(s.carrier.chart,q)===:valid || throw(ArgumentError("point is outside or unresolved on chart"))
    d=Dict(zip(s.carrier.chart.coordinates,q))
    f=s.expression
    at(v)=Symbolics.value(Symbolics.substitute(v,d;fold=Val(true)))
    f isa Complex ? complex(at(real(f)),at(imag(f))) : at(f)
end

const LocalDifferentialCarrier=Union{FormalCoordinates,ChartSectionModel}

function local_atom(c::LocalDifferentialCarrier,name,kind,data;conditions=geometry_conditions(c))
    key=(:local_section_operator,c.object.key,kind,data)
    raw(:atom,(),MorphismSignature(c.object,c.object);atom=QAtomic(:morphism,key,name,
        (selfadjoint=false,local_carrier=c,local_kind=kind,local_value=data,local_conditions=conditions)))
end
function multiplication_operator(c::LocalDifferentialCarrier,f::Number;name=:M)
    local_atom(c,name,:multiplier,f)
end
function coordinate_derivative(c::LocalDifferentialCarrier,i::Integer)
    !(i isa Bool) && 1<=i<=length(local_coordinates(c)) ||
        throw(ArgumentError("derivative coordinate is outside the chart"))
    v=c isa FormalCoordinates ? c.coordinates[i] : Int(i)
    name=c isa FormalCoordinates ? Symbol("∂",string(v)) : Symbol("∂",i)
    local_atom(c,name,:derivative,v)
end
coordinate_position(c::ChartSectionModel,i::Integer)=
    multiplication_operator(c,c.chart.coordinates[coordinate_index(c,i)];name=Symbol(:x,i))
function coordinate_index(c,i)
    !(i isa Bool) && 1<=i<=length(c.chart.coordinates) ||
        throw(ArgumentError("coordinate is outside the chart"))
    Int(i)
end

"""The ordered partial derivatives for a tuple of real symbolic coordinates."""
function differential_operators(coordinates::Tuple)
    c=FormalCoordinates(coordinates)
    ntuple(i->coordinate_derivative(c,i),length(coordinates))
end

"""Multiplication by a scalar expression on the given coordinate variables."""
multiplication_operator(coordinates::Tuple,f::Number;name=:M)=
    multiplication_operator(FormalCoordinates(coordinates),f;name)

"""Cartesian momentum action on a flat-measure chart with declared identity metric."""
function cartesian_momentum(c::ChartSectionModel,i::Integer;hbar)
    quantum_positive(hbar,"hbar")
    all(isequal(c.metric[i][j],i==j ? 1 : 0) for i in eachindex(c.metric) for j in eachindex(c.metric)) &&
        scalarone(c.density) || throw(ArgumentError("Cartesian momentum requires identity metric and unit density"))
    -im*hbar*coordinate_derivative(c,i)
end

function check_local_endomorphism(A,c)
    A isa QExpr && ismorphism(A) && domain(A)==c.object && codomain(A)==c.object ||
        throw(ArgumentError("local action needs an endomorphism on the declared coordinate or chart carrier"))
end
function local_data(A,c)
    A.atom!==nothing && hasproperty(A.atom.data,:local_carrier) && A.atom.data.local_carrier==c ||
        throw(ArgumentError("no local differential realization for $(A.op)"))
    A.atom.data
end
function chart_scalar_depends(x,qs)
    x isa Complex && return chart_scalar_depends(real(x),qs) || chart_scalar_depends(imag(x),qs)
    any(q->isequal(q,Symbolics.wrap(x)),qs) && return true
    u=Symbolics.unwrap(x)
    u isa SymbolicUtils.BasicSymbolic && TI.iscall(u) || return false
    any(a->chart_scalar_depends(SymbolicUtils.unwrap_const(a),qs),TI.arguments(u))
end
function local_central(c,k)
    chart_scalar_depends(k,local_coordinates(c)) &&
        throw(ArgumentError("coordinate-dependent coefficients must be local multiplication operators"))
    k
end
function local_derivative(f::Complex,q)
    complex(local_derivative(real(f),q),local_derivative(imag(f),q))
end
function local_derivative(f::Number,q)
    result=Symbolics.expand_derivatives(Symbolics.Differential(q)(f))
    chart_scalar_has_operator(result,op->op isa Symbolics.Differential || op===qchartintegral || op===qbound) &&
        throw(ArgumentError("unsupported derivative or binder in local differential action"))
    result
end
function chart_scalar_has_operator(x,pred)
    x isa Complex && return chart_scalar_has_operator(real(x),pred) || chart_scalar_has_operator(imag(x),pred)
    u=Symbolics.unwrap(x)
    u isa SymbolicUtils.BasicSymbolic && TI.iscall(u) || return false
    pred(TI.operation(u)) || any(a->chart_scalar_has_operator(SymbolicUtils.unwrap_const(a),pred),TI.arguments(u))
end
function local_apply(A,c,f)
    A.op===:identity && return f
    A.op===:zero && return 0
    if A.op===:atom
        d=local_data(A,c)
        return d.local_kind===:multiplier ? d.local_value*f :
            local_derivative(f,derivative_coordinate(c,d.local_value))
    end
    A.op===:scale && return local_central(c,A.args[1])*local_apply(A.args[2],c,f)
    A.op===:add && return sum(local_apply(a,c,f) for a in A.args)
    A.op===:mul && return local_apply(A.args[1],c,local_apply(A.args[2],c,f))
    if A.op===:power
        body,n=A.args
        n isa Integer && n>=0 || throw(ArgumentError("local differential powers require nonnegative integers"))
        for i in 1:n
            f=local_apply(body,c,f)
        end
        return f
    end
    throw(ArgumentError("unsupported local differential operation $(A.op)"))
end
derivative_coordinate(c::ChartSectionModel,i)=local_coordinates(c)[i]
derivative_coordinate(::FormalCoordinates,q)=q
derivative_slot(::ChartSectionModel,i)=i
derivative_slot(c::FormalCoordinates,q)=findfirst(v->isequal(v,q),c.coordinates)

"""Act with a formal coordinate differential operator on a scalar expression."""
function apply_map(A::QExpr,f::Number)
    ismorphism(A) && domain(A).context==FORMAL_DIFFERENTIAL_CONTEXT &&
        domain(A).key isa FormalCoordinateKey ||
        throw(ArgumentError("scalar application requires a formal coordinate differential operator"))
    c=FormalCoordinates(domain(A).key.coordinates)
    check_local_endomorphism(A,c)
    local_apply(A,c,f)
end
function apply_map(A::QExpr,s::LocalSection)
    c=s.carrier
    check_local_endomorphism(A,c)
    LocalSection(c,local_apply(A,c,s.expression),
        Tuple(unique((geometry_conditions(s)...,geometry_conditions(A)...))))
end

function collect_local_conditions!(conditions,A)
    A.atom!==nothing && hasproperty(A.atom.data,:local_conditions) &&
        append!(conditions,A.atom.data.local_conditions)
    for a in A.args
        a isa QExpr && collect_local_conditions!(conditions,a)
    end
    conditions
end

"""Weighted coordinate Laplace operator from the metric and declared volume density."""
function laplace_beltrami(c::ChartSectionModel)
    c.measure_mode===:weighted ||
        throw(ArgumentError("transport the weighted Laplace–Beltrami operator to a flat chart carrier explicitly"))
    n=length(c.chart.coordinates)
    g=[c.metric[i][j] for i in 1:n,j in 1:n]
    smooth_iszero(smooth_scalar(c.density^2-smooth_det(g))) ||
        throw(ArgumentError("Laplace–Beltrami requires the positive metric volume density"))
    # Explicit symbolic inversion, not a generic QExpr inverse.
    gi=chart_inverse_matrix(g)
    w=c.density
    D=map(i->coordinate_derivative(c,i),1:n)
    M(v)=multiplication_operator(c,v)
    M(inv(w))*foldl(+,(D[i]*M(w*gi[i,j])*D[j] for i in 1:n for j in 1:n if !scalarzero(gi[i,j]));
                    init=zeromap(c.object,c.object))
end
function chart_inverse_matrix(g)
    n=size(g,1)
    if all(i==j || scalarzero(g[i,j]) for i in 1:n,j in 1:n)
        any(i->scalarzero(g[i,i]),1:n) && throw(ArgumentError("metric is singular"))
        return [i==j ? inv(g[i,j]) : 0 for i in 1:n,j in 1:n]
    end
    detg=smooth_scalar(smooth_det(g))
    scalarzero(detg) && throw(ArgumentError("metric is singular"))
    smooth_inverse(g,detg)
end
