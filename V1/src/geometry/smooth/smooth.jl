"""One declared open coordinate patch; the predicate tests concrete coordinate tuples."""
struct ChartDomain{P}
    name::Symbol
    contains::P
end
all_chart_points(::Tuple)=true
const FULL_CHART_DOMAIN=ChartDomain(:all_real_coordinates,all_chart_points)

is_coordinate_symbol(q)=q isa Symbolics.Num && SymbolicUtils.unwrap(q) isa SymbolicUtils.BasicSymbolic &&
    SymbolicUtils.issym(SymbolicUtils.unwrap(q))

"""A coordinate chart on a declared physical base. Reuse the chart to reuse its identity."""
struct SmoothChart{D<:ChartDomain}
    id::UUID
    base::ContinuousBase
    name::Symbol
    coordinates::Tuple
    patch::D
    function SmoothChart(base::ContinuousBase,name::Symbol,coordinates;domain::ChartDomain=FULL_CHART_DOMAIN)
        qs=Tuple(coordinates)
        n=base_dimension(base)
        n!==nothing && length(qs)==n || throw(ArgumentError("chart coordinates must match the declared base dimension"))
        all(is_coordinate_symbol,qs) && allunique(qs) ||
            throw(ArgumentError("chart coordinates must be distinct real symbolic variables"))
        new{typeof(domain)}(uuid4(),base,name,qs,domain)
    end
end
Base.isequal(a::SmoothChart,b::SmoothChart)=a.id==b.id
Base.:(==)(a::SmoothChart,b::SmoothChart)=isequal(a,b)
Base.hash(a::SmoothChart,h::UInt)=hash(a.id,h)
geometry_conditions(c::SmoothChart)=(GeometryCondition(:open_chart_patch,(c.id,c.patch.name)),)

function point_status(c::SmoothChart,point)
    point isa Union{Tuple,AbstractVector} && length(point)==length(c.coordinates) || return :invalid
    p=Tuple(point)
    all(v->v isa Symbolics.Num || (v isa Real && isfinite(v)),p) || return :invalid
    any(v->v isa Symbolics.Num,p) && return :unknown
    status=c.patch.contains(p)
    status isa Bool || throw(ArgumentError("chart domain predicate must return a Bool"))
    status ? :valid : :invalid
end

"""
Conditional evidence that a named pair of formulas gives a smooth inverse on
the declared overlaps. Optional determinant and orientation are assertions
on that same source patch, not global symbolic assumptions.
"""
struct ChartWitness
    label::Symbol
    orientation::Union{Nothing,Int}
    determinant::Union{Nothing,Real}
    function ChartWitness(label::Symbol;orientation=nothing,determinant=nothing)
        (orientation===nothing || orientation===1 || orientation===-1) ||
            throw(ArgumentError("chart orientation must be +1, -1 or unspecified"))
        determinant===nothing || determinant isa Real ||
            throw(ArgumentError("Jacobian determinant evidence must be a real scalar"))
        new(label,orientation,determinant)
    end
end

# Geometry computations may normalize their computed coefficients. Pullback
# itself is simultaneous substitution with only constructor reconstruction.
smooth_scalar(x)=Symbolics.simplify(Symbolics.expand(x))
smooth_derivative(f,q)=Symbolics.expand_derivatives(Symbolics.Differential(q)(f))
chart_substitute(f,qs,images)=substitute(f,Dict(zip(qs,images)))

function check_chart_expression(f,coordinates;message="a chart expression may use only coordinates of its source chart")
    f isa Real && scalar_expression_finite(f) || throw(ArgumentError("a smooth chart formula must be a finite real scalar"))
    f isa Symbolics.Num || return f
    all(v->any(q->isequal(v,SymbolicUtils.unwrap(q)),coordinates),Symbolics.get_variables(f)) ||
        throw(ArgumentError(message))
    f
end

function smooth_det(a)
    n,m=size(a)
    n==m || throw(ArgumentError("determinant requires a square matrix"))
    n==0 && return 1
    n==1 && return a[1,1]
    # Bounded local geometry uses small matrices. Avoid symbolic pivot comparisons.
    remaining_columns=2:n
    sum(((-1)^(i+1)*a[i,1]*smooth_det(a[[j for j in 1:n if j!=i],remaining_columns]) for i in 1:n))
end
function smooth_inverse(a,d=smooth_det(a))
    n=size(a,1)
    [smooth_scalar((-1)^(i+j)*smooth_det(a[[k for k in 1:n if k!=j],[k for k in 1:n if k!=i]])/d) for i in 1:n,j in 1:n]
end
chart_jacobian(images,coords)=[smooth_derivative(f,q) for f in images,q in coords]

smooth_concrete(x) = x isa Symbolics.Num ? Symbolics.value(x) : x
smooth_isconstant(x)=smooth_concrete(x) isa Real && !(smooth_concrete(x) isa SymbolicUtils.BasicSymbolic)
smooth_iszero(x)=isequal(smooth_concrete(x),0) || (smooth_isconstant(x) && iszero(smooth_concrete(x)))

function nonzero_on_open_patch(residual,coords)
    smooth_iszero(residual) && return false
    smooth_isconstant(residual) && return true
    # A nonzero affine residual cannot vanish identically on an open patch.
    slopes=map(q->smooth_scalar(smooth_derivative(residual,q)),coords)
    all(smooth_isconstant,slopes) && any(s->!smooth_iszero(s),slopes)
end
function check_inverse_formula(value,variable,coords)
    residual=smooth_scalar(value-variable)
    if nonzero_on_open_patch(residual,coords)
        throw(ArgumentError("inverse formula contradicts a coordinate round trip on an open patch"))
    end
    smooth_iszero(residual)
end

function ordered_chart_formulas(formulas,coordinates,direction)
    applicable(iterate,formulas) ||
        throw(ArgumentError("$direction chart formulas must be an iterable of expressions or coordinate assignments"))
    entries=Tuple(formulas)
    if any(e->e isa Pair,entries)
        all(e->e isa Pair,entries) ||
            throw(ArgumentError("$direction chart formulas cannot mix coordinate assignments and positional expressions"))
        assignments=Dict{Any,Any}()
        for (coordinate,expr) in entries
            any(q->isequal(q,coordinate),coordinates) ||
                throw(ArgumentError("$direction chart assignment has an unexpected coordinate key: $coordinate"))
            haskey(assignments,coordinate) &&
                throw(ArgumentError("$direction chart assignment repeats coordinate $coordinate"))
            assignments[coordinate]=expr
        end
        all(q->haskey(assignments,q),coordinates) ||
            throw(ArgumentError("$direction chart assignments must cover every coordinate"))
        return map(q->assignments[q],coordinates)
    end
    length(entries)==length(coordinates) ||
        throw(ArgumentError("$direction coordinate transition formula dimensions do not match the charts"))
    entries
end

"""
    SmoothTransition(source, target, images; inverse, witness=nothing)

A local invertible coordinate transition between two charts of the same base.
In `images`, write `target_coordinate => expression_in_source_coordinates`,
and reverse the roles in `inverse`. Each iterable of assignments must
cover its chart's coordinates exactly once, in any order. Positional
expressions in the corresponding chart's declared order also work, but
cannot be mixed with assignments within a list. Scalar pullback reverses
the direction of the chart arrow. A concrete contradiction is rejected
even when explicit conditional evidence is supplied.
"""
struct SmoothTransition
    source::SmoothChart
    target::SmoothChart
    images::Tuple
    inverse_images::Tuple
    determinant::Real
    orientation::Union{Nothing,Int}
    conditions::Tuple
    function SmoothTransition(source::SmoothChart,target::SmoothChart,images;inverse,witness=nothing)
        source.base==target.base || throw(ArgumentError("chart transition requires one physical base"))
        witness===nothing || witness isa ChartWitness || throw(ArgumentError("expected a ChartWitness"))
        x,y=source.coordinates,target.coordinates
        forward=ordered_chart_formulas(images,y,"forward")
        back=ordered_chart_formulas(inverse,x,"inverse")
        foreach(f->check_chart_expression(f,x),forward)
        foreach(f->check_chart_expression(f,y),back)
        exact_forward=map((f,q)->check_inverse_formula(chart_substitute(f,y,forward),q,x),back,x)
        exact_back=map((f,q)->check_inverse_formula(chart_substitute(f,x,back),q,y),forward,y)
        raw_determinant=smooth_det(chart_jacobian(forward,x))
        derived=smooth_scalar(raw_determinant)
        smooth_iszero(derived) && throw(ArgumentError("coordinate transition has a singular Jacobian"))
        determinant=derived
        orientation=witness===nothing ? nothing : witness.orientation
        assumptions=GeometryCondition[]
        full=source.patch===FULL_CHART_DOMAIN && target.patch===FULL_CHART_DOMAIN
        ident=source==target && isequal(x,forward) && isequal(y,back)
        if !(all(exact_forward) && all(exact_back) && (full || ident) &&
             smooth_isconstant(derived))
            witness!==nothing ||
                throw(ArgumentError("unresolved inverse, patch correspondence or Jacobian requires explicit chart evidence"))
            push!(assumptions,GeometryCondition(:conditional_chart_inverse,(source.id,target.id,witness.label)))
        end
        if witness!==nothing && witness.determinant!==nothing
            candidate=check_chart_expression(witness.determinant,x)
            smooth_iszero(candidate) && throw(ArgumentError("coordinate transition determinant must not vanish"))
            residual=smooth_scalar(derived-candidate)
            nonzero_on_open_patch(residual,x) &&
                throw(ArgumentError("Jacobian determinant evidence contradicts the derived determinant"))
            # Factoring out the proposed nonzero determinant can expose
            # symbolic identities that the expanded difference hides.
            checked=smooth_iszero(residual) ||
                smooth_iszero(Symbolics.simplify(Symbolics.simplify_fractions((raw_determinant-candidate)/candidate)))
            !checked &&
                push!(assumptions,GeometryCondition(:conditional_chart_determinant,(source.id,target.id,witness.label,candidate)))
            determinant=candidate
        end
        smooth_iszero(determinant) && throw(ArgumentError("coordinate transition determinant must not vanish"))
        if smooth_isconstant(determinant)
            d=smooth_concrete(determinant)
            isfinite(d) || throw(ArgumentError("Jacobian determinant must be finite"))
            derived_orientation=sign(d)>0 ? 1 : -1
            orientation===nothing || orientation==derived_orientation ||
                throw(ArgumentError("chart orientation contradicts the determinant"))
            orientation=derived_orientation
        elseif orientation!==nothing
            push!(assumptions,GeometryCondition(:conditional_chart_orientation,
                (source.id,target.id,witness.label,orientation)))
        end
        new(source,target,forward,back,determinant,orientation,
            Tuple(unique((geometry_conditions(source)...,geometry_conditions(target)...,assumptions...))))
    end
    # Internal constructor for inverse and composition of existing certified arrows.
    SmoothTransition(s,t,f,b,d,o,cs,::Val{:derived})=new(s,t,f,b,d,o,cs)
end

domain(f::SmoothTransition)=f.source
codomain(f::SmoothTransition)=f.target
geometry_conditions(f::SmoothTransition)=f.conditions
pullback(f::SmoothTransition,x::Number)=chart_substitute(x,f.target.coordinates,f.images)
jacobian(f::SmoothTransition)=chart_jacobian(f.images,f.source.coordinates)
inverse_jacobian(f::SmoothTransition)=smooth_inverse(jacobian(f),f.determinant)
Base.adjoint(::SmoothTransition)=throw(ArgumentError("chart pullback is contravariant, not a Hilbert adjoint"))

function Base.inv(f::SmoothTransition)
    d=smooth_scalar(1/chart_substitute(f.determinant,f.source.coordinates,f.inverse_images))
    SmoothTransition(f.target,f.source,f.inverse_images,f.images,d,f.orientation,f.conditions,Val(:derived))
end
function compose(g::SmoothTransition,f::SmoothTransition)
    codomain(f)==domain(g) || throw(ArgumentError("chart transition overlaps do not match"))
    forward=map(x->pullback(f,x),g.images)
    backward=map(x->chart_substitute(x,g.target.coordinates,g.inverse_images),f.inverse_images)
    d=smooth_scalar(f.determinant*pullback(f,g.determinant))
    o=f.orientation===nothing || g.orientation===nothing ? nothing : f.orientation*g.orientation
    SmoothTransition(f.source,g.target,forward,backward,d,o,
        Tuple(unique((f.conditions...,g.conditions...))),Val(:derived))
end
identitymap(c::SmoothChart)=SmoothTransition(c,c,c.coordinates;inverse=c.coordinates)

function chart_numeric(f,coords,point)
    v=Symbolics.substitute(f,Dict(zip(coords,point));fold=Val(true))
    n=smooth_concrete(v)
    n isa Real && isfinite(n) || throw(ArgumentError("chart formula cannot be evaluated at this point"))
    n
end
function apply_map(f::SmoothTransition,point)
    point_status(f.source,point)===:valid || throw(ArgumentError("point is not in the source chart overlap"))
    p=Tuple(point)
    dst=map(x->chart_numeric(x,f.source.coordinates,p),f.images)
    point_status(f.target,dst)===:valid || throw(ArgumentError("transition image is not in the target chart overlap"))
    d=chart_numeric(f.determinant,f.source.coordinates,p)
    !iszero(d) || throw(ArgumentError("Jacobian vanishes at the supplied point"))
    f.orientation===nothing || sign(d)==f.orientation || throw(ArgumentError("chart orientation fails at the supplied point"))
    dst
end

"""Pull back the components of a covariant metric in the target chart."""
function metric_pullback(f::SmoothTransition,g::AbstractMatrix)
    j=jacobian(f)
    size(g)==size(j) || throw(ArgumentError("metric dimensions do not match the target chart"))
    smooth_scalar.(transpose(j)*map(x->pullback(f,x),g)*j)
end
"""Pull back a coordinate density using the absolute Jacobian determinant."""
function density_pullback(f::SmoothTransition,rho::Real=1)
    w=f.orientation===nothing ? abs(f.determinant) : f.orientation*f.determinant
    pullback(f,rho)*w
end

