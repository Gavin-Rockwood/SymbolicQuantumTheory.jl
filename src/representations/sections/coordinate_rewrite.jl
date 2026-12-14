"""
    CoordinateRewrite(rules; coordinates=nothing, original_coordinates=nothing, parameters=(), inverse=nothing, witness=nothing)

Generate scalar and ordered differential-operator substitutions from
assignments such as `(x => 2u, y => v)`. The left sides are the original
coordinates. Supply `coordinates` for the new coordinate order, or omit
it when the right sides contain exactly one new coordinate per original
coordinate, excluding declared `parameters`.

The Jacobian is arranged with original coordinates as rows and new
coordinates as columns. Pass `original_coordinates` to set row order independently
of rule order, for example when supplying a metric. Forward substitution only assumes
that it is nonsingular locally; an explicit inverse formula is needed
only for `inv`. No section model, measure, metric, or adjoint is inferred.
"""
struct CoordinateRewrite <: RewriteTransformation
    source::FormalCoordinates
    target::FormalCoordinates
    images::Tuple
    inverse_images::Union{Nothing,Tuple}
    determinant::Real
    orientation::Union{Nothing,Int}
    conditions::Tuple
    function CoordinateRewrite(rules;coordinates=nothing,original_coordinates=nothing,
                               parameters=(),inverse=nothing,witness=nothing)
        applicable(iterate,rules) || throw(ArgumentError("expected an iterable of coordinate assignments"))
        entries=Tuple(rules)
        !isempty(entries) && all(e->e isa Pair,entries) ||
            throw(ArgumentError("coordinate rules must be assignments original_coordinate => new_expression"))
        witness===nothing || witness isa ChartWitness ||
            throw(ArgumentError("expected a ChartWitness"))
        source=FormalCoordinates(original_coordinates===nothing ? map(first,entries) : Tuple(original_coordinates))
        images=ordered_chart_formulas(entries,source.coordinates,"forward")
        params=Tuple(parameters)
        all(is_coordinate_symbol,params) && allunique(params) ||
            throw(ArgumentError("parameters must be distinct real symbolic variables"))
        if coordinates===nothing
            found=Any[]
            for image in images
                image isa Real && scalar_expression_finite(image) ||
                    throw(ArgumentError("coordinate formulas must be finite real scalars"))
                for v in (image isa Symbolics.Num ? Symbolics.get_variables(image) : ())
                    q=Symbolics.wrap(v)
                    any(p->isequal(p,q),params) && continue
                    any(p->isequal(p,q),found) || push!(found,q)
                end
            end
            length(found)==length(source.coordinates) ||
                throw(ArgumentError("ambiguous new coordinates: supply coordinates and declare any parameters"))
            coordinates=Tuple(found)
        end
        target=FormalCoordinates(Tuple(coordinates))
        x,q=source.coordinates,target.coordinates
        length(x)==length(q) || throw(ArgumentError("coordinate rewrite must preserve dimension"))
        any(p->any(v->isequal(p,v),(x...,q...)),params) &&
            throw(ArgumentError("parameters cannot also be coordinates"))
        foreach(f->check_chart_expression(f,(q...,params...);
            message="coordinate formula contains an undeclared variable, supply coordinates or parameters"),images)
        cs=GeometryCondition[]
        rawdet=smooth_det(chart_jacobian(images,q))
        derived=smooth_scalar(rawdet)
        smooth_iszero(derived) && throw(ArgumentError("coordinate rewrite has a singular Jacobian"))
        d=derived
        scope=(x,q)
        orientation=witness===nothing ? nothing : witness.orientation
        if witness!==nothing && witness.determinant!==nothing
            d=check_chart_expression(witness.determinant,(q...,params...))
            smooth_iszero(d) && throw(ArgumentError("coordinate Jacobian determinant must not vanish"))
            residual=smooth_scalar(derived-d)
            nonzero_on_open_patch(residual,q) &&
                throw(ArgumentError("Jacobian determinant evidence contradicts the derived determinant"))
            checked=smooth_iszero(residual) ||
                smooth_iszero(Symbolics.simplify(Symbolics.simplify_fractions((rawdet-d)/d)))
            checked || push!(cs,GeometryCondition(:conditional_chart_determinant,(scope,witness.label,d)))
        end
        if smooth_isconstant(d)
            v=smooth_concrete(d)
            isfinite(v) && !iszero(v) || throw(ArgumentError("coordinate Jacobian determinant must be finite and nonzero"))
            sign_d=v>0 ? 1 : -1
            orientation===nothing || orientation==sign_d ||
                throw(ArgumentError("coordinate orientation contradicts the determinant"))
            orientation=sign_d
        else
            push!(cs,GeometryCondition(:nonzero_coordinate_jacobian,(scope,d)))
            orientation===nothing ||
                push!(cs,GeometryCondition(:conditional_chart_orientation,(scope,witness.label,orientation)))
        end
        back=nothing
        if inverse!==nothing
            back=ordered_chart_formulas(inverse,q,"inverse")
            foreach(f->check_chart_expression(f,(x...,params...);
                message="inverse formula contains an undeclared coordinate or parameter"),back)
            forward_check=map((f,v)->check_inverse_formula(chart_substitute(f,q,back),v,x),images,x)
            backward_check=map((f,v)->check_inverse_formula(chart_substitute(f,x,images),v,q),back,q)
            if !(all(forward_check) && all(backward_check))
                witness===nothing &&
                    throw(ArgumentError("unresolved inverse formulas require an explicit chart witness"))
                push!(cs,GeometryCondition(:conditional_chart_inverse,(scope,witness.label)))
            end
        end
        new(source,target,images,back,d,orientation,Tuple(cs))
    end
    CoordinateRewrite(x,q,f,b,d,o,cs,::Val{:derived})=new(x,q,f,b,d,o,cs)
end

domain(f::CoordinateRewrite)=f.source.object
codomain(f::CoordinateRewrite)=f.target.object
geometry_conditions(f::CoordinateRewrite)=f.conditions
chart_scope(f::CoordinateRewrite)=Dict{Any,Any}(zip(f.source.coordinates,f.images))
local_transport_weight(::CoordinateRewrite)=1

rewrite_action(f::CoordinateRewrite,x::Number)=chart_scalar_action(f,x,chart_scope(f))
function rewrite_action(f::CoordinateRewrite,A::QExpr)
    check_local_endomorphism(A,f.source)
    local_transport(f,A,inverse_jacobian(f))
end
pullback(f::CoordinateRewrite,x::Number)=rewrite_action(f,x)
jacobian(f::CoordinateRewrite)=chart_jacobian(f.images,f.target.coordinates)
inverse_jacobian(f::CoordinateRewrite)=smooth_inverse(jacobian(f),f.determinant)

function Base.inv(f::CoordinateRewrite)
    f.inverse_images===nothing &&
        throw(ArgumentError("no inverse coordinate rules were supplied"))
    d=smooth_scalar(inv(chart_substitute(f.determinant,f.target.coordinates,f.inverse_images)))
    CoordinateRewrite(f.target,f.source,f.inverse_images,f.images,d,f.orientation,f.conditions,Val(:derived))
end

function metric_pullback(f::CoordinateRewrite,g::AbstractMatrix)
    j=jacobian(f)
    size(g)==size(j) || throw(ArgumentError("metric dimensions do not match the coordinate rules"))
    smooth_scalar.(transpose(j)*map(v->pullback(f,v),g)*j)
end

function density_pullback(f::CoordinateRewrite,rho::Real=1)
    w=f.orientation===nothing ? abs(f.determinant) : f.orientation*f.determinant
    pullback(f,rho)*w
end
