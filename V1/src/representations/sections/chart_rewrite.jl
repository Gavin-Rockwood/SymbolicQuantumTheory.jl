"""A directed chart representation change. The geometric arrow runs target chart → source chart."""
struct ChartRewrite <: RewriteTransformation
    source::ChartSectionModel
    target::ChartSectionModel
    transition::SmoothTransition
    weight::Real
    conditions::Tuple
    function ChartRewrite(source::ChartSectionModel,target::ChartSectionModel,f::SmoothTransition;
                          metric_witness=nothing)
        source.model==target.model && source.chart==codomain(f) && target.chart==domain(f) ||
            throw(ArgumentError("chart rewrite requires matching carriers of the same physical model and overlap"))
        source.test_domain==target.test_domain ||
            throw(ArgumentError("chart rewrite requires matching local test-domain contracts"))
        metric_witness===nothing || metric_witness isa Symbol ||
            throw(ArgumentError("metric witness must be a named condition"))
        n=length(source.metric)
        g=metric_pullback(f,[source.metric[i][j] for i in 1:n,j in 1:n])
        residual=[smooth_scalar(g[i,j]-target.metric[i][j]) for i in 1:n,j in 1:n]
        any(v->smooth_isconstant(v) && !smooth_iszero(v),residual) &&
            throw(ArgumentError("target metric contradicts coordinate pullback"))
        checked=all(smooth_iszero,residual)
        checked || metric_witness!==nothing ||
            throw(ArgumentError("unresolved metric compatibility needs a named metric witness"))
        metric_conditions=checked ? () : (GeometryCondition(:conditional_chart_metric,
            (source.chart,target.chart,metric_witness)),)
        ratio=smooth_scalar(density_pullback(f,source.density)/target.density)
        w=scalarone(ratio) ? 1 : exactroot(ratio)
        cs=Tuple(unique((geometry_conditions(source)...,geometry_conditions(target)...,
            geometry_conditions(f)...,metric_conditions...)))
        new(source,target,f,w,cs)
    end
    ChartRewrite(source,target,f,w,cs,::Val{:derived})=new(source,target,f,w,cs)
end
domain(f::ChartRewrite)=f.source
codomain(f::ChartRewrite)=f.target
function Base.inv(f::ChartRewrite)
    t=inv(f.transition)
    ChartRewrite(f.target,f.source,t,inv(pullback(t,f.weight)),f.conditions,Val(:derived))
end
geometry_conditions(f::ChartRewrite)=f.conditions
function compose(g::ChartRewrite,f::ChartRewrite)
    f.target==g.source || throw(ArgumentError("chart rewrites have incompatible intermediate carriers"))
    t=compose(f.transition,g.transition)
    w=g.weight*pullback(g.transition,f.weight)
    cs=Tuple(unique((f.conditions...,g.conditions...)))
    ChartRewrite(f.source,g.target,t,w,cs,Val(:derived))
end

struct ChartIntegralSpec
    carrier::ChartSectionModel
    indices::Tuple
end
Base.isequal(a::ChartIntegralSpec,b::ChartIntegralSpec)=a.carrier==b.carrier && isequal(a.indices,b.indices)
Base.:(==)(a::ChartIntegralSpec,b::ChartIntegralSpec)=isequal(a,b)
Base.hash(s::ChartIntegralSpec,h::UInt)=hash((s.carrier,s.indices),h)
qchartintegral(spec,density,body)=throw(ArgumentError("formal chart integral"))

function chart_integral_spec(c)
    indices=map(c.chart.coordinates) do q
        Index(Symbol(string(q)),ContinuousMeasure(c.chart.name))
    end
    ChartIntegralSpec(c,indices)
end
function rebuild_chart_integral(s,density,body)
    body isa Complex && return rebuild_chart_integral(s,density,real(body))+im*rebuild_chart_integral(s,density,imag(body))
    scalarcall(qchartintegral,s,density,body;real=true)
end

"""Formal scalar integral over the whole declared chart patch, with fresh bound coordinates."""
function chart_integral(c::ChartSectionModel,body::Number)
    spec=chart_integral_spec(c)
    env=Dict(zip(c.chart.coordinates,map(indexvalue,spec.indices)))
    rebuild_chart_integral(spec,substitute(c.density,env),substitute(body,env))
end
"""Formal scalar integral constructed from a function of fresh bound coordinates."""
function chart_integral(c::ChartSectionModel,body::Function)
    spec=chart_integral_spec(c)
    q=map(indexvalue,spec.indices)
    value=body(q...)
    value isa Number || throw(ArgumentError("chart integrand must be a scalar"))
    rebuild_chart_integral(spec,substitute(c.density,Dict(zip(c.chart.coordinates,q))),value)
end
function chart_integral_parts(x::Number)
    u=Symbolics.unwrap(x)
    u isa SymbolicUtils.BasicSymbolic && TI.iscall(u) && TI.operation(u)===qchartintegral ||
        throw(ArgumentError("expected one real chart integral"))
    s,d,b=map(SymbolicUtils.unwrap_const,TI.arguments(u))
    (carrier=s.carrier,coordinates=map(indexvalue,s.indices),density=Symbolics.wrap(d),integrand=Symbolics.wrap(b))
end

function replace_chart_integral(s,d,b,replacements)
    old=map(indexvalue,s.indices)
    free=Dict(k=>v for (k,v) in replacements if !any(q->isequal(k,q),old))
    if any(v->any(i->contains_index(v,i),s.indices),values(free))
        fresh=chart_integral_spec(s.carrier)
        rename=Dict(zip(old,map(indexvalue,fresh.indices)))
        d=substitute(Symbolics.wrap(d),rename)
        b=substitute(Symbolics.wrap(b),rename)
        s=fresh
    end
    rebuild_chart_integral(s,substitute(Symbolics.wrap(d),free),substitute(Symbolics.wrap(b),free))
end

function chart_scope(f)
    Dict{Any,Any}(zip(f.source.chart.coordinates,f.transition.images))
end
function chart_scalar_action(f,x::Complex,env)
    complex(chart_scalar_action(f,real(x),env),chart_scalar_action(f,imag(x),env))
end
function chart_scalar_action(f,x,env)
    y=Symbolics.wrap(x)
    haskey(env,y) && return env[y]
    any(q->isequal(q,y),local_coordinates(f.target)) &&
        throw(ArgumentError("free scalar symbol would be captured by the target chart"))
    u=Symbolics.unwrap(y)
    u isa SymbolicUtils.BasicSymbolic && TI.iscall(u) || return y
    op=TI.operation(u)
    op isa Symbolics.Differential && throw(ArgumentError("transport differential actions as local operators"))
    op===qbound && throw(ArgumentError("generic bound accumulations have no chart overlap contract, use chart_integral"))
    if op===qchartintegral
        f isa ChartRewrite || throw(ArgumentError("chart integrals require an explicit measure-aware chart rewrite"))
        spec,d,b=map(SymbolicUtils.unwrap_const,TI.arguments(u))
        old=map(indexvalue,spec.indices)
        # Taking a pullback under a foreign integral does not change its bound
        # coordinates. Its free parameters may still be in the selected chart.
        if spec.carrier!=f.source
            if spec.carrier.chart==f.source.chart
                throw(ArgumentError("chart integral uses a different source measure carrier"))
            end
            scope=Dict{Any,Any}(env)
            for q in old
                delete!(scope,q)
            end
            if any(v->any(i->contains_index(v,i),spec.indices),values(scope))
                fresh=chart_integral_spec(spec.carrier)
                merge!(scope,Dict(zip(old,map(indexvalue,fresh.indices))))
                spec=fresh
            end
            return rebuild_chart_integral(spec,chart_scalar_action(f,d,scope),chart_scalar_action(f,b,scope))
        end
        fresh=chart_integral_spec(f.target)
        q=map(indexvalue,fresh.indices)
        bind=Dict(zip(f.target.chart.coordinates,q))
        images=map(v->substitute(v,bind),f.transition.images)
        jac=substitute(density_pullback(f.transition),bind)
        scope=Dict{Any,Any}(env)
        merge!(scope,Dict(zip(old,images)))
        return rebuild_chart_integral(fresh,jac*chart_scalar_action(f,d,scope),chart_scalar_action(f,b,scope))
    end
    args=map(a->chart_scalar_action(f,SymbolicUtils.unwrap_const(a),env),TI.arguments(u))
    rebuilt=rebuild_custom_scalar(op,args)
    rebuilt===nothing ? Symbolics.wrap(TI.maketerm(typeof(u),op,args,TI.metadata(u))) : rebuilt
end

rewrite_action(f::ChartRewrite,x::Number)=chart_scalar_action(f,x,chart_scope(f))
function rewrite_action(f::ChartRewrite,s::LocalSection)
    s.carrier==f.source || throw(ArgumentError("section is not on the declared source chart carrier"))
    LocalSection(f.target,f.weight*rewrite_action(f,s.expression),
        Tuple(unique((geometry_conditions(s)...,geometry_conditions(f)...))))
end
function rewrite_action(f::ChartRewrite,A::QExpr)
    check_local_endomorphism(A,f.source)
    local_transport(f,A,inverse_jacobian(f.transition))
end
rewrite_action(::ChartRewrite,x)=throw(ArgumentError("unsupported chart rewrite expression $(typeof(x))"))

function local_transport(f,A,ji)
    c=f.target
    A.op===:identity && return identitymap(c.object)
    A.op===:zero && return zeromap(c.object,c.object)
    if A.op===:atom
        d=local_data(A,f.source)
        cs=Tuple(unique((d.local_conditions...,geometry_conditions(f)...)))
        M(v;name=:M)=local_atom(c,name,:multiplier,v;conditions=cs)
        if d.local_kind===:multiplier
            return M(rewrite_action(f,d.local_value);name=A.atom.name)
        end
        j=derivative_slot(f.source,d.local_value)
        D=foldl(+,(M(ji[i,j])*coordinate_derivative(c,i)
            for i in eachindex(local_coordinates(c)) if !scalarzero(ji[i,j]));
            init=zeromap(c.object,c.object))
        weight=local_transport_weight(f)
        return scalarone(weight) ? D : M(weight)*D*M(inv(weight))
    end
    A.op===:scale && return local_central(f.target,local_central(f.source,A.args[1]))*local_transport(f,A.args[2],ji)
    A.op===:add && return foldl(+,(local_transport(f,a,ji) for a in A.args))
    A.op===:mul && return local_transport(f,A.args[1],ji)*local_transport(f,A.args[2],ji)
    A.op===:power && A.args[2] isa Integer && A.args[2]>=0 &&
        return local_transport(f,A.args[1],ji)^A.args[2]
    throw(ArgumentError("unsupported chart operator transformation $(A.op)"))
end
local_transport_weight(f::ChartRewrite)=f.weight
