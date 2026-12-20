function finite_hilbert_model(name::Symbol,n::Integer;context=MapContext(name;linear=true,dagger=true,monoidal=true,symmetric=true))
    n>0 && !(n isa Bool) || throw(ArgumentError("finite model dimension must be positive"))
    context.linear && context.dagger || throw(ArgumentError("finite Hilbert models require linear and dagger capabilities"))
    StateSpaceModel(MapObject(context,name),name,:finite_hilbert,nothing,
        AnalyticStructure(:finite,:standard,nothing,:finite_complete,:all),Int(n),(),(orthonormal=true,))
end
function tensor_unit_model(ctx::MapContext)
    ctx.linear && ctx.dagger || throw(ArgumentError("Hilbert tensor unit requires linear and dagger capabilities"))
    StateSpaceModel(tensorunit(ctx),:𝟙,:tensor_unit,nothing,
        AnalyticStructure(:finite,:standard,nothing,:finite_complete,:all),1,(),(orthonormal=true,))
end
