struct FiberSpace <: AbstractSpace
    bundle::Bundle
    site::Any
end
function fiber(b::Bundle, site=nothing)
    check_point(b.base,site)
    FiberSpace(b, site)
end

geometry_conditions(h::FiberSpace) = (geometry_conditions(h.bundle)..., (point_status(h.bundle.base,h.site)===:unknown ? (GeometryCondition(:point_membership,(h.bundle.base,h.site)),) : ())...)
