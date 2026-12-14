# A support occurrence in the compatibility context is intentionally distinct
# from the abstract model. There is no implicit cross-context morphism.
function support_model(h::Union{HilbertSpace,ContinuousSpace})
    m=space_model(h)
    o=MapObject(ordinary_tensor_context(),(:support,spacekey(h),m.object.key),h.name,nothing)
    StateSpaceModel(o,h.name,:support,m.geometry,m.analytic,m.dimension,
        (m.conditions...,GeometryCondition(:ordinary_tensor_adapter,())),(parent=m,))
end
support_model(h::TensorSpace)=isempty(h.factors) ? tensor_unit_model(ordinary_tensor_context()) : tensor_model(map(support_model,h.factors)...)
space_model(h::TensorSpace)=support_model(h)
space_model(h::SectorSpace)=sector_model(support_model(h.parent),h.label)
support_model(h::SectorSpace)=space_model(h)
function support_model(h::AbstractSpace)
    o=MapObject(ordinary_tensor_context(),(:support,spacekey(h)),Symbol(nameof(typeof(h))),nothing)
    StateSpaceModel(o,o.name,:legacy_support,nothing,
        AnalyticStructure(:unspecified,:declared,nothing,:declared,:unspecified),state_dimension(h),
        (GeometryCondition(:ordinary_tensor_adapter,()),GeometryCondition(:legacy_hilbert_assumption,())),(legacy_space=h,))
end
geometry_conditions(h::TensorSpace)=geometry_conditions(space_model(h))
geometry_conditions(h::SectorSpace)=geometry_conditions(space_model(h))
