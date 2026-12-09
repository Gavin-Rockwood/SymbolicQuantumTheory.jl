abstract type NormalizationConvention end
struct UnitNorm <: NormalizationConvention end
struct UnspecifiedNorm <: NormalizationConvention end
struct DeltaNormalized <: NormalizationConvention
    measure::Any
end
