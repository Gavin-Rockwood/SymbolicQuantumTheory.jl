struct AffineChart
    ring::PolynomialRing
end
Base.:(==)(a::AffineChart,b::AffineChart)=a.ring==b.ring
struct CoordinateMap
    source::AffineChart
    target::AffineChart
    pullback::RingMap
    function CoordinateMap(source::AffineChart,target::AffineChart,pullback::RingMap)
        pullback.source==target.ring && pullback.target==source.ring || throw(ArgumentError("coordinate pullback must reverse the chart arrow"))
        new(source,target,pullback)
    end
end
CoordinateMap(source::AffineChart,target::AffineChart;images)=CoordinateMap(source,target,RingMap(target.ring,source.ring,images))
domain(f::CoordinateMap)=f.source
codomain(f::CoordinateMap)=f.target
pullback(f::CoordinateMap,x::PolynomialElement)=apply_map(f.pullback,x)
function compose(g::CoordinateMap,f::CoordinateMap)
    f.target==g.source || throw(ArgumentError("coordinate-map intermediate charts differ"))
    CoordinateMap(f.source,g.target,compose(f.pullback,g.pullback))
end
identitymap(c::AffineChart)=CoordinateMap(c,c,identitymap(c.ring))
Base.adjoint(::CoordinateMap)=throw(ArgumentError("coordinate pullback is contravariant, not a Hilbert adjoint"))
