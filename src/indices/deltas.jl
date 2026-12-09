qdelta(m,a,b)=throw(ArgumentError("formal delta"))
function delta(a,b,measure::AbstractMeasure=CountingMeasure(()))
    a isa Index && (measure=a.measure; a=indexvalue(a))
    b isa Index && (b=indexvalue(b))
    if measure isa CountingMeasure
        isequal(a,b) && return 1
        concrete(v)=v isa Number && !(v isa Symbolics.Num)
        concrete(a) && concrete(b) && return 0
    end
    scalarcall(qdelta,measure,a,b;real=true)
end
function delta(a::Index,b::Index)
    isequal(a.measure,b.measure) || throw(ArgumentError("indices use different measures"))
    delta(indexvalue(a),indexvalue(b),a.measure)
end
