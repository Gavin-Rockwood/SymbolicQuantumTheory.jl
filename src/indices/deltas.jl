function delta(a,b,measure::AbstractMeasure=CountingMeasure(()))
    a isa Index && (measure=a.measure; a=indexvalue(a))
    b isa Index && (b=indexvalue(b))
    if measure isa CountingMeasure
        return KroneckerDelta(a,b,measure)
    elseif measure isa ContinuousMeasure && a isa Real && b isa Real
        # Keep the measure attached but store the scalar difference as the
        # Dirac argument. Coincidence is a formal δ(0), not a scalar value.
        difference=isequal(a,b) ? 0 : a-b
        return DiracDelta(difference;measure)
    end
    formal_delta_pair(measure,a,b)
end
function delta(a::Index,b::Index)
    isequal(a.measure,b.measure) || throw(ArgumentError("indices use different measures"))
    delta(indexvalue(a),indexvalue(b),a.measure)
end
