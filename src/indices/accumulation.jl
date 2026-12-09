qbound(index,measure,body)=throw(ArgumentError("formal bound accumulation"))
function rebuild_bound(index::Index,measure::AbstractMeasure,body)
    body isa QExpr && return raw(:bound,(index,measure,body),body.sig)
    body isa Complex && return rebuild_bound(index,measure,real(body))+im*rebuild_bound(index,measure,imag(body))
    scalarcall(qbound,index,measure,body;real=true)
end
bound_sum(index::Index,body) = index.measure isa CountingMeasure ? rebuild_bound(index,index.measure,body) : throw(ArgumentError("sum requires counting measure"))
bound_integral(index::Index,body) = index.measure isa ContinuousMeasure ? rebuild_bound(index,index.measure,body) : throw(ArgumentError("integral requires continuous measure"))
