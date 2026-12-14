qbound(index,measure,body)=throw(ArgumentError("formal bound accumulation"))
function rebuild_bound(index::Index,measure::AbstractMeasure,body)
    body isa QExpr && return raw(:bound,(index,measure,body),body.sig)
    body isa Complex && return rebuild_bound(index,measure,real(body))+im*rebuild_bound(index,measure,imag(body))
    scalarcall(qbound,index,measure,body;real=true)
end
function bound_sum(index::Index,body;complete=nothing)
    index.measure isa CountingMeasure || throw(ArgumentError("sum requires counting measure"))
    complete===nothing ? rebuild_bound(index,index.measure,body) : rebuild_resolution(index,index.measure,body,complete)
end
function bound_integral(index::Index,body;complete=nothing)
    index.measure isa ContinuousMeasure || throw(ArgumentError("integral requires continuous measure"))
    complete===nothing ? rebuild_bound(index,index.measure,body) : rebuild_resolution(index,index.measure,body,complete)
end
