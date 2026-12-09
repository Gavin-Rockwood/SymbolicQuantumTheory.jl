function boundary(xs)
    t0 = xs isa AbstractSpace ? (xs,) : Tuple(xs)
    t = Tuple(v for x in t0 for v in (x isa TensorSpace ? x.factors : (x,)))
    all(x -> x isa AbstractSpace,t) || throw(ArgumentError("boundaries contain spaces"))
    length(unique(t)) == length(t) || throw(ArgumentError("duplicate space in boundary"))
    Tuple(sort(collect(t); by=x -> repr(spacekey(x))))
end
struct Signature
    left::Tuple
    right::Tuple
    function Signature(left=(),right=())
        new(boundary(left),boundary(right))
    end
end
Base.isequal(a::Signature,b::Signature) = isequal(a.left,b.left) && isequal(a.right,b.right)
Base.:(==)(a::Signature,b::Signature) = isequal(a,b)
Base.hash(a::Signature,h::UInt) = hash((a.left,a.right),h)
