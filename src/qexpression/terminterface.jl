# Every reconstruction revalidates through these public operations.
function rebuild(op,args)
    op===:tensor && return foldl(tensor,args)
    op===:mul && (length(args)==2 || throw(ArgumentError("quantum product must be binary")); return args[1]*args[2])
    op===:add && return foldl(+,args)
    op===:scale && return args[1]*args[2]
    op===:adjoint && return adjoint(only(args))
    op===:power && return args[1]^args[2]
    op===:exp && return exp(only(args))
    op===:sin && return sin(only(args))
    op===:cos && return cos(only(args))
    op===:occupation && return rebuild_occupation(args...)
    op===:bound && return rebuild_bound(args...)
    op===:overlap && return overlap(args...)
    op===:trace && return tr(args...)
    op===:resolution && return rebuild_resolution(args...)
    throw(ArgumentError("unsupported expression operation $op"))
end
TI.isexpr(x::QExpr) = !isempty(x.args)
TI.iscall(x::QExpr) = TI.isexpr(x)
TI.head(x::QExpr) = TI.operation(x)
TI.children(x::QExpr) = x.args
TI.arguments(x::QExpr) = x.args
function TI.operation(x::QExpr)
    TI.iscall(x) || return x
    x.op===:tensor && return tensor
    x.op===:mul && return (*)
    x.op===:add && return (+)
    x.op===:scale && return (*)
    x.op===:adjoint && return adjoint
    x.op===:power && return (^)
    x.op===:exp && return exp
    x.op===:sin && return sin
    x.op===:cos && return cos
    x.op===:occupation && return rebuild_occupation
    x.op===:partialtrace && return partialtrace
    x.op===:bound && return rebuild_bound
    x.op===:overlap && return overlap
    x.op===:trace && return tr
    x.op===:resolution && return rebuild_resolution
    x.op
end
function TI.maketerm(::Type{QExpr},f,args,md)
    f isa QExpr && isempty(args) && return f
    f === tensor && return foldl(tensor,args)
    f === (*) && return length(args)==2 ? args[1]*args[2] : throw(ArgumentError("binary multiplication required"))
    f === (+) && return foldl(+,args)
    f === adjoint && return adjoint(only(args))
    f === (^) && return args[1]^args[2]
    f === exp && return exp(only(args))
    f === sin && return sin(only(args))
    f === cos && return cos(only(args))
    f === rebuild_occupation && return rebuild_occupation(args...)
    f === rebuild_bound && return rebuild_bound(args...)
    f === partialtrace && return partialtrace(args...)
    f === overlap && return overlap(args...)
    f === tr && return tr(args...)
    f === rebuild_resolution && return rebuild_resolution(args...)
    throw(ArgumentError("unknown QExpr operation"))
end
# SU4.51 regular @rule inspects vartype even for nonnumeric trees before
# selecting its ordered matching path. symtype remains QExpr, never Number.
SymbolicUtils.vartype(::QExpr)=SymbolicUtils.SymReal
