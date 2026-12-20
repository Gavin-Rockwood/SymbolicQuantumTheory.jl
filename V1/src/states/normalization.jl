normalization_convention(f::EigenFamily) = f.convention

function normalization_convention(x::QExpr)
    if x.atom !== nothing && x.atom.kind in (:ket, :eigenket)
        return x.atom.data.convention
    end
    return normalization(x) === true ? UnitNorm() : UnspecifiedNorm()
end

function normalization(x::QExpr;model=nothing)
    model!==nothing && return finite_normalization(x,model)
    x.atom!==nothing && x.atom.kind in (:ket,:eigenket) && return x.atom.data.normalized
    x.op===:mul && isket(x) && return normalization(x.args[1])===true && normalization(x.args[2])===true ? true : nothing
    x.op===:scale && return normalization(x.args[2])===true && scalarone(conj(x.args[1])*x.args[1]) ? true : nothing
    nothing
end
