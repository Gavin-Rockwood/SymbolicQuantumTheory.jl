struct ReducedPlanckDisplay end
const hbar = Symbolics.wrap(SymbolicUtils.setmetadata(
    Symbolics.unwrap(Symbolics.variable(:hbar; T=Real)), ReducedPlanckDisplay, true))
function angular_valid(h,labels)
    length(labels)>=2 || throw(ArgumentError("angular states require j,m"))
    j,m=labels[1:2]; alg=algebra(h).parameters
    all(v -> v isa Symbolics.Num || v isa Real,(j,m)) || throw(ArgumentError("j,m must be real numbers or symbolic real labels"))
    if j isa Real && !(j isa Symbolics.Num)
        j>=0 && isinteger(2j) || throw(ArgumentError("j must be nonnegative integer or half integer"))
        alg.orbital && !isinteger(j) && throw(ArgumentError("orbital j must be integral"))
        alg.fixed_j!==nothing && !isequal(j,alg.fixed_j) && throw(ArgumentError("j differs from fixed j"))
    end
    if m isa Real && !(m isa Symbolics.Num) && j isa Real && !(j isa Symbolics.Num)
        abs(m)<=j && isinteger(j-m) || throw(ArgumentError("m must be -j:1:j"))
    end
    true
end

function angular_family(h::AbstractSpace, name::Symbol)
    name === :angular_momentum || throw(ArgumentError("no default family $name on this algebra"))
    o=operators(h)
    EigenFamily((spacekey(h),name),h,name,(o.J2,o.Jz),((j,m,rest...)->hbar^2*j*(j+1),(j,m,rest...)->hbar*m),labels->angular_valid(h,labels),true,:angular,true,UnitNorm(),(a,b)->nothing,StateNotation())
end

function angular_action(a, b)
    f = b.atom.data.family
    labels = b.atom.data.labels
    if f.kind===:angular && isgen(a) && isequal(a.atom.data.space,f.space)
        j,m=labels[1:2]; name=a.atom.name
        if (name===:Jplus || name===:Jminus) && normalization(b)===true
            step=name===:Jplus ? 1 : -1
            if j isa Real && m isa Real && !(j isa Symbolics.Num) && !(m isa Symbolics.Num) && isequal(m,step*j)
                return zerooperator(b.sig)
            end
            c=hbar*sqrt(j*(j+1)-m*(m+step))
            return c*ket(f,j,m+step,labels[3:end]...;degeneracy=b.atom.data.degeneracy)
        end
    end
    return nothing
end
