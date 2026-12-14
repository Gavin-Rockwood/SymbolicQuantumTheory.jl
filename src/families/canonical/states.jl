fock_state(h,n;kw...)=ket(eigenfamily(h,:number),n;kw...)
position_state(h,q;kw...)=ket(eigenfamily(h,:position),q;kw...)
momentum_state(h,k;kw...)=ket(eigenfamily(h,:momentum),k;kw...)
coherent_state(h,a;kw...)=ket(eigenfamily(h,:coherent),a;kw...)
function canonical_family(h,name)
    name in (:number,:coherent) && return oscillator_family(h,name)
    name in (:position,:momentum) && return configuration_family(h,name)
    throw(ArgumentError("no default family $name on this algebra"))
end
