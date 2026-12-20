function has_fermionic_structure(m::StateSpaceModel)
    m.construction in (:finite_fock,:formal_fock) && return m.data.policy.statistics===:fermion
    m.construction in (:occurrence,:support,:dual,:projector_sector,:formal_sector) && return has_fermionic_structure(m.data.parent)
    m.construction===:tensor && return any(has_fermionic_structure,m.data.factors)
    m.construction===:direct_sum && return any(has_fermionic_structure,m.data.summands)
    false
end
function legacy_exchange_safe(h::AbstractSpace)
    h isa FockSpace && h.statistics!==:boson && throw(ArgumentError("legacy fermionic FockSpace is a declaration only; use fock_model and finite Fock operators for parity-safe calculations"))
    h isa Union{HilbertSpace,ContinuousSpace} && has_fermionic_structure(space_model(h)) && throw(ArgumentError("fermionic models cannot enter ordinary legacy signatures; use typed finite Fock maps"))
    h isa SectorSpace && legacy_exchange_safe(h.parent)
    h isa TensorSpace && foreach(legacy_exchange_safe,h.factors)
    nothing
end
function validate_legacy_exchange(sig::Signature)
    foreach(legacy_exchange_safe,(sig.left...,sig.right...))
end

# Object keys retain construction provenance so unknown abstract maps cannot
# erase a Fock grading merely by omitting numeric realization metadata.
function fermionic_key(key)
    key isa Tuple || return false
    length(key)>=3 && first(key) in (:finite_fock,:formal_fock) && return key[3]===:fermion
    any(fermionic_key,key)
end
object_has_fermions(o::MapObject)=fermionic_key(o.key)
