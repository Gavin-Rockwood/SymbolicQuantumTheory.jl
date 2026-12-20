"""
    operator(name, space; invertible=false, hermitian=false, positive=false, unittrace=false)
    operator(name; inputs, outputs, ...)

Declare an atomic operator. Property flags are assumptions, not numerical
certificates; false means that the property has not been asserted. Positive
operators are Hermitian. Hermiticity, positivity, and unit trace require an
endomorphism.
"""
function operator(name::Symbol; inputs, outputs, invertible=false,
    hermitian=false, positive=false, unittrace=false)
    sig = Signature(outputs, inputs)
    if hermitian || positive || unittrace
        isequal(sig.left, sig.right) ||
            throw(ArgumentError("operator assumptions require equal input and output spaces"))
    end
    properties = (invertible=invertible, hermitian=hermitian || positive,
                  positive=positive, unittrace=unittrace)
    return raw(:atom, (), sig; atom=QAtomic(:operator, uuid4(), name, properties))
end

operator(name::Symbol, h::AbstractSpace; inputs=h, outputs=h, kwargs...) =
    operator(name; inputs, outputs, kwargs...)

"""Declare an operator with density-operator assumptions by default."""
density(name::Symbol, h::AbstractSpace; hermitian=true, positive=true, unittrace=true, kwargs...) =
    operator(name, h; hermitian, positive, unittrace, kwargs...)

const IDENTITY=raw(:globalidentity,(),Signature())
identityoperator(h) = raw(:identity,(),Signature(h,h))
zerooperator(sig::Signature) = raw(:zero,(),sig)
zerooperator(h) = zerooperator(Signature(h,h))

# Shared ambient-object protocol used by calculus and perturbative algorithms.
ambient_signature(h::Tuple)=Signature(h,h)
ambient_signature(h::MapObject)=MorphismSignature(h,h)
ambient_signature(h::StateSpaceModel)=ambient_signature(h.object)
identityoperator(h::MapObject)=identitymap(h)
identityoperator(h::StateSpaceModel)=identitymap(h.object)
zerooperator(h::MapObject)=zeromap(h,h)
zerooperator(h::StateSpaceModel)=zeromap(h.object,h.object)
expression_identity(x::QExpr)=ismorphism(x) ? identitymap(domain(x)) : identityoperator(x.sig.left)
