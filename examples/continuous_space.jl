using SymbolicQuantumTheory
using Symbolics: @variables
H=ContinuousSpace(:oscillator)
o=operators(H)
@assert o.a'==o.adag && o.x'==o.x && o.p'==o.p
@assert simplify(o.x*o.p-o.p*o.x)==im*identityoperator(H)
@assert simplify(to_ladder(o.x*o.p-o.p*o.x;expand=true))==im*identityoperator(H)
@assert simplify(to_quadrature(o.adag*o.a;expand=true)-to_quadrature(o.n;expand=true))==zerooperator(H)
vacuum=fock_state(H,0)
@assert simplify(o.a*vacuum)==zerooperator(signature(vacuum))
@assert simplify(o.adag*vacuum)==fock_state(H,1)
@variables q k α β
position=position_state(H,q); momentum=momentum_state(H,k)
@assert normalization_convention(position) isa DeltaNormalized
@assert !isequal(position'*position,1)
@assert simplify(o.x*position)==q*position
@assert simplify(o.p*momentum)==k*momentum
coherent=coherent_state(H,α)
@assert coherent'*coherent==1
@assert simplify(o.a*coherent)==α*coherent
@assert simplify(coherent'*o.adag)==conj(α)*coherent'
@assert isequal(expectation(o.n,coherent),conj(α)*α)
coherent_overlap=coherent'*coherent_state(H,β)
number_overlap=fock_state(H,2)'*coherent
println("Canonical conversions, number ladders, generalized states, and coherent expectations passed")
