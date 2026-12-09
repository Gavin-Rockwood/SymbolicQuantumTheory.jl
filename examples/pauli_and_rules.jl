using SymbolicQuantumTheory
using SymbolicUtils: @rule
H=HilbertSpace(:spin;dimension=2,algebra=pauli_algebra())
p=operators(H)
@assert p.sx*p.sx==identityoperator(H)
@assert simplify(p.sx*p.sy)==im*p.sz
A=operator(:A,H); B=operator(:B,H); C=operator(:C,H)
r=@rule (~a * ~b) => (isequal(~a,A) && isequal(~b,B) ? C : nothing)
@assert simplify(A*B;extended_algebra=extended_algebra([H],[r]))==C
println("Pauli algebra and scoped native rules passed")
