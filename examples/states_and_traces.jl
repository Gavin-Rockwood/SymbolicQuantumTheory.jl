using SymbolicQuantumTheory
H=HilbertSpace(:H;dimension=2); K=HilbertSpace(:K;dimension=3)
ψ=ket(:ψ,H); φ=ket(:φ,H); χ=ket(:χ,K)
z=ψ'*φ
@assert isequal(simplify(conj(z)),simplify(φ'*ψ))
@assert H in scope(z)
@assert tr((ψ*χ)*(ψ*χ)')==1
@assert partialtrace((ψ*χ)*(ψ*χ)',[H])==χ*χ'
J=HilbertSpace(:J;algebra=angular_momentum_algebra())
f=eigenfamily(J,:angular_momentum); o=operators(J)
@assert simplify(o.Jplus*ket(f,1//2,-1//2))==hbar*ket(f,1//2,1//2)
println("States, angular action, and partial traces passed")
