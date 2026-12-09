using SymbolicQuantumTheory
B=Bundle(:lattice,DiscreteBase(1:3);algebra=boson_algebra())
H=FockSpace(SectionSpace(B)); i=Index(:i,CountingMeasure(1:3))
s=bound_sum(i,modeoperators(H,i).n)
@assert expand_finite(s)==foldl(+,(modeoperators(H,k).n for k in 1:3))
x=Index(:x,ContinuousMeasure(:dx)); y=Index(:y,x.measure)
a=modeoperators(H,x); b=modeoperators(H,y)
@assert simplify(a.a*b.adag)==b.adag*a.a+delta(x,y)*identityoperator(H)
formal=bound_integral(x,a.adag*a.a)
@assert formal.op===:bound
println("Formal field sums and integrals passed")
