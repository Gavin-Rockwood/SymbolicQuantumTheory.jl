using Symbolics: @variables
using LinearAlgebra: I, Diagonal
import TermInterface
@testset "typed fixed-object formal calculus" begin
    @variables λ t
    C=MapContext(:formal_calculus;linear=true,dagger=true,monoidal=true)
    A=MapObject(C,:A);B=MapObject(C,:B)
    X=morphism(:X,A,A;selfadjoint=true);Y=morphism(:Y,A,A;selfadjoint=true)
    f=morphism(:f,A,B)
    @test expand(power_series(exp(λ*X);parameter=λ,order=3)-(identitymap(A)+λ*X+λ^2*X^2/2+λ^3*X^3/6)).op===:zero
    @test expand(power_series(exp(λ*X)*Y*exp(-λ*X);parameter=λ,order=2)-(Y+λ*commutator(X,Y)+λ^2*nested_commutator(X,Y,2)/2)).op===:zero
    @test_throws ArgumentError power_series(exp(X+λ*Y);parameter=λ,order=2)
    @test differentiate(t*X*Y+t^2*Y*X,t)==expand(X*Y+2t*Y*X)
    @test differentiate(t*f,t)==f
    @test power_series((1+λ+λ^3)*f;parameter=λ,order=2)==(1+λ)*f
    @test exp(X)'==exp(X')
    @test exp(zeromap(A,A))==identitymap(A)
    @test_throws ArgumentError exp(f)
    N=MapContext(:nonlinear);O=MapObject(N,:O)
    @test_throws ArgumentError exp(morphism(:unknown,O,O))
    tf=tensor((1+λ)*X,(1-λ)*Y)
    @test expand(power_series(tf;parameter=λ,order=2)-(1-λ^2)*tensor(X,Y)).op===:zero
    @test expand(differentiate(tf,λ)+2λ*tensor(X,Y)).op===:zero
    @test TermInterface.maketerm(QExpr,TermInterface.operation(exp(λ*X)),TermInterface.arguments(exp(λ*X)),nothing)==exp(λ*X)
    @test substitute(exp(λ*X),Dict(λ=>0))==identitymap(A)
    @test occursin("(",repr(λ*(X+Y)))
    @test_throws ArgumentError substitute(X,Dict(X=>morphism(:wrong,B,B)))
    @test expand(frame_transform(X,exp(-im*λ*t*X);time=t,parameter=λ,order=2)-(1+λ)*X).op===:zero
    @test_throws ArgumentError frame_transform(X,identitymap(B);time=t,parameter=λ,order=1)
    # The parameter may change coefficients, never the construction itself.
    moving=MapObject(C,(:fiber,t),:moving,nothing)
    @test_throws ArgumentError differentiate(morphism(:K,moving,moving),t)
    @test_throws ArgumentError power_series(identitymap(moving);parameter=t,order=0)
    bundle=Bundle(:moving,DiscreteBase((t,));fiber_model=FiberModel(1;pairing=:standard),triviality=:trivial)
    model=hilbert_sections(bundle;measure=measure_on(bundle.base,CountingMeasure((t,))))
    @test_throws ArgumentError differentiate(finite_map(:K,model,model,ones(1,1)),t)
    @test_throws ArgumentError power_series(finite_map(:K,model,model,ones(1,1));parameter=t,order=1)
    legacy=fiber(Bundle(:legacy,ContinuousBase(:x)),t)
    @test_throws ArgumentError differentiate(operator(:K,legacy),t)
    @test_throws ArgumentError power_series(operator(:K,legacy);parameter=t,order=1)
    variable_dimension=HilbertSpace(:variable_dimension;dimension=t)
    @test_throws ArgumentError differentiate(operator(:K,variable_dimension),t)
    @test_throws ArgumentError differentiate(operator(:K,FockSpace(variable_dimension)),t)
    varying_base=Bundle(:varying_base,DiscreteBase((1,t));dimension=2)
    @test_throws ArgumentError differentiate(operator(:K,fiber(varying_base,1)),t)
end
@testset "finite states, normal forms and spectral capabilities" begin
    @variables λ α
    m=finite_hilbert_model(:spin,2)
    X=finite_map(:X,m,m,[0 1;1 0]);Z=finite_map(:Z,m,m,[1 0;0 -1])
    @test expand(X^2).op!==:identity
    @test expand(X^2;space=m)==identitymap(m.object)
    @test expand(X*Z+Z*X;space=m).op===:zero
    @test expand(X^2;space=m)==expand(matrix_unit(m,1,1)+matrix_unit(m,2,2);space=m)
    @test matrix_unit(m,1,2)==matrix_unit(m,1,2)
    @test_throws ArgumentError expand(X;space=finite_hilbert_model(:spin,2))
    @test_throws ArgumentError expand(X;space=m,max_steps=0)
    @test_throws ArgumentError expand(X+Z;space=m,max_steps=1)
    @test_throws ArgumentError expand(X;space=m,max_terms=1)
    @test finite_matrix(exp(-im*X),m)≈exp(-im*[0 1;1 0])
    @test_throws ArgumentError finite_matrix(exp(λ*X),m)
    @test finite_matrix(cos(X),m)≈cos([0 1;1 0])
    @test finite_matrix(sin(X),m)≈sin([0 1;1 0])
    @test_throws ArgumentError finite_matrix(cos(λ*X),m)
    @test finite_matrix(substitute(exp(λ*X),Dict(λ=>1)),m)≈exp([0.0 1;1 0])
    k0=ket(:zero,m;amplitudes=(1,0));k1=ket(:one,m;amplitudes=(0,1))
    @test isket(k0;model=m) && isbra(k0';model=m)
    @test isoperator(Z;model=m) && isscalar(k0'*k0;model=m)
    @test normalization(k0;model=m)===true
    @test normalization(2k0;model=m)===false
    @test normalization(λ*k0;model=m)===nothing
    @test collapse_scalars(overlap(k0,k1;model=m))==0
    @test collapse_scalars(overlap(k0,k0;model=m))==1
    @test ishermitian(Z;model=m)
    @test collapse_scalars(expectation(Z,k0;model=m))==1
    @test collapse_scalars(expectation(Z,k1;model=m))==-1
    @test collapse_scalars(expectation(X,k0;model=m))==0
    @test signature(expectation(Z,k0))==MorphismSignature(tensor_unit_model(mapcontext(m)).object,tensor_unit_model(mapcontext(m)).object)
    @test all(iszero,finite_matrix(differentiate(λ*k0+λ^2*k1,λ),tensor_unit_model(mapcontext(m)),m)-[1;2λ;;])
    @test collapse_scalars(tr(density(k0;model=m);model=m))==1
    rho=density(:rho,m,[1//2 0;0 1//2])
    @test collapse_scalars(tr(rho;model=m))==1
    @test_throws ArgumentError ket(:bad,m;amplitudes=(1,1))
    @test_throws ArgumentError ket(:bad,m;amplitudes=(1,0,0))
    @test_throws ArgumentError density(:bad,m,[2 0;0 -1])
    @test_throws ArgumentError density(:bad,m,[1 1;0 0])
    @test_throws ArgumentError density(:bad,m,[1 0;0 1])
    @test_throws ArgumentError expectation(Z,k0;model=abstract_hilbert_model(:unknown;dimension=2))
    @test_throws ArgumentError tr(morphism(:unknown,m.object,m.object);model=m)
    @test expand(substitute(power_series(exp(λ*X);parameter=λ,order=2),Dict(λ=>α));space=m)==expand(identitymap(m.object)+α*X+α^2*X^2/2;space=m)
end
@testset "typed finite SW, frames and occupation models" begin
    @variables λ t Δ g ω
    m=finite_hilbert_model(:spin,2)
    X=finite_map(:X,m,m,[0 1;1 0]);Z=finite_map(:Z,m,m,[1 0;0 -1])
    blocks=BlockDecomposition(m;blocks=((1,),(2,)))
    r=schrieffer_wolff(Δ*Z/2+λ*g*X;parameter=λ,order=2,decomposition=blocks)
    eq(a,b)=expand(a-b;space=m).op===:zero
    @test eq(r.effective_hamiltonian,Δ*Z/2+λ^2*g^2/Δ*Z)
    @test r.residual.op===:zero
    @test !isempty(r.denominators)
    @test eq(r.generator+adjoint(r.generator),zerooperator(m))
    @test eq(transform(X,r),X+2λ*g/Δ*Z-2λ^2*g^2/Δ^2*X)
    @test_throws ArgumentError BlockDecomposition(m;blocks=((1,),(1,2)))
    @test_throws ArgumentError BlockDecomposition(m;blocks=((1,),))
    @test_throws ArgumentError schrieffer_wolff(λ*X;parameter=λ,order=1,decomposition=blocks)
    other=finite_hilbert_model(:other,2)
    badsolver=(h,r,d)->zerooperator(other)
    @test_throws ArgumentError schrieffer_wolff(Z+λ*X;parameter=λ,order=1,decomposition=blocks,solver=badsolver)
    oldosc=ContinuousSpace(:legacy_oscillator)
    @test_throws ArgumentError solve_generator(OccupationSolver(operators(oldosc).n),Z,X,blocks)
    oldspin=HilbertSpace(:legacy_spin;dimension=2,algebra=pauli_algebra())
    @test_throws ArgumentError solve_generator(TransitionSolver(spins=(operators(oldspin).sz,)),Z,X,blocks)
    e12,e21=matrix_unit(m,1,2),matrix_unit(m,2,1)
    driven=schrieffer_wolff(Δ*Z/2+λ*g*cos(ω*t)*X;parameter=λ,order=1,time=t,
        decomposition=blocks,solver=HarmonicSolver((e12=>Δ,e21=>-Δ)))
    @test driven.residual.op===:zero
    @test isequal(driven.time,t)
    frame=frame_transform(X,exp(-im*λ*t*Z);time=t,parameter=λ,order=2,space=m)
    Y=finite_map(:Y,m,m,[0 -im;im 0])
    @test eq(frame,X+2λ*t*Y-2λ^2*t^2*X+λ*Z)
    @test_throws ArgumentError frame_transform(X,2identitymap(m.object);time=t,parameter=λ,order=1,space=m)
    @test_throws ArgumentError frame_transform(X,identitymap(m.object);time=t,parameter=t,order=1,space=m)
    # Independent matrix oracle and the fixed-space connection sign.
    for epsilon in (0.03,0.015)
        time=0.7;U=exp(-im*epsilon*time*[1 0;0 -1])
        exact=U*[0 1;1 0]*U'+epsilon*[1 0;0 -1]
        approx=finite_matrix(substitute(frame,Dict(λ=>epsilon,t=>time)),m)
        @test maximum(abs,approx-exact)<2epsilon^3
    end
    f=fock_model(finite_hilbert_model(:modes,2);statistics=:fermion)
    n1=occupation_function(f,(a,b)->a);n2=occupation_function(f,(a,b)->b)
    hop=fock_creation(f,1)*fock_annihilation(f,2)+fock_creation(f,2)*fock_annihilation(f,1)
    h0=Δ*(n1-n2)/2
    fb=BlockDecomposition(f;blocks=((1,4),(2,),(3,)))
    fr=schrieffer_wolff(h0+λ*g*hop;parameter=λ,order=2,decomposition=fb)
    @test expand(fr.effective_hamiltonian-h0-λ^2*g^2/Δ*(n1-n2);space=f).op===:zero
    @test fr.residual.op===:zero
    @test expand(occupation_diagonal(hop,f);space=f).op===:zero
    @test finite_matrix(occupation_function(f,(a,b)->a+b),f)==Diagonal([0,1,1,2])
    @test_throws ArgumentError occupation_function(f,(a,b)->1//(a-b))
    @test_throws ArgumentError tensor(power_series(exp(λ*fock_annihilation(f,1));parameter=λ,order=1),identitymap(f.object))
    @test_throws ArgumentError expand(hop;space=f,strategy=:unsupported)
end
