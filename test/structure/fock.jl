using LinearAlgebra: I, kron, Diagonal, det
import TermInterface
@testset "finite Fock statistics and guarded exchange" begin
    C=MapContext(:Fock;linear=true,dagger=true,monoidal=true,symmetric=true)
    H=finite_hilbert_model(:modes,2;context=C)
    F=fock_model(H;statistics=:fermion)
    @test occupation_basis(F)==((0,0),(0,1),(1,0),(1,1))
    @test F==fock_model(H;statistics=ExchangePolicy(:fermion))
    @test state_dimension(F)==4
    @test F.analytic.operator_domain===:all
    c1,c2=fock_annihilation(F,1),fock_annihilation(F,2)
    # Independent Jordan-Wigner matrices in the documented occupation ordering.
    lower=[0 1;0 0];z=[1 0;0 -1];id=[1 0;0 1]
    @test finite_matrix(c1,F)==kron(lower,id)
    @test finite_matrix(c2,F)==kron(z,lower)
    cs=(c1,c2)
    for i in 1:2,j in 1:2
        @test finite_matrix(anticommutator(cs[i],cs[j]),F)==zeros(Int,4,4)
        @test finite_matrix(anticommutator(cs[i],cs[j]'),F)==(i==j ? Matrix{Int}(I,4,4) : zeros(Int,4,4))
    end
    @test finite_matrix(fock_number(F,2),F)==Diagonal([0,1,0,1])
    @test operator_parity(c1,F)===:odd
    @test operator_parity(c1'*c2,F)===:even
    @test operator_parity(c1+identitymap(F.object),F)===:mixed
    @test finite_matrix(fock_parity(F),F)==kron(z,z)
    @test finite_matrix(c2',F)==adjoint(kron(z,lower))
    unit=tensor_unit_model(C);occupied=fock_ket(F,(1,1))
    vac=fock_ket(F,(0,0))
    @test size(finite_matrix(tensor(vac,vac),unit,tensor_model(F,F)))==(16,1)
    snake=tensor(identitymap(F.object),evaluation(F))*tensor(coevaluation(F),identitymap(F.object))
    @test finite_matrix(snake,F)==Matrix{Int}(I,4,4)
    @test_throws ArgumentError tensor(fock_ket(F,(1,0)),vac)
    @test finite_matrix(c2*occupied,unit,F)==[0;0;-1;0;;]
    @test_throws ArgumentError fock_ket(F,(2,0))
    @test_throws ArgumentError fock_ket(F,(1.0,0))
    @test_throws ArgumentError fock_annihilation(F,3)
    @test_throws ArgumentError fock_model(H;statistics=:anyon)
    @test_throws ArgumentError fock_model(H;statistics="fermion")
    @test_throws ArgumentError fock_model(H;statistics=:fermion,cutoff=1)
    @test_throws ArgumentError fock_model(H)
    @test_throws ArgumentError fock_model(H;cutoff=-1)
    @test_throws ArgumentError fock_model(H;statistics=:fermion,max_dimension=3)
    @test_throws ArgumentError fock_model(configuration_line_model(:infinite);statistics=:fermion)
    @test_throws ArgumentError tensor(morphism(:unknown,F.object,F.object),identitymap(F.object))
    @test_throws ArgumentError tensor(morphism(:unknown,occurrence(F).object,F.object),identitymap(F.object))
    @test_throws ArgumentError tensor(c1,c2)
    @test_throws ArgumentError tensor(c1,identitymap(F.object))
    @test_throws ArgumentError tensor(c1+identitymap(F.object),c2)
    even=c1'*c1
    @test finite_matrix(tensor(even,even),tensor_model(F,F))==kron(finite_matrix(even,F),finite_matrix(even,F))
    @test_throws ArgumentError TermInterface.maketerm(QExpr,tensor,(c1,c2),nothing)
    # Reconstruction/substitution cannot sneak an odd operator through an even tensor.
    @test_throws ArgumentError substitute(tensor(even,even),Dict(even=>c1))
    one=finite_hilbert_model(:one,1;context=C);two=occurrence(one)
    L=fock_model(one;statistics=:fermion);R=fock_model(two;statistics=:fermion)
    product=tensor_model(L,R)
    a=fock_embed(fock_annihilation(L,1),product,1)
    b=fock_embed(fock_annihilation(R,1),product,2)
    @test finite_matrix(a,product)==kron(lower,id)
    @test finite_matrix(b,product)==kron(z,lower)
    @test finite_matrix(expand(a*b+b*a),product)==zeros(Int,4,4)
    @test expand(a*b-b*a).op!==:zero
    @test finite_matrix(simplify(a*b+b*a),product)==zeros(Int,4,4)
    @test_throws ArgumentError embed(fock_annihilation(L,1),product,1)
    @test_throws ArgumentError fock_embed(fock_annihilation(L,1)+identitymap(L.object),product,1)
    @test_throws ArgumentError fock_embed(morphism(:unknown,L.object,L.object),product,1)
    @test_throws ArgumentError swapmap(L,R)
    S=fock_swap(L,R)
    @test finite_matrix(S,product,tensor_model(R,L))==[1 0 0 0;0 0 1 0;0 1 0 0;0 0 0 -1]
    @test finite_matrix(fock_swap(R,L)*S,product)==Matrix{Int}(I,4,4)
    old=FockSpace(HilbertSpace(:old);statistics=:fermion)
    @test space_model(old).construction===:formal_fock
    @test space_model(old).analytic.operator_domain===:finite_particle_core
    @test_throws ArgumentError tensor(morphism(:unknown,space_model(old).object,space_model(old).object),identitymap(space_model(old).object))
    declared=FockSpace(HilbertSpace(H);statistics=:fermion)
    @test state_dimension(fock_model(declared))==4
    @test isempty(operators(old)) # compatibility declaration, no unsafe operators
    @test_throws ArgumentError operator(:unsafe,old)
    @test_throws ArgumentError ket(:unsafe,old)
    @test_throws ArgumentError operator(:unsafe,HilbertSpace(F))
    @test_throws ArgumentError FockSpace(HilbertSpace(:bad);statistics=:unknown)
end
@testset "bosonic truncation and Fock lifts" begin
    C=MapContext(:bosons;linear=true,dagger=true,monoidal=true,symmetric=true)
    H=finite_hilbert_model(:H,2;context=C)
    B=fock_model(H;cutoff=2)
    @test occupation_basis(B)==((0,0),(0,1),(0,2),(1,0),(1,1),(2,0))
    @test state_dimension(B)==6
    @test any(c->c.kind===:total_particle_cutoff,geometry_conditions(B))
    a=fock_annihilation(B,1);comm=finite_matrix(commutator(a,a'),B)
    @test comm≈Diagonal([1,1,0,1,-1,-2])
    @test comm!=Matrix{Int}(I,6,6) # never pretend finite truncation is infinite CCR
    @test finite_matrix(fock_annihilation(B,2),B)[2,3]≈sqrt(2)
    @test finite_matrix(fock_ket(B,(2,0)),tensor_unit_model(C),B)==[0;0;0;0;0;1;;]
    @test_throws ArgumentError fock_ket(B,(2,1))
    A=[1 2;0 1];D=[2 0;1 1]
    f=finite_map(:A,H,H,A);g=finite_map(:D,H,H,D)
    for stat in (:boson,:fermion)
        F=stat===:boson ? B : fock_model(H;statistics=:fermion)
        @test finite_matrix(fock_lift(identitymap(H.object),F),F)≈Matrix{Int}(I,F.dimension,F.dimension)
        @test finite_matrix(fock_lift(g*f,F),F)≈finite_matrix(fock_lift(g,F)*fock_lift(f,F),F)
        @test finite_matrix(fock_lift(f',F),F)≈finite_matrix(fock_lift(f,F)',F)
        energies=finite_map(:energies,H,H,[2 0;0 3])
        @test finite_matrix(fock_generator_lift(energies,F),F)≈Diagonal([2o[1]+3o[2] for o in occupation_basis(F)])
        @test finite_matrix(fock_generator_lift(commutator(f,g),F),F)≈finite_matrix(commutator(fock_generator_lift(f,F),fock_generator_lift(g,F)),F)
    end
    vacuum=fock_model(H;cutoff=0)
    @test state_dimension(vacuum)==1
    @test finite_matrix(fock_annihilation(vacuum,1),vacuum)==zeros(1,1)
    @test finite_matrix(fock_lift(f,vacuum),vacuum)==ones(1,1)
    single=finite_hilbert_model(:single,1;context=C)
    excessive=fock_model(single;cutoff=21)
    @test_throws ArgumentError fock_lift(identitymap(single.object),excessive)
    complexmap=finite_map(:complex,H,H,[1 im;-im 2])
    @test finite_matrix(fock_lift(complexmap',B),B)≈finite_matrix(fock_lift(complexmap,B)',B)
    # Independent symmetric-square oracle, basis (02,11,20).
    lifted=finite_matrix(fock_lift(f,B),B)
    @test lifted[[3,5,6],[3,5,6]]≈[1 0 0;2sqrt(2) 1 0;4 2sqrt(2) 1]
    F=fock_model(H;statistics=:fermion)
    @test finite_matrix(fock_lift(f,F),F)[4,4]≈det(A)
    K=finite_hilbert_model(:K,3;context=C);FK=fock_model(K;statistics=:fermion)
    rect=finite_map(:rect,H,K,[1 0;0 1;1 1])
    @test size(finite_matrix(fock_lift(rect,F,FK),F,FK))==(8,4)
    @test finite_matrix(fock_lift(rect'*rect,F),F)≈finite_matrix(fock_lift(rect,F,FK)'*fock_lift(rect,F,FK),F)
    @test_throws ArgumentError fock_lift(f,B,fock_model(H;cutoff=1))
    @test_throws ArgumentError fock_lift(f,F,B)
    @test_throws ArgumentError fock_generator_lift(rect,F)
    @test_throws ArgumentError fock_lift(morphism(:unknown,H.object,H.object),F)
    left=finite_hilbert_model(:left,1;context=C);right=finite_hilbert_model(:right,1;context=C)
    for stat in (:boson,:fermion)
        make(h)=stat===:boson ? fock_model(h;cutoff=2) : fock_model(h;statistics=:fermion)
        L,R=make(left),make(right);W=make(direct_sum_model(left,right));T=tensor_model(L,R)
        factor=fock_factorization(W,L,R)
        @test finite_matrix(factor'*factor,W)==Matrix{Int}(I,W.dimension,W.dimension)
        @test finite_matrix(factor*fock_annihilation(W,2),W,T)≈finite_matrix(fock_embed(fock_annihilation(R,1),T,2)*factor,W,T)
        if stat===:fermion
            @test finite_matrix(factor*factor',T)==Matrix{Int}(I,T.dimension,T.dimension)
        else
            @test T.dimension==9 && W.dimension==6
            @test collapse_scalars(tr(factor*factor';model=T))==6
        end
    end
end
@testset "non-involutive finite phase braid" begin
    C=MapContext(:braided;linear=true,dagger=true,monoidal=true)
    A=finite_hilbert_model(:A,2;context=C);B=occurrence(A);D=occurrence(A)
    braid(a,b)=phase_braid(a,b;degrees_a=(0,1),degrees_b=(0,1),phase=im)
    AB=tensor_model(A,B);BA=tensor_model(B,A)
    s=braid(A,B)
    @test finite_matrix(braid(B,A)*s,AB)==Diagonal([1,1,1,-1])
    @test finite_matrix(s'*s,AB)==Matrix{Int}(I,4,4)
    @test_throws ArgumentError swapmap(A,B)
    @test_throws ArgumentError phase_braid(A,B;degrees_a=(0,:unknown),degrees_b=(0,1),phase=im)
    @test_throws ArgumentError phase_braid(A,B;degrees_a=(0,1),degrees_b=(0,1),phase=2)
    left=tensor(braid(B,D),identitymap(A.object))*tensor(identitymap(B.object),braid(A,D))*tensor(braid(A,B),identitymap(D.object))
    right=tensor(identitymap(D.object),braid(A,B))*tensor(braid(A,D),identitymap(B.object))*tensor(identitymap(A.object),braid(B,D))
    @test finite_matrix(left,tensor_model(A,B,D),tensor_model(D,B,A))==finite_matrix(right,tensor_model(A,B,D),tensor_model(D,B,A))
end
