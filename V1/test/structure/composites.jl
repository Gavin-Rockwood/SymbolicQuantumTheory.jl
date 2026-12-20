using LinearAlgebra: I, kron

@testset "finite composite models and capabilities" begin
    C=MapContext(:finite;linear=true,dagger=true,monoidal=true,symmetric=true)
    A=finite_hilbert_model(:A,2;context=C);B=finite_hilbert_model(:B,3;context=C)
    A1=occurrence(A);A2=occurrence(A)
    @test A1!=A2 && A1!=A
    @test A1.data.parent==A2.data.parent==A
    @test state_dimension(tensor_model(A1,A2))==4
    @test tensor_model(A,B)==tensor_model(A,B)
    @test tensor_model(A,B)!=tensor_model(B,A)
    @test tensor_model(tensor_model(A,B),A1)==tensor_model(A,tensor_model(B,A1))
    @test tensor_model(tensor_unit_model(C),A)==A
    @test domain(associator(A,B,A1))==codomain(associator(A,B,A1))
    @test left_unitor(A)==identitymap(A.object)==right_unitor(A)
    @test_throws ArgumentError MapContext(:bad;symmetric=true)
    @test_throws ArgumentError tensor_model(A,finite_hilbert_model(:other,2))
    @test_throws ArgumentError finite_hilbert_model(:bad,0;context=C)
    raw=MapContext(:ordered;linear=true,dagger=true,monoidal=true)
    R=finite_hilbert_model(:R,2;context=raw)
    @test_throws ArgumentError swapmap(R,R)
    @test_throws ArgumentError dual_model(abstract_hilbert_model(:abstract;dimension=2))
    @test_throws ArgumentError dual_model(configuration_line_model(:wave))
    @test_throws ArgumentError dual_model(finite_hilbert_model(:no_tensor,2;context=MapContext(:lin;linear=true,dagger=true)))
    AB=tensor_model(A,B);BA=tensor_model(B,A)
    S=swapmap(A,B)
    @test S==swapmap(A,B) && hash(S)==hash(swapmap(A,B))
    @test domain(S)==AB.object && codomain(S)==BA.object
    @test finite_matrix(swapmap(B,A)*S,AB)==Matrix{Int}(I,6,6)
    @test finite_matrix(S',BA,AB)==transpose(finite_matrix(S,AB,BA))
    # Both snake identities, with rectangular cups/caps and correctly typed endpoints.
    D=dual_model(A)
    @test evaluation(A)==evaluation(A) && coevaluation(A)==coevaluation(A)
    snake=tensor(identitymap(A.object),evaluation(A))*tensor(coevaluation(A),identitymap(A.object))
    dualsnake=tensor(evaluation(A),identitymap(D.object))*tensor(identitymap(D.object),coevaluation(A))
    @test domain(snake)==codomain(snake)==A.object
    @test finite_matrix(snake,A)==Matrix{Int}(I,2,2)
    @test finite_matrix(dualsnake,D)==Matrix{Int}(I,2,2)
    @test dual_model(D)==A
    @test_throws ArgumentError evaluation(A)*coevaluation(A)
    # Symmetric coherence: adjacent swaps agree with swapping past a tensor block.
    T=occurrence(A;name=:T)
    left=tensor(identitymap(B.object),swapmap(A,T))*tensor(swapmap(A,B),identitymap(T.object))
    right=swapmap(A,tensor_model(B,T))
    @test finite_matrix(left,tensor_model(A,B,T),tensor_model(B,T,A))==finite_matrix(right,tensor_model(A,B,T),tensor_model(B,T,A))
    @test finite_matrix(associator(A,B,T),tensor_model(A,B,T))==Matrix{Int}(I,12,12)
    # Strict coherence gives identical typed paths for the triangle/pentagon.
    U=tensor_unit_model(C)
    @test tensor(right_unitor(A),identitymap(B.object))==tensor(identitymap(A.object),left_unitor(B))
    pentagon_left=associator(A,B,tensor_model(T,A1))*associator(tensor_model(A,B),T,A1)
    pentagon_right=tensor(identitymap(A.object),associator(B,T,A1))*associator(A,tensor_model(B,T),A1)*tensor(associator(A,B,T),identitymap(A1.object))
    @test pentagon_left==pentagon_right
    # Direct-sum biproduct identities and completeness.
    sumAB=direct_sum_model(A,B)
    i1,i2=inclusion(sumAB,1),inclusion(sumAB,2)
    @test inclusion(sumAB,1)==i1 && projection(sumAB,1)==i1'
    @test state_dimension(sumAB)==5
    @test finite_matrix(projection(sumAB,1)*i1,A)==Matrix{Int}(I,2,2)
    @test finite_matrix(projection(sumAB,1)*i2,B,A)==zeros(Int,2,3)
    @test finite_matrix(i1*i1'+i2*i2',sumAB)==Matrix{Int}(I,5,5)
    @test_throws ArgumentError inclusion(sumAB,3)
    @test_throws ArgumentError inclusion(AB,1)
    # Rectangular composition, immutability and ordered local maps.
    mat=[1 2;3 4;5 6];f=finite_map(:f,A,B,mat);mat[1,1]=99
    @test finite_matrix(f,A,B)==[1 2;3 4;5 6]
    @test f!=finite_map(:f,A,B,[1 2;3 4;5 6])
    @test finite_matrix(f'*f,A)==[35 44;44 56]
    X=finite_map(:X,A,A,[0 1;1 0]);Z=finite_map(:Z,A,A,[1 0;0 -1])
    Y=finite_map(:Y,B,B,[1 2 0;0 1 3;0 0 1])
    @test finite_matrix(X*Z,A)!=finite_matrix(Z*X,A)
    ex=embed(X,AB,1);ey=embed(Y,AB,2)
    @test finite_matrix(ex*ey,AB)==kron([0 1;1 0],[1 2 0;0 1 3;0 0 1])
    @test finite_matrix(ex*ey,AB)==finite_matrix(ey*ex,AB)
    @test expand(ex*ey-ey*ex).op===:zero
    @test expand(X*Z-Z*X).op!==:zero
    @test_throws ArgumentError embed(X,AB,2)
    @test_throws ArgumentError finite_matrix(morphism(:unknown,A.object,A.object),A)
    @test_throws ArgumentError finite_map(:bad,A,B,zeros(2,2))
    # Projector-backed versus merely named sectors; exact validation.
    P=[1 0 0;0 0 0;0 0 1];V=[1 0;0 0;0 1]
    sector=sector_model(B,P;basis=V)
    @test sector==sector_model(B,P;basis=V)
    @test state_dimension(sector)==2
    j=sector_inclusion(sector)
    @test finite_matrix(j'*j,sector)==Matrix{Int}(I,2,2)
    @test finite_matrix(sector_projector(sector),B)==P
    @test_throws ArgumentError sector_model(B,P;basis=ones(3,2))
    @test_throws ArgumentError sector_model(B,zeros(3,3);basis=V)
    formal=sector_model(B,:charge)
    @test state_dimension(formal)===nothing
    @test_throws ArgumentError sector_inclusion(formal)
    @test_throws ArgumentError dual_model(formal)
    # Partial trace has an explicit finite factorization, not just a dimension.
    @test collapse_scalars(tr(identitymap(AB.object);model=AB))==6
    @test_throws ArgumentError tr(identitymap(AB.object))
    pt=partialtrace(ex*ey,(2,);model=AB)
    @test finite_matrix(pt,A)==3*[0 1;1 0]
    @test collapse_scalars(partialtrace(ex*ey,(1,2);model=AB))==0
    @test partialtrace(ex*ey,();model=AB)==ex*ey
    @test_throws ArgumentError partialtrace(ex,(2,2);model=AB)
    @test_throws ArgumentError partialtrace(ex,(3,);model=AB)
    @test_throws ArgumentError partialtrace(identitymap(A.object),(1,);model=A)
    triple=tensor_model(A,B,A1)
    traced=partialtrace(identitymap(triple.object),(3,1);model=triple)
    @test finite_matrix(traced,B)==4Matrix{Int}(I,3,3)
    @test_throws ArgumentError tr(identitymap(AB.object);model=direct_sum_model(B,B))
    AA=tensor_model(A,A1)
    bell=[1 0 0 1;0 0 0 0;0 0 0 0;1 0 0 1]//2
    rho=finite_map(:bell,AA,AA,bell)
    @test finite_matrix(partialtrace(rho,1;model=AA),A1)==Matrix{Rational{Int}}(I,2,2)/2
    @test finite_matrix(partialtrace(rho,2;model=AA),A)==Matrix{Rational{Int}}(I,2,2)/2
end
@testset "ordinary support and distinct bundle products" begin
    h=HilbertSpace(point_hilbert_model(:spin;dimension=2);algebra=pauli_algebra())
    copy=occurrence(h)
    @test h!=copy && operators(h)!=operators(copy)
    pair=TensorSpace((h,copy));m=space_model(pair)
    @test state_dimension(m)==4
    @test mapcontext(m)==ordinary_tensor_context()
    @test mapcontext(identityoperator(pair))==mapcontext(signature(identityoperator(pair)))==mapcontext(pair)==ordinary_tensor_context()
    @test space_model(pair)==space_model(TensorSpace((copy,h)))
    @test support_model(h)!=space_model(h)
    @test_throws ArgumentError TensorSpace((h,h))
    @test space_model(TensorSpace(()))==tensor_unit_model(ordinary_tensor_context())
    @test collapse_scalars(tr(identityoperator(pair)))==4
    @test partialtrace(identityoperator(pair),(copy,))==2identityoperator(h)
    @test state_dimension(space_model(SectorSpace(pair,:charge)))===nothing
    C=MapContext(:bundles;linear=true,dagger=true,monoidal=true,symmetric=true)
    b=DiscreteBase(1:3)
    B=Bundle(:B,b;fiber_model=FiberModel(2;pairing=:standard),triviality=:trivial,context=C)
    F=fiberwise_tensor(B,B);E=external_tensor(B,B)
    @test F.base==b && fiber_rank(F)==4
    @test length(base_points(E.base))==9 && fiber_rank(E)==4
    @test F==fiberwise_tensor(B,B) && E==external_tensor(B,B)
    @test state_dimension(section_model(F))==12
    @test state_dimension(section_model(E))==36
    other=Bundle(:other,DiscreteBase(1:3);fiber_model=FiberModel(2),triviality=:trivial,context=C)
    @test_throws ArgumentError fiberwise_tensor(B,other)
    weighted=hilbert_sections(B;measure=measure_on(b,CountingMeasure(1:3);weights=(1,2,3)))
    @test_throws ArgumentError dual_model(weighted)
end
