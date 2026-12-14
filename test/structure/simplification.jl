@testset "simplify versus ordered expansion" begin
    H=HilbertSpace(:legacy_simplification)
    A,B=operator(:A,H),operator(:B,H)
    F=AlgebraPresentation(:simplification;generators=(:X,:Y),dagger=true,selfadjoint=(:X,:Y))
    X,Y=values(F.generators);unit=identitymap(F.object)
    for (a,b) in ((A,B),(X,Y))
        square=(a+b)^2
        @test simplify(square)==square
        @test simplify((a+b)*a)==(a+b)*a
        @test expand(square)==expand(a^2+a*b+b*a+b^2)
        grouped=(a*b)*a-a*(b*a)
        @test simplify(grouped).op!==:zero
        @test expand(grouped).op===:zero
        @test simplify(simplify(square))==simplify(square)
        @test signature(simplify(square))==signature(square)
        @test signature(expand(square))==signature(square)
        @test_throws ArgumentError simplify(square;max_passes=0)
        @test_throws ArgumentError simplify(square;max_passes=true)
        @test_throws ArgumentError simplify(square;max_steps=1)
        @test_throws ArgumentError simplify(exp(exp(a));max_depth=1)
        @variables simple_t
        @test simplify(((simple_t+1)^2-simple_t^2-2simple_t-1)*a).op===:zero
    end
    @test !isdefined(SymbolicQuantumTheory,:normalform)
    @test :expand in names(SymbolicQuantumTheory)
    square_relation=AlgebraRelation(X^2,unit)
    swap_relation=AlgebraRelation(Y*X,X*Y+unit)
    P=with_relations(F,(square_relation,swap_relation))
    strategy=RewriteStrategy(P,RelationRewrite(square_relation;leading=X^2),RelationRewrite(swap_relation;leading=Y*X))
    @test simplify(X^2)==X^2
    @test simplify(X^2;strategy)==unit
    @test simplify(X^3;strategy)==X
    @test simplify(Y*X;strategy)==X*Y+unit
    @test simplify(Y^2*X;strategy)==Y^2*X
    @test expand(Y^2*X;strategy)==expand(X*Y^2+2Y)
    @test simplify((X+Y)^2;strategy)==(X+Y)^2
    @test expand((X+Y)^2;strategy)==expand(unit+2X*Y+unit+Y^2)
    @test simplify(Y*X)==Y*X
    @test isempty(F.relations)
    # Whole-node callbacks are useful without first expanding away their pattern.
    square=(X+Y)^2
    whole=RewriteStrategy(F,TrustedRewrite(t->t==square ? unit : nothing))
    @test simplify(square;strategy=whole)==unit
    @test expand(square;strategy=whole)==expand(square)
    other=AlgebraPresentation(:other;generators=(:Z,))
    Z=other.generators.Z
    @test_throws ArgumentError simplify(Z;strategy)
    @test_throws ArgumentError simplify(X;strategy=:invalid)
    @test_throws ArgumentError simplify(A;strategy)
    bad=RewriteStrategy(F,TrustedRewrite(t->Z))
    @test_throws ArgumentError simplify(X;strategy=bad)
    unknown=morphism(:unknown,F.object,F.object)
    bad2=RewriteStrategy(F,TrustedRewrite(t->unknown))
    @test_throws ArgumentError simplify(X;strategy=bad2)
    cycle=RewriteStrategy(F,TrustedRewrite(t->t==X ? Y : t==Y ? X : nothing))
    @test_throws ArgumentError simplify(X;strategy=cycle)
    growing=RewriteStrategy(F,TrustedRewrite(t->t==X ? X+Y : nothing))
    @test_throws ArgumentError simplify(X;strategy=growing,max_passes=2)
    deepening=RewriteStrategy(F,TrustedRewrite(t->t==X ? exp(X) : nothing))
    @test_throws ArgumentError simplify(X;strategy=deepening,max_depth=2)
    # Structural tensor composition is local; it introduces no polynomial expansion.
    C=MapContext(:structural_simplify;linear=true,dagger=true,monoidal=true)
    a,b=MapObject(C,:a),MapObject(C,:b)
    f,g=morphism(:f,a,a),morphism(:g,b,b)
    @test simplify(tensor(f,g)*tensor(f,g))==tensor(f*f,g*g)
    @test simplify(tensor(f+identitymap(a),g))==tensor(f+identitymap(a),g)
    @test expand(tensor(f+identitymap(a),g))==expand(tensor(f,g)+tensor(identitymap(a),g))
    @test simplify(morphism(:rect,a,b)).sig==MorphismSignature(a,b)
end

@testset "factor common scalar and ordered factors" begin
    H=HilbertSpace(:common_factor)
    A,B,C,D=(operator(name,H) for name in (:A,:B,:C,:D))
    @variables a b
    I=identityoperator(H)
    for (input,expected) in (
        (A*B+A*C,A*(B+C)), (B*A+C*A,(B+C)*A),
        (A*B+A,A*(B+I)), (A^2+A*B,A*(A+B)),
        (A*B+A*C+A,A*(B+C+I)),
        ((A*B)*C+(A*B)*D,(A*B)*(C+D)),
        (a*B+a*C,a*(B+C)), ((2//3)*B+(2//3)*C,(2//3)*(B+C)),
        ((1+im)*B+(1+im)*C,(1+im)*(B+C)),
        (a*(B+C),a*(B+C)),
    )
        result=simplify(input)
        @test result==expected
        @test simplify(result)==result
        @test signature(result)==signature(input)
        @test expand(result)==expand(input)
    end
    for value in (A*B+C*A,A*B+B*A,a*B+b*C,A*B+A*C+C*B)
        @test simplify(value)==value
    end
    @test simplify(A-(A+B))==-B
    @test simplify(a*(A+B)+C)==a*(A+B)+C
    factored=simplify(a*A+a*B)
    @test isempty(terms(factored;proportional_to=A))
    @test terms(expand(factored);proportional_to=A)==[a*A]

    ψ,φ=ket(:ψ,H),ket(:φ,H)
    s=ψ'*φ
    @test simplify(s*B+s*C)==s*(B+C)
    @test expand(s*(B+C))==expand(s*B+s*C)

    context=MapContext(:common_factor_maps;linear=true)
    W,X,Y,Z=(MapObject(context,n) for n in (:W,:X,:Y,:Z))
    F,G=morphism(:F,Y,Z),morphism(:G,W,X)
    U,V=morphism(:U,X,Y),morphism(:V,X,Y)
    for (input,expected) in ((F*U+F*V,F*(U+V)),(U*G+V*G,(U+V)*G),
        (a*U+a*V,a*(U+V)))
        result=simplify(input)
        @test result==expected
        @test simplify(result)==result
        @test signature(result)==signature(input)
        @test expand(result)==expand(input)
    end
end
