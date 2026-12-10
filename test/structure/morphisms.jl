@testset "typed morphism kernel" begin
    C=MapContext(:linear;linear=true,dagger=true,monoidal=true)
    A,B,D=(MapObject(C,n) for n in (:A,:B,:D))
    f=morphism(:f,A,B); g=morphism(:g,B,D); h=morphism(:h,D,A)
    @test f isa QExpr
    @test ismorphism(f)
    @test !(A isa SymbolicQuantumTheory.AbstractSpace)
    @test domain(f)==A && codomain(f)==B && mapcontext(f)==C
    @test signature(g*f)==MorphismSignature(A,D)
    @test g*f==compose(g,f)
    @test compose(identitymap(B),f)==f
    @test compose(f,identitymap(A))==f
    @test normalform((h*g)*f)==normalform(h*(g*f))
    @test_throws ArgumentError f*g
    @test_throws ArgumentError f+g
    @test_throws ArgumentError f+zeromap(B,D)
    @test_throws ArgumentError zeromap(B,D)+f
    @test_throws ArgumentError f+1
    @test_throws ArgumentError f*IDENTITY
    @test_throws ArgumentError operator(:legacy,HilbertSpace(:H))*f
    @test f != morphism(:f,A,B)
    twin=MapObject(C,:A)
    @test SymbolicQuantumTheory.structuralkey(identitymap(A)) != SymbolicQuantumTheory.structuralkey(identitymap(twin))
    @test MapObject(C,:A)!=A
    C2=MapContext(:linear;linear=true,dagger=true,monoidal=true)
    @test C!=C2
    @test_throws ArgumentError morphism(:bad,A,MapObject(C2,:A))
    @test_throws ArgumentError f+morphism(:f,MapObject(C2,:A),MapObject(C2,:B))
    @test normalform(g*(f+f)-2*(g*f)).op===:zero
    @test normalform((g+g)*f-2*(g*f)).op===:zero
    @test (g*f)'==f'*g'
    @test f''==f
    @test signature(f')==MorphismSignature(B,A)
    @test (im*f)'==-im*f'
    @test identitymap(A)'==identitymap(A)
    @test zeromap(A,B)'==zeromap(B,A)
    @test_throws ArgumentError tr(identitymap(A))
    @test_throws ArgumentError partialtrace(identitymap(A),())
    @test exp(identitymap(A)).op===:exp
    @test_throws ArgumentError f^2
    @test_throws ArgumentError identitymap(A)^(-1)
    @test scope(g*f)==SymbolicQuantumTheory.morphism_scope(g*f)
    @test Set(scope(g*f))==Set((A,B,D))
    # Merely being a category does not grant addition, zero, dagger or tensor.
    N=MapContext(:sets); X,Y=(MapObject(N,n) for n in (:X,:Y))
    u=morphism(:u,X,Y)
    @test compose(u,identitymap(X))==u
    @test_throws ArgumentError u+u
    @test_throws ArgumentError 1*u
    @test_throws ArgumentError zeromap(X,Y)
    @test_throws ArgumentError adjoint(u)
    @test_throws ArgumentError tensor(X,Y)
    @test_throws ArgumentError tensorunit(N)
    @test normalform(u)==u
    # Strict monoidal convention supplies associativity/unit, not an implicit swap.
    I=tensorunit(C)
    @test tensor(A,I)==A && tensor(I,A)==A
    @test tensor(tensor(A,B),D)==tensor(A,tensor(B,D))
    @test tensor(A,B)!=tensor(B,A)
    E=MapObject(C,:E)
    # All five vertices of the strict associator pentagon have the same object.
    vertices=(tensor(tensor(tensor(A,B),D),E),tensor(tensor(A,tensor(B,D)),E),
        tensor(A,tensor(tensor(B,D),E)),tensor(A,tensor(B,tensor(D,E))),tensor(tensor(A,B),tensor(D,E)))
    @test all(v->v==first(vertices),vertices)
    @test tensor(tensor(A,I),B)==tensor(A,tensor(I,B))
    @test tensor(A,A).factors==(A,A)
    @test domain(tensor(f,g))==tensor(A,B)
    @test tensor(f,identitymap(I))==f
    @test tensor(identitymap(I),f)==f
    @test normalform(tensor(g,h)*tensor(f,g))==normalform(tensor(g*f,h*g))
    @test tensor(f,g)'==tensor(f',g')
    @test normalform(tensor(f+2*f,g))==normalform(3*tensor(f,g))
    @test tensor(tensor(f,g),h)==tensor(f,tensor(g,h))
    @test_throws ArgumentError tensor(A,MapObject(C2,:A))
    @variables t
    @test power_series(t*identitymap(A);parameter=t,order=2)==t*identitymap(A)
    @test differentiate(t*identitymap(A),t)==identitymap(A)
    @test_throws ArgumentError frame_transform(identitymap(A),identitymap(A);time=t,parameter=t,order=1)
    expr=(t*f+f)*(f'*f)
    @test substitute(expr,Dict(t=>2))==(2*f+f)*(f'*f)
    @test_throws ArgumentError substitute(f,Dict(f=>g))
    @test_throws ArgumentError substitute(f,Dict(f=>operator(:old,HilbertSpace(:old))))
    @test_throws ArgumentError substitute(expr,Dict(t=>f))
    before=(hash(expr),expr.args)
    normalform(expr)
    @test before==(hash(expr),expr.args)
    for x in (expr,g*f,f',tensor(f,g),identitymap(A),f)
        @test TermInterface.maketerm(QExpr,TermInterface.operation(x),TermInterface.arguments(x),nothing)==x
    end
    @test occursin("f",repr(f))
    @test occursin("dagger",repr(MIME"text/latex"(),f'))
    @test occursin("otimes",repr(MIME"text/latex"(),tensor(f,g)))
    @test occursin("f",repr(MIME"text/latex"(),QuantumDisplay(f)))
    @test_throws ArgumentError normalform(expr;max_steps=1)
    @test_throws ArgumentError normalform((identitymap(A)+f'*f)^3;max_terms=1)
    @test_throws ArgumentError normalform(expr;max_depth=1)
    @test_throws ArgumentError normalform(expr;max_steps=true)
    @test_throws ArgumentError normalform(expr;extended_algebra=QAlgebraRules())
    @test_throws ArgumentError simplify(expr;extended_algebra=QAlgebraRules())
end
