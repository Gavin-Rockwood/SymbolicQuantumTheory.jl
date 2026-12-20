@testset "exact radicals with local positivity assumptions" begin
    scalar(value;positive=())=simplify(value;rewriter=radical_rules(;positive),simplify_fractions=false)
    @variables E_C E_J x y f(..)
    r=sqrt(2E_C/E_J)
    original=(4E_C-(1//2)*E_C*r)/r
    split=4E_C/r-E_C/2
    alternate=(-E_C^2+2E_C*E_J*r+E_J^2*r^3)/(2E_C)
    expected=2sqrt(2E_C*E_J)-E_C/2
    kw=(;positive=(E_C,E_J))
    @test isequal(scalar(original),split)
    @test isequal(scalar(original;positive=(E_C,)),split)
    for value in (original,alternate)
        compact=scalar(value;kw...)
        @test isequal(Symbolics.simplify(compact-expected),0)
        @test !has_floating_coefficient(compact)
        @test isequal(scalar(compact;kw...),compact)
        @test isequal(Symbolics.simplify(scalar(value;positive=:all)-expected),0)
    end
    @test isequal(scalar(original),split)
    @test isequal(scalar(y*sqrt(x/y);positive=:all),sqrt(x*y))
    @test isequal(scalar(y*sqrt(f(x)/y);positive=:all),y*sqrt(f(x)/y))
    @test isequal(scalar(sqrt(x^2)),abs(x))
    @test isequal(scalar(sqrt(x^2);positive=(x,)),x)
    @test isequal(scalar(1/sqrt(x/y)),1/sqrt(x/y))
    @test isequal(scalar(1/sqrt(x/y);positive=(x,y)),sqrt(x*y)/x)
    @test isequal(scalar((2x/y)^(1//4);positive=:all),(2x/y)^(1//4))
    @test !has_floating_coefficient(scalar((2//3)*sqrt(x)^3))
    @test isequal(scalar(-sqrt(x/y)*y),-sqrt(x/y)*y)
    root2=sqrt(Symbolics.Num(2))
    for (c,want) in (((root2/2+1/root2)/root2,1),((-root2/2+1/root2)/root2,0))
        value=scalar(c)
        @test isequal(value,want)
        @test !has_floating_coefficient(value)
    end
    val=complex(original,(1//3)*x)
    @test isequal(Symbolics.simplify(real(scalar(val;kw...))-expected),0)
    @test isequal(imag(scalar(val;kw...)),(1//3)*x)
    @test_throws ArgumentError scalar(original;positive=(im*x,))
    @test_throws ArgumentError scalar(original;positive=(x,-x))
    @test_throws ArgumentError scalar(original;positive=(0,))
    @test_throws ArgumentError scalar(original;positive=[x])
    @test_throws ArgumentError scalar(original;positive=:unknown)

    H=HilbertSpace(:radical_coefficient)
    N,A=(operator(name,H) for name in (:N,:A))
    @test isequal(Symbolics.simplify(coefficient(simplify(original*N;kw...))-expected),0)
    @test isequal(coefficient(simplify(original*N)),split)
    @test simplify((N+A)*N;positive=:all)==(N+A)*N
    @test_throws ArgumentError simplify(original*N;positive=:all,max_steps=1)

    context=MapContext(:radical_maps;linear=true,dagger=true)
    X=MapObject(context,:X)
    M=morphism(:M,X,X)
    @test isequal(Symbolics.simplify(coefficient(simplify(original*M;kw...))-expected),0)
    direct=Symbolics.simplify(original;rewriter=radical_rules(;kw...),simplify_fractions=false)
    @test isequal(Symbolics.simplify(direct-expected),0)
    @test !has_floating_coefficient(direct)
end

@testset "exact numeric square factors" begin
    @variables x y
    kw=(;rewriter=radical_rules(),simplify_fractions=false)
    for (input,expected) in (
        (sqrt(8x*y),2sqrt(2x*y)),
        (sqrt(18x*y),3sqrt(2x*y)),
        (sqrt(72x*y),6sqrt(2x*y)),
        (sqrt((8//9)*x*y),(2//3)*sqrt(2x*y)),
        (sqrt((1//9)*x*y),(1//3)*sqrt(x*y)),
        (sqrt(Num(8)),2sqrt(Num(2))),
        (sqrt(-8x*y),sqrt(-8x*y)),
        (sqrt((2//3)*x*y),sqrt((2//3)*x*y)),
        (sqrt((big(1009)^2)*x*y),1009sqrt(x*y)),
    )
        result=simplify(input;kw...)
        @test isequal(result,expected)
        @test isequal(simplify(result;kw...),result)
        @test !has_floating_coefficient(result)
    end

    q=ContinuousSpace(:radical_energy)
    n=operators(q).n
    state=fock_state(q,1)
    H=(2sqrt(2x*y)-x/2)*n-(x/2)*n^2
    energy=collapse_scalars(simplify(state'*H*state))
    ω=sqrt(8x*y)-x
    @test isequal(simplify(energy-ω;kw...),0)
    @test isequal(coefficient(simplify(sqrt(8x*y)*n)),2sqrt(2x*y))
end

@testset "shared Symbolics simplify generic" begin
    @test simplify === Symbolics.simplify === SymbolicQuantumTheory.simplify
    @variables x y a b
    @test isequal(simplify((x+y)^2;expand=true),x^2+2x*y+y^2)
    @test isequal(simplify((x+y)^2;expand=false),(x+y)^2)
    radical=(2x/y)^(1//4)
    @test isequal(simplify(radical;simplify_fractions=false),radical)
    @test has_floating_coefficient(simplify(radical;simplify_fractions=true))
    H=HilbertSpace(:scalar_simplification_keywords)
    N,A=(operator(name,H) for name in (:N,:A))
    @test simplify((N+A)*N)==(N+A)*N
    @test isequal(coefficient(simplify(radical*N;simplify_fractions=true)),radical)
    quotient=(x-y^a)/y^b
    @test isequal(coefficient(simplify(quotient*N)),x/y^b-y^(a-b))
    @test isequal(coefficient(simplify(quotient*N;simplify_fractions=false)),quotient)
end

@testset "split scalar quotients when a term cancels" begin
    scalar(value;positive=())=simplify(value;rewriter=radical_rules(;positive),simplify_fractions=false)
    @variables a b x y
    r=sqrt(x/y)
    original=(a*x-b*x*r)/r
    split=a*x/r-b*x
    @test isequal(scalar(original),split)
    @test isequal(scalar(split),split)
    @test isequal(scalar(original;positive=(x,y)),a*sqrt(x*y)-b*x)
    @test !has_floating_coefficient(scalar(original;positive=(x,y)))
    @test isequal(scalar((a*x+b)/r),(a*x+b)/r)
    kw=(;rewriter=radical_rules(),simplify_fractions=false)
    for (input,want) in (((x-y^a)/y^b,x/y^b-y^(a-b)),
        ((x-y^a)/y^a,x/y^a-1), ((x-y^(a+1))/y^a,x/y^a-y))
        value=scalar(input)
        @test isequal(value,want)
        @test isequal(scalar(value),value)
        @test !has_floating_coefficient(value)
        direct=Symbolics.simplify(input;kw...)
        @test isequal(direct,value)
        @test isequal(Symbolics.simplify(direct;kw...),direct)
    end
end

@testset "same-base scalar power cancellation" begin
    scalar(value;positive=())=simplify(value;rewriter=radical_rules(;positive),simplify_fractions=false)
    @variables x y m n
    for (input,expected) in (
        (x^m/x^n,x^(m-n)), (x^(2m+1)/x^m,x^(m+1)),
        (x^m/x,x^(m-1)), (x/x^m,x^(1-m)),
        (x^(3//2)/sqrt(x),x), (sqrt(x)/x^(3//2),1/x),
        (3*x^(2m+1)/(2x^m),(3//2)*x^(m+1)),
        (x^m*y^2/(x^n*y^3),x^(m-n)/y), (x^3/x^(-2),x^5))
        result=scalar(input)
        @test isequal(result,expected) || isequal(Symbolics.simplify(result-expected),0)
        @test !has_floating_coefficient(result)
        @test isequal(scalar(result),result)
    end
    @test isequal(scalar(x^m/y^n),x^m/y^n)
    base=2x/y
    held=scalar(base^(m+1//4)/base^m)
    @test isequal(held,base^(1//4))
    @test !has_floating_coefficient(held)
    @test isequal(scalar(sqrt(x^2)),abs(x))
    @test isequal(Symbolics.simplify(x^(2m+1)/x^m;
        rewriter=radical_rules(),simplify_fractions=false),x^(m+1))
    A=operator(:A,HilbertSpace(:same_base_coefficients))
    @test isequal(coefficient(simplify((x^(2m+1)/x^m)*A)),x^(m+1))
end
