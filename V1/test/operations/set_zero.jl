@testset "set selected subexpressions to zero" begin
    H=HilbertSpace(:zero_selection)
    A=operator(:A,H;invertible=true)
    B,C=(operator(name,H) for name in (:B,:C))
    Z=zerooperator(H)
    @variables x y z

    expr=(B+C)*(A^2+A^3+B)
    @test set_zero(expr,A^2,A^3)==(B+C)*B
    @test set_zero(expr,A;order=2)==(B+C)*B
    @test set_zero(expr,A^2)==(B+C)*(A^3+B)
    @test set_zero(expr,C^2)===expr
    @test set_zero(A^2,A^2)==Z
    @test set_zero(A*A',A^2)==A*A'
    @test set_zero(A*B*A,A;order=2)==A*B*A
    @test set_zero(A+A^2+A^3+A^4+B,A;order=3)==A+A^2+B
    @test set_zero(A+A^2+A^(-1),A;order=1)==A^(-1)
    @test set_zero(B+A^2+(A')^3,A,A';order=2)==B
    @test set_zero((A+B)^3,A+B;order=2)==Z
    @test set_zero((A+B)^3,A;order=2)==(A+B)^3

    @test isequal(set_zero(x+x^2+x^4+y,x;order=3),x+x^2+y)
    @test isequal(set_zero(z*x^3+y,x;order=2),y)
    @test isequal(set_zero(x+x^(1//2)+x^(-2),x;order=1),x^(1//2)+x^(-2))
    @test isequal(set_zero(1/x+x,x;order=1),1/x)
    @test isequal(set_zero(2/x^2+x^2,x;order=2),2/x^2)
    @test isequal(set_zero(y/x^2+x^2,x;order=2),y/x^2)
    @test isequal(set_zero(y^2/x^2+z,x,y;order=2),z)
    @test isequal(set_zero(x^2+y,x^2),y)
    @test set_zero(x*A+y*B,x,B)==Z
    @test set_zero(x^2*A+y*B,x;order=2)==y*B

    ctx=MapContext(:typed_zero_selection;linear=true,dagger=true)
    X,Y=MapObject(ctx,:X),MapObject(ctx,:Y)
    F=morphism(:F,X,Y)
    M=morphism(:M,X,X)
    @test set_zero(F,F)==zerooperator(signature(F))
    @test set_zero(F*M^2,M;order=2)==zerooperator(signature(F))

    m=CountingMeasure(1:2)
    i=Index(:i,m); q=indexvalue(i)
    bounded=bound_sum(i,(q^2+x^2)*A)
    @test set_zero(bounded,q;order=2)===bounded
    @test set_zero(bounded,q,x;order=2)==bound_sum(i,q^2*A)
    @test isequal(set_zero(bound_sum(i,q^2+x^2),q,x;order=2),bound_sum(i,q^2))

    osc=operators(ContinuousSpace(:zero_oscillator))
    a,ad,n=osc.a,osc.adag,osc.n
    normal=expand((a+ad)^4)
    @test set_zero(normal,a,ad;order=2)==set_zero(normal,a^2,ad^2,a^4,ad^4)
    @test set_zero(n+n^2+a^3+ad^3,a,ad;order=2)==n+n^2

    @test_throws ArgumentError set_zero(A)
    @test_throws ArgumentError set_zero(A,:unknown)
    for order in (0,-1,2.0,true)
        @test_throws ArgumentError set_zero(A,A;order)
    end
end
