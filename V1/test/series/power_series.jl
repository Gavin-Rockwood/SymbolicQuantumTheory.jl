import SymbolicQuantumTheory as SQT
struct TestSeriesRule
    value::Int
end
function SQT.series_rule(r::TestSeriesRule,::typeof(tan),args,ctx::SeriesContext)
    [r.value; zeros(Int,ctx.order)]
end
struct BadSeriesRule end
SQT.series_rule(::BadSeriesRule,::typeof(tan),args,ctx::SeriesContext)=[ctx.parameter]
struct DeclineSeriesRule end
struct RetainSelectedCos{T}
    target::T
    calls::Base.RefValue{Int}
end
function SQT.series_rule(r::RetainSelectedCos,::typeof(cos),args,ctx::SeriesContext)
    r.calls[]+=1
    [r.target; fill(zerooperator(signature(r.target)),ctx.order)]
end

@testset "power series" begin
    @variables y a z
    H=HilbertSpace(:series)
    A,B,C,D=(operator(s,H) for s in (:A,:B,:C,:D))
    I=identityoperator(H); Z=zerooperator(H)
    ps(x,n=3;c=0,kw...)=power_series(x;parameter=y,center=c,order=n,kw...)
    eq(a,b)=a isa QExpr ? expand(a-b).op===:zero : isequal(Symbolics.simplify(Symbolics.expand(a-b)),0)
    @test ps(A)===A
    @test ps(z)===z
    @test ps(7)===7
    @test ps(im)===im
    @test isequal(ps(y,0;c=a),a)
    for p in (1,y+z,A,im*y)
        @test_throws ArgumentError power_series(y;parameter=p,order=2)
    end
    for n in (-1,1.5,true)
        @test_throws ArgumentError ps(y,n)
    end
    @test_throws ArgumentError ps(y;c=y+1)
    @test_throws ArgumentError ps(y;c=im)
    poly=(A+y*B)*(C+y*D)
    before=(hash(poly),poly.args)
    @test eq(ps(poly,0),A*C)
    @test eq(ps(poly,1),A*C+y*(A*D+B*C))
    @test eq(ps(poly,2),poly)
    @test eq(ps(poly,1;c=a),(A+a*B)*(C+a*D)+(y-a)*(A*D+B*C+2a*B*D))
    @test (hash(poly),poly.args)==before
    @test eq(ps((A+y*B)^2,1),A^2+y*(A*B+B*A))
    @test eq(ps(1/(1-y)),1+y+y^2+y^3)
    @test eq(ps((1+y)^(-2)),1-2y+3y^2-4y^3)
    @test_throws ArgumentError ps(1/y)
    @test eq(ps(1/(a+y),1),1/a-y/a^2)
    @test signature(ps(y^5*A,2))==signature(A)
    @test ps(y^5*A,2)==Z
    @test eq(ps((A+y^20*B)^100,0),A^100)
    @test eq(ps(exp(y)),1+y+y^2/2+y^3/6)
    @test eq(ps(sin(y)),y-y^3/6)
    @test eq(ps(cos(y)),1-y^2/2)
    @test eq(ps(exp(y+y^2)),1+y+3y^2/2+7y^3/6)
    @test eq(ps(tan(y)),y+y^3/3)
    @test eq(ps(tan(y+y^2)),y+y^2+y^3/3)
    @test eq(ps(tan(y);rules=(DeclineSeriesRule(),)),y+y^3/3)
    @test ps(tan(y);rules=(TestSeriesRule(7),TestSeriesRule(9)))==7
    @test ps(tan(y);rules=(TestSeriesRule(9),))==9
    @test_throws ArgumentError ps(tan(y);rules=(BadSeriesRule(),))
    @test eq(ps(adjoint((1+im*y)*(A+y*B))),adjoint(ps((1+im*y)*(A+y*B))))
    @test ps(exp(A))===exp(A)
    @variables unknown_function(..)
    @test_throws ArgumentError ps(unknown_function(y))
    @test eq(ps(exp(y*A),2),I+y*A+y^2*A^2/2)
    @test eq(ps(exp(y*A),2;c=a),exp(a*A)*(I+(y-a)*A+(y-a)^2*A^2/2))
    @test eq(ps(exp(y*A+y^2*B),2),I+y*A+y^2*(B+A^2/2))
    @test eq(ps(exp(A+y*A),1),exp(A)*(I+y*A))
    @test sin(Z)==Z && cos(Z)==I
    @test_throws ArgumentError cos(ket(:state,H))
    @test substitute(cos(A),Dict(A=>B))==cos(B)
    @test adjoint(sin(A))==sin(adjoint(A))
    @test eq(ps(sin(y*A+y^2*B),3),y*A+y^2*B-y^3*A^3/6)
    @test eq(ps(cos(y*A+y^2*B),4),I-y^2*A^2/2-y^3*(A*B+B*A)/2+y^4*(A^4/24-B^2/2))
    @test eq(power_series(cos(A);order=4),I-A^2/2+A^4/24)
    @test eq(power_series(sin(A+B);order=3),A+B-(A+B)^3/6)
    @test eq(power_series(exp(A);order=2),I+A+A^2/2)
    @test eq(power_series(cos(y^2*A);order=4),I-y^4*A^2/2+y^8*A^4/24)
    @test eq(ps(cos(y^2*A),4),I-y^4*A^2/2)
    @test eq(power_series(cos(y);order=4),1-y^2/2+y^4/24)
    @test_throws ArgumentError power_series(A+B;order=2)
    @test_throws ArgumentError power_series(cos(A);center=1,order=2)
    target=cos(y^2*A)
    outer=(B+C)*target+exp(target)
    local_series=power_series(target;order=4)
    @test power_series(outer;at=target,order=4)==(B+C)*local_series+exp(local_series)
    @test power_series(outer;at=target,parameter=y,order=4)==(B+C)*ps(target,4)+exp(ps(target,4))
    @test power_series(outer;at=D,order=-1)===outer
    @test power_series(target;at=target,order=4)==local_series
    @test eq(power_series(cos(y)*A+exp(y)*B;at=cos(y),order=2),(1-y^2/2)*A+exp(y)*B)
    @test eq(power_series(exp(cos(y));at=cos(y),order=2),exp(1-y^2/2))
    calls=Ref(0)
    @test power_series(outer;at=target,order=4,rules=(RetainSelectedCos(target,calls),))===outer
    @test calls[]==1
    m=CountingMeasure(1:2)
    i=Index(:i,m); q=indexvalue(i)
    bounded=bound_sum(i,cos(q)*A)
    @test isequal(power_series(bounded;at=cos(q),order=2),bound_sum(i,(1-q^2/2)*A))
    scalar_bounded=bound_sum(i,cos(q)+z)
    @test isequal(power_series(scalar_bounded;at=cos(q),order=2),bound_sum(i,1-q^2/2+z))
    @test_throws ArgumentError power_series(bound_sum(i,exp(y)+q);
        at=exp(y),parameter=y,center=q,order=1)
    @test eq(ps(cos(y*A),2;c=a),cos(a*A)-(y-a)*sin(a*A)*A-(y-a)^2*cos(a*A)*A^2/2)
    @test eq(ps(sin(A+y*A),1),sin(A)+y*cos(A)*A)
    @test_throws ArgumentError ps(sin(A+y*B))
    @test_throws ArgumentError ps(cos(A+y*B))
    @test eq(ps(cos(A+y*B),0),cos(A))
    @test eq(differentiate(cos(y*A),y),-A*sin(y*A))
    @test_throws ArgumentError ps(exp(A+y*B))
    @test_throws ArgumentError ps((A+y*B)^(-1))
    @test_throws ArgumentError ps(log(y))
    @test_throws ArgumentError ps(exp(y);max_steps=1)
    @test_throws ArgumentError ps(y,3;max_terms=3)
    @test_throws ArgumentError ps(sin(exp(y));max_depth=1)
    osc=ContinuousSpace(:series_osc)
    @test_throws ArgumentError ps(coherent_state(osc,y))
    gens=modeoperators(H,y)
    @test_throws ArgumentError ps(first(values(gens)))
    @test_throws ArgumentError ps(overlap(coherent_state(osc,y),ket(:unknown,osc)))
    for middle in (B,B+y*C), g in (y*A,y*A+y^2*C)
        expr=exp(g)*middle*exp(-g)
        fast=ps(expr,3)
        slow=SQT._power_series(expr;parameter=y,order=3,optimize=false)
        @test eq(fast,slow)
        @test eq(fast,ps(exp(g)*(middle*exp(-g)),3))
    end
    expr=exp(y*A)*B*exp(-y*A)
    expected=sum(y^n*nested_commutator(A,B,n)/factorial(big(n)) for n in 0:5)
    @test eq(ps(expr,5),expected)
    @test eq(ps(expr,2;c=a),exp(a*A)*(B+(y-a)*commutator(A,B)+(y-a)^2*nested_commutator(A,B,2)/2)*exp(-a*A))
    @test eq(ps(expr,0;c=a),exp(a*A)*B*exp(-a*A))
    @test eq(ps(exp(y*A)*A*exp(-y*A),5),A)
    @test eq(ps(exp(y*A)*B*exp(y*A),2),SQT._power_series(exp(y*A)*B*exp(y*A);parameter=y,order=2,optimize=false))
    @test eq(ps(exp(-y*A)*ps(expr,3)*exp(y*A),3),B)
    herm=operator(:herm,H;hermitian=true)
    anti=im*operator(:other_hermitian,H;hermitian=true)
    hp=ps(exp(y*anti)*herm*exp(-y*anti),3)
    @test eq(adjoint(hp),hp)
end

@testset "series matrix oracle and extension validation" begin
    @variables y a
    H=HilbertSpace(:matrix_series)
    A,B=operator(:A,H),operator(:B,H)
    eye=ComplexF64[1 0;0 1]
    matrices=Dict(A=>ComplexF64[0 1;-1 0],B=>ComplexF64[1 0.2im;-0.2im -1])
    function mv(x,t)
        x isa QExpr || return ComplexF64(Symbolics.value(Symbolics.substitute(x,Dict(y=>t,a=>0.3);fold=Val(true))))
        haskey(matrices,x) && return matrices[x]
        x.op===:zero && return zero(eye)
        x.op===:identity && return eye
        x.op===:scale && return mv(x.args[1],t)*mv(x.args[2],t)
        x.op===:add && return sum(mv(v,t) for v in x.args)
        x.op===:mul && return mv(x.args[1],t)*mv(x.args[2],t)
        x.op===:power && return mv(x.args[1],t)^x.args[2]
        x.op===:exp && return exp(mv(only(x.args),t))
        error("unhandled oracle node")
    end
    for (expr,center) in ((exp(y*A+y^2*B),0),(exp(y*A)*B*exp(-y*A),0),
                          (exp(y*A)*B*exp(-y*A),a))
        p=power_series(expr;parameter=y,center,order=4)
        for offset in (0.01,0.005)
            t=(center===a ? 0.3 : 0.0)+offset
            @test isapprox(mv(expr,t),mv(p,t);atol=2e-9,rtol=0)
        end
    end
    # A conjugation inside a longer word, with arbitrary association.
    expr=(B*exp(y*A))*(B*(exp(-y*A)*A))
    p=power_series(expr;parameter=y,order=2)
    q=SQT._power_series(expr;parameter=y,order=2,optimize=false)
    @test expand(p-q).op===:zero
    # Different supports, including commutators that become typed zero.
    K=HilbertSpace(:other_series)
    C=operator(:C,K)
    p=power_series(exp(y*A)*C*exp(-y*A);parameter=y,order=3)
    @test signature(p)==signature(A*C)
    unmatched=exp(y*A)*B*exp(y*C)
    @test expand(power_series(unmatched;parameter=y,order=2)-
        SQT._power_series(unmatched;parameter=y,order=2,optimize=false)).op===:zero
    @test expand(p-expand(C;space=(H,K))).op===:zero
    @test_throws ArgumentError power_series(abs(y);parameter=y,order=2)
    @test_throws ArgumentError power_series(sqrt(y);parameter=y,order=2)
end

struct WrongSignatureSeriesRule
    replacement::QExpr
end
SQT.series_rule(r::WrongSignatureSeriesRule,::typeof(exp),args,ctx::SeriesContext)=
    Any[r.replacement for _ in 0:ctx.order]
struct ParameterSeriesRule end
SQT.series_rule(::ParameterSeriesRule,::typeof(tan),args,ctx::SeriesContext)=
    Any[ctx.parameter for _ in 0:ctx.order]

@testset "series dependency and internal differentiation" begin
    @variables y a
    H,K=HilbertSpace(:derivative_series),HilbertSpace(:wrong_signature)
    A,B=operator(:A,H),operator(:B,H)
    ctx=SeriesContext(y,0,2,(),100000,10000,256,0,0,Dict{Any,Vector{Any}}(),true)
    @test expand(SQT.ordered_derivative((A+y*B)^2,ctx)-
        (B*(A+y*B)+(A+y*B)*B)).op===:zero
    @test expand(SQT.ordered_derivative(adjoint((1+im*y)*A),ctx)+im*adjoint(A)).op===:zero
    @test_throws ArgumentError SQT.ordered_derivative(exp(A+y*B),ctx)
    @test_throws ArgumentError power_series(exp(y*A);parameter=y,order=2,
        rules=(WrongSignatureSeriesRule(operator(:K,K)),))
    @test_throws ArgumentError power_series(tan(y);parameter=y,order=2,rules=(ParameterSeriesRule(),))
    idx=Index(:j,CountingMeasure((y,1)))
    @test_throws ArgumentError power_series(bound_sum(idx,A);parameter=y,order=1)
    @test_throws ArgumentError power_series(bound_sum(idx,1);parameter=y,order=1)
    @test power_series(exp(y);parameter=y,order=3) isa Num
    @test isequal(power_series(exp(y);parameter=y,order=3),1+y+(1//2)*y^2+(1//6)*y^3)
    @test_throws ArgumentError power_series(y;parameter=y,center=Inf,order=1)
end
