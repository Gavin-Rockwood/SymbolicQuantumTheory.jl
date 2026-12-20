@testset "formal indices and capture avoidance" begin
 H=FockSpace(HilbertSpace(:one)); m=CountingMeasure(1:3); i=Index(:i,m); j=Index(:i,m)
 @test i!=j
 @test delta(1,2,m)==0
 @test delta(1,1,m)==1
 @test !isequal(delta(i,j),0)
 @test delta(i,i)==1
 c=ContinuousMeasure(:dx); x=Index(:x,c)
 @test !isequal(delta(x,x),1)
 a=modeoperators(H,i).a
 s=bound_sum(i,a)
 @test s.op===:bound
 @test expand_finite(s)==foldl(+,(modeoperators(H,k).a for k in 1:3))
 @test substitute(s,Dict(indexvalue(i)=>2))==s
 @test !isequal(substitute(bound_sum(i,indexvalue(j)*a),Dict(indexvalue(j)=>indexvalue(i))),bound_sum(i,indexvalue(i)*a))
 scalar_sum=bound_sum(i,indexvalue(i)^2)
 @test isequal(expand_finite(scalar_sum),14)
 @variables free
 renamed=substitute(bound_sum(i,free+indexvalue(i)),Dict(free=>indexvalue(i)))
 @test isequal(Symbolics.simplify(expand_finite(renamed)-(3indexvalue(i)+6)),0)
 other=modeoperators(H,j).a
 captured=substitute(bound_sum(i,other),Dict(other=>a))
 @test captured.args[1]!=i
 @test expand_finite(captured)==3a
 @test_throws ArgumentError expand_finite(bound_integral(x,modeoperators(H,x).a))
 ai=modeoperators(H,i); aj=modeoperators(H,j)
 @test simplify(ai.a*aj.adag)==aj.adag*ai.a+delta(i,j)*identityoperator(H)
 @test signature(ai.a)==Signature(H,H)
 ax=modeoperators(H,x)
 @test simplify(ax.a*ax.adag)==ax.n+delta(x,x)*identityoperator(H)
 @test simplify(ai.a*ai.adag)==ai.n+identityoperator(H)
end
