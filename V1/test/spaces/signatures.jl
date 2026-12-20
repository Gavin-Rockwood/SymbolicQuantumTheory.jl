@testset "spaces and grouped boundaries" begin
 x=HilbertSpace(:x); y=HilbertSpace(:y); z=HilbertSpace(:z); w=HilbertSpace(:w)
 @test x != HilbertSpace(:x)
 @test Signature((x,y),(z,)) == Signature((y,x),(z,))
 @test_throws ArgumentError Signature((x,x),())
 b=Bundle(:b,DiscreteBase(1:3)); @test fiber(b,1)==fiber(b,1)
 @test fiber(b,1)!=fiber(Bundle(:b,DiscreteBase(1:3)),1)
 A=operator(:A; inputs=y, outputs=z); B=operator(:B;inputs=x,outputs=y); C=operator(:C;inputs=w,outputs=y)
 @test signature((A*B)*C)==Signature((z,y),(x,w))
 @test_throws ArgumentError A*(B*C)
 k=ket(:k,x); l=ket(:l,y)
 @test signature(k*l)==Signature((x,y),())
 @test signature(adjoint(k)*(k*l))==Signature(y,())
 @test_throws ArgumentError A*k
 @test isequal(TermInterface.maketerm(QExpr,TermInterface.operation(A*B),TermInterface.arguments(A*B),nothing),A*B)
 @test !TermInterface.iscall(A)
 @test TermInterface.maketerm(QExpr,TermInterface.head(A),TermInterface.children(A),nothing)==A
 @test TensorSpace((x,y))==TensorSpace([y,x])
 @test TensorSpace((x,TensorSpace((y,z))))==TensorSpace((z,y,x))
end
