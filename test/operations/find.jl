@testset "expression search" begin
    H=HilbertSpace(:search)
    X,Y,Z=(operator(name,H) for name in (:X,:Y,:Z))
    forward=cos(X*Y)
    backward=cos(Y*X)
    grouped=cos(X*(Y*Z))
    left_grouped=cos((X*Y)*Z)

    expr=forward*exp(backward*forward)
    @test find(expr,cos)==[forward,backward]
    @test find(cos(sin(X)),sin)==[sin(X)]
    @test find(cos(exp(X)),exp)==[exp(X)]
    @test find(grouped,*)==[X*(Y*Z),Y*Z]
    @test isempty(find(expr,sin))
    @test isempty(find(X,cos))
    @test find(expr,@pattern(cos(*)))==[forward,backward]
    @test find(expr,@pattern(cos(X * _)))==[forward]
    @test find(expr,forward)==[forward]
    @test find(expr,@pattern(sin(*)))==[]
    @test find(cos(forward),@pattern(cos(~arg)))==[cos(forward),forward]
    @test find(grouped*left_grouped,@pattern(cos(X * ~~rest)))==[grouped]
    @test find(grouped*left_grouped,@pattern(cos((X * _) * _)))==[left_grouped]
    @test find(cos(X*Y),@pattern(cos(_ * _)))==[forward]
    @test find(expr,@rule(cos(~a) => false))==[forward,backward]
    @test find(forward,@rule(cos(~a) => ~a))==[forward]
    @test find(expr,@rule(cos(~a) => nothing))==[]
    @test find(cos(exp(X)),@pattern(exp(*)))==[exp(X)]

    @variables x y z
    call=cos(x*y*z)
    scalar=exp(call)
    @test isequal(find(scalar,cos),[call])
    @test isequal(find(scalar,@pattern(cos(x * ~~rest))),[call])
    @test isequal(find(exp(cos(x)),cos(x)),[cos(x)])
    @test isequal(find(exp(cos(x))*X,@pattern(cos(*))),[cos(x)])
    @test isequal(find(complex(cos(x),sin(y)),@pattern(cos(*))),[cos(x)])
    @test find(cos(X)+cos(Y),@pattern(cos(_)))==find(cos(X)+cos(Y),@rule(cos(~a)=>true))
    found=only(find(exp(cos(X)),@pattern(cos(*))))
    @test power_series(exp(cos(X));at=found,order=2)==exp(identityoperator(H)-X^2/2)
end

@testset "find returns structurally distinct matches" begin
    H=HilbertSpace(:unique_search)
    n,φ=(operator(name,H) for name in (:n,:φ))
    @variables E_C E_J x
    call=cos(φ)
    hamiltonian=4E_C*n^2 - E_J*call + call^2
    @test find(hamiltonian,cos(@...))==[call]
    @test find(hamiltonian,cos)==[call]
    @test find(hamiltonian,call)==[call]
    selected=only(find(hamiltonian,cos(@...)))
    polynomial=power_series(call;order=4)
    @test power_series(hamiltonian;at=selected,order=4)==4E_C*n^2-E_J*polynomial+polynomial^2

    scalar_call=cos(x)
    @test isequal(find(-E_J*scalar_call+scalar_call^2,cos(@...)),[scalar_call])

    coefficient=BigFloat("1.2")
    first_call=cos(coefficient*φ)
    repeated=cos(deepcopy(coefficient)*φ)
    @test first_call!==repeated && isequal(first_call,repeated)
    @test only(find(first_call*exp(repeated),cos))===first_call

    other=cos(operator(:φ,HilbertSpace(:other_search)))
    @test signature(call)!=signature(other)
    @test find(call*exp(other),cos)==[call,other]
end

@testset "standalone wildcard patterns" begin
    H=HilbertSpace(:wildcard_search)
    X,Y,Z=(operator(name,H) for name in (:X,:Y,:Z))
    forward,backward=cos(X*Y),cos(Y*X)
    expr=forward*exp(backward*forward)
    @test find(expr,cos(@...))==[forward,backward]
    @test find(expr,cos(X * @...))==[forward]
    @test find(expr,cos((@...) * X))==[backward]
    @test find(expr,cos((@...) * @...))==[forward,backward]
    hole=@...
    @test find(expr,cos(hole*hole))==[forward,backward]
    @test find(cos(forward),cos(@...))==[cos(forward),forward]
    @test isempty(find(X,sin(@...)))
    @test find(X,@...)==[X]

    left,right=cos((X*Y)*Z),cos(X*(Y*Z))
    @test find(left*right,cos(X * Y * @...))==[left]
    @test find(left*right,cos(X * (Y * @...)))==[right]
    @test find(exp(cos(X+Y)),exp(cos((@...) + @...)))==[exp(cos(X+Y))]
    @test find(sin(X^2),sin((@...)^2))==[sin(X^2)]
    @test find(cos(X'),cos((@...)'))==[cos(X')]

    @variables x y
    scaled=2x*Z+Z^2
    term=only(find(scaled,@...() * Z))
    @test isequal(TermInterface.arguments(term),(2x,Z))
    @test isempty(find(scaled,Z * @...))

    scalar=cos(x*y)
    @test isequal(find(exp(scalar),cos(x * @...)),[scalar])
    @test isequal(find(scalar*X,cos(@...)),[scalar])
    selected=only(find(exp(cos(X)),cos(@...)))
    @test power_series(exp(cos(X));at=selected,order=2)==exp(identityoperator(H)-X^2/2)

    context=MapContext(:wildcard_tensor;linear=true,dagger=true,monoidal=true)
    A,B=MapObject(context,:A),MapObject(context,:B)
    M,N=morphism(:M,A,A),morphism(:N,B,B)
    @test find(tensor(M,N),tensor(M,@...))==[tensor(M,N)]
end
