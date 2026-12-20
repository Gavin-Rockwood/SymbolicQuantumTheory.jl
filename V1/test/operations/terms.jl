@testset "select complete proportional terms" begin
    H=HilbertSpace(:proportional_terms)
    N,A=(operator(name,H) for name in (:N,:A))
    Id=identityoperator(H)
    @variables α β γ δ
    expr=α*N+β*N^2+γ*A+δ*Id
    @test terms===Symbolics.terms
    @test terms(expr)==collect(expr.args)
    @test terms(expr;proportional_to=N)==[α*N]
    @test only(terms(expr;proportional_to=N))===only(t for t in expr.args if t==α*N)
    @test terms(expr;proportional_to=N^2)==[β*N^2]
    @test terms(expr;proportional_to=Id)==[δ*Id]
    @test terms(N;proportional_to=N)==[N]
    @test terms((1+2im)*N;proportional_to=N)==[(1+2im)*N]
    @test terms(α*N+β*N;proportional_to=N)==[(α+β)*N]
    @test isempty(terms(cos(N)+N^2+A*N;proportional_to=N))
    @test terms(α*(A*N)+N;proportional_to=A*N)==[α*(A*N)]
    @test isempty(terms(α*(A+N);proportional_to=N))
    @test terms(expand(α*(A+N));proportional_to=N)==[α*N]
    @test terms(α*(A+N);proportional_to=A+N)==[α*(A+N)]
    @test isempty(terms(N-N;proportional_to=N))
    @test isempty(terms(expr;proportional_to=operator(:N,HilbertSpace(:other_proportional))))

    ψ,ϕ=ket(:ψ,H),ket(:ϕ,H)
    c=overlap(ψ,ϕ)
    central=2*(c*N)
    @test terms(central+N^2;proportional_to=N)==[central]
    @test isempty(terms(c*(N+A);proportional_to=N))
    @test_throws ArgumentError terms(expr;proportional_to=zerooperator(H))
    @test_throws ArgumentError terms(expr;proportional_to=ϕ)
    @test_throws ArgumentError terms(expr;proportional_to=c)
    @test_throws ArgumentError terms(expr;proportional_to=2N)
    @test_throws ArgumentError terms(expr;proportional_to=α*N)
    @test_throws ArgumentError terms(expr;proportional_to=α)

    context=MapContext(:proportional_maps;linear=true)
    X,Y=MapObject(context,:X),MapObject(context,:Y)
    F,G=morphism(:F,X,Y),morphism(:G,X,Y)
    other=morphism(:F,Y,X)
    @test terms(α*F+β*G;proportional_to=F)==[α*F]
    @test isempty(terms(α*F+β*G;proportional_to=other))
    @test isempty(terms(F-F;proportional_to=F))
    @test isempty(terms(expr;proportional_to=F))
end

@testset "stored term coefficients" begin
    H=HilbertSpace(:stored_coefficients)
    A,N=(operator(name,H) for name in (:A,:N))
    @variables α β
    @test isequal(coefficient(α*N),α)
    @test coefficient((2+3im)*N)==2+3im
    @test coefficient(A*N)==1
    @test coefficient(N)==1
    @test coefficient(identityoperator(H))==1
    @test coefficient(zerooperator(H))==0
    @test coefficient(0)==0
    @test coefficient(2//3)==2//3
    @test isequal(coefficient(α),α)
    @test isequal(coefficient(α*(A+N)),α)
    @test isequal(coefficient(2*(α*N)),2α)
    @test_throws ArgumentError coefficient(A+N)
    expr=α*N+β*N^2
    @test isequal(coefficient.(terms(expr;proportional_to=N)),[α])

    ψ,ϕ=ket(:ψ,H),ket(:ϕ,H)
    c=overlap(ψ,ϕ)
    @test coefficient(c)===c
    scalar_sum=c+overlap(ϕ,ψ)
    @test coefficient(scalar_sum)===scalar_sum
    @test coefficient(c*N)===c
    term=2*(c*N)
    before=(hash(term),term.args,signature(term))
    @test coefficient(term)==2c
    @test (hash(term),term.args,signature(term))==before
    @test coefficient(c*(A+N))===c

    ctx=MapContext(:stored_map_coefficient;linear=true)
    X,Y=MapObject(ctx,:X),MapObject(ctx,:Y)
    F,G=morphism(:F,X,Y),morphism(:G,X,Y)
    @test isequal(coefficient(α*F),α)
    @test coefficient(F)==1
    @test coefficient(F-F)==0
    @test_throws ArgumentError coefficient(F+G)
end
