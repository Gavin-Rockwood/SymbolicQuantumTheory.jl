@testset "commutators and analytic identities" begin
    H,K = HilbertSpace(:H),HilbertSpace(:K)
    A,B,C = (operator(s,H) for s in (:A,:B,:C))
    D = operator(:D,K)
    I = identityoperator(H)
    Z = zerooperator(H)
    @test commutator(A,A) == Z
    @test commutator(A,I) == Z
    @test normalform(commutator(A,B)+commutator(B,A)) == Z
    @test commutator(A,B*C) == normalform(commutator(A,B)*C+B*commutator(A,C))
    @test commutator(A*B,C) == normalform(A*commutator(B,C)+commutator(A,C)*B)
    @test normalform(commutator(A,commutator(B,C))+commutator(B,commutator(C,A))+
        commutator(C,commutator(A,B))) == Z
    @test normalform(adjoint(commutator(A,B))) == commutator(adjoint(B),adjoint(A))
    @test anticommutator(A,A) == 2*A^2
    @test commutator(A,D) == zerooperator((H,K))
    @test commutator(A,A;space=(H,K)) == zerooperator((H,K))
    @test nested_commutator(A,B,0) == B
    @test nested_commutator(A,B,2) == normalform(A^2*B-2*A*B*A+B*A^2)
    @test nested_commutator(A,D,0) == normalform(D;space=(H,K))
    @test nested_commutator(A,D,3) == zerooperator((H,K))
    @test_throws ArgumentError nested_commutator(A,B,-1)
    @test_throws ArgumentError commutator(A,ket(:ψ,H))
    @test_throws ArgumentError commutator(A,D;space=H)
    @variables α β
    @test commutator(α*A+β*B,C) == normalform(α*commutator(A,C)+β*commutator(B,C))
    o = operators(ContinuousSpace(:oscillator))
    Io = identityoperator(o.a.sig.left)
    @test commutator(o.a,o.adag) == Io
    @test commutator(o.x,o.p) == im*Io
    @test commutator(o.n,o.a) == -o.a
    @test commutator(o.a^2,o.adag^2) == normalform(4*o.n+2*Io)
    @test commutator(o.n,o.adag*o.a) == zerooperator(o.n.sig.left)
    for n in 1:5
        @test commutator(o.a,o.adag^n) == n*o.adag^(n-1)
        @test nested_commutator(o.n,o.a,n) == (-1)^n*o.a
    end
    σ = operators(HilbertSpace(:spin;algebra=pauli_algebra()))
    @test commutator(σ.sx,σ.sy) == 2im*σ.sz
    @test anticommutator(σ.sx,σ.sy) == zerooperator(σ.sx.sig.left)
    @test nested_commutator(σ.sz,σ.sx,2) == 4*σ.sx
    J = operators(HilbertSpace(:angular;algebra=angular_momentum_algebra()))
    @test commutator(J.Jz,J.Jplus) == hbar*J.Jplus
    @test commutator(J.Jplus,J.Jminus) == 2*hbar*J.Jz

    # Independent numerical oracle for generic, genuinely noncommuting operators.
    matrices=Dict(A=>ComplexF64[1 2im;3 4], B=>ComplexF64[0 1;2im -1], C=>ComplexF64[2 0;1 3])
    eye=ComplexF64[1 0;0 1]
    function matrix_value(x)
        haskey(matrices,x) && return matrices[x]
        x.op in (:identity,:globalidentity) && return eye
        x.op===:zero && return zero(eye)
        x.op===:scale && return x.args[1]*matrix_value(x.args[2])
        x.op===:add && return sum(matrix_value(a) for a in x.args)
        x.op===:mul && return matrix_value(x.args[1])*matrix_value(x.args[2])
        x.op===:power && return matrix_value(x.args[1])^x.args[2]
        error("unsupported test expression")
    end
    expr=(A+2*B)^3*C-A*(B*C)
    @test matrix_value(normalform(expr)) ≈ matrix_value(expr)
    expected=matrices[B]
    for n in 0:4
        @test matrix_value(nested_commutator(A,B,n)) ≈ expected
        expected=matrices[A]*expected-expected*matrices[A]
    end
end
