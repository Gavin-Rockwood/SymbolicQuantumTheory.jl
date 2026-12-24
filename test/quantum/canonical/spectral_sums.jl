using Symbolics: @variables

@testset "Indexed eigenlaws use the operator's own scope" begin
    @variables n m j k E ω
    @algebra EigenModel begin
        @hermitian H K
        @operator A
        @basis level(i ∈ ℕ₀) begin
            @eigen H
            @eigen K
        end
        @eigenfamily partial(i ∈ ℕ₀) begin
            @eigen H
        end
    end
    model = EigenModel(:left)
    H = model.H
    named = eigenket(:ψ, H)
    @test satisfies(named, Nonzero())
    @test !(squared_norm(named) isa Number)
    @test simplify(H * named) == eigenvalue(H, named) * named
    @test isequal(eigenvalue(H, named), eigenvalue(H, eigenket(:ψ, H)))
    @test !isequal(eigenvalue(H, named), eigenvalue(model.K, eigenket(:ψ, model.K)))
    @test_throws ArgumentError eigenvalue(H, ket(:unspecified, model.space))
    @test eigenvalue(H, eigenket(:ground, H, 0)) == 0
    @test_throws ArgumentError eigenvalue(H, ket(zero(model.space)))
    @test eigenvalue(model.A, eigenket(:complex, model.A, im)) == im

    ψ(i) = eigenket(:ψ, H; index=i)
    u, v = ψ(n), ψ(m)
    ε = eigenvalue(H, u)
    @test ε isa Real && isequal(conj(ε), ε)
    @test free_indices(ω * ε) == Set((n,))
    @test simplify(H * u) == ε * u
    @test occursin(raw"_{n}", repr(MIME"text/latex"(), simplify(H*u)))
    @test occursin(raw"_{m}", repr(MIME"text/latex"(), u' * v))
    @test simplify(cos(H) * u) == cos(ε) * u
    @test simplify(u' * v) == delta(n, m)
    @test simplify(u' * ψ(n + 1)) == 0
    @test simplify(ψ(2)' * ψ(2)) == 1
    @test substitute(u, n => 2) == ψ(2)
    @test isequal(substitute(ε, Dict(n => 2)), eigenvalue(H, ψ(2)))
    @test substitute(ε * u, n => 2) == simplify(H * ψ(2))
    @test !isequal(ε, eigenvalue(model.K, eigenket(:ψ, model.K; index=n)))
    @test !(simplify(u' * eigenket(:ψ, model.K; index=n)) isa Number)
    right = EigenModel(:right)
    @test !isequal(ε, eigenvalue(right.H, eigenket(:ψ, right.H; index=n)))
    @test !(simplify(u' * eigenket(:ψ, H; index=n, namespace=:other)) isa Number)
    @test_throws ArgumentError u' * eigenket(:ψ, H; index=m, completeness=false)
    @test_throws ArgumentError u' * eigenket(:ψ, H, E; index=m)
    @algebra OtherEigenModel model.space begin
        @hermitian H
    end
    @test_throws ArgumentError OtherEigenModel.H * u

    pair(a, b) = eigenket(:angular, H, E; index=(a,b))
    @test simplify(pair(j,m)' * pair(k,n)) == delta((j,m), (k,n))
    @test simplify(pair(1,0)' * pair(1,1)) == 0
    @test simplify(H * pair(1,1)) == E * pair(1,1)
    ladder(i) = eigenket(:ladder, H, ω*(i+1//2); index=i)
    @test simplify(ladder(n)' * ladder(m)) == delta(n,m)
    @test simplify(ladder(1)' * ladder(2)) == 0
    @test simplify(ladder(n)' * ladder(2)) == delta(n,2)
    @test isequal(eigenvalue(H, substitute(ladder(n), n => 2)), 5ω/2)
    @test_throws ArgumentError ladder(2)' * eigenket(:ladder, H, 7; index=2)
    @test_throws ArgumentError ladder(n)' * eigenket(:ladder, H, 2ω*m; index=m)

    for family in (model.level, model.partial, EigenFamily(:external, H, 0:2))
        state = family(n)
        energy = eigenvalue(H, state)
        @test free_indices(energy) == Set((n,))
        @test simplify(H * state) == energy * state
        @test isequal(eigenvalue(H, family(2)), substitute(energy, Dict(n => 2)))
    end
    @test !(squared_norm(model.partial(n)) isa Number)
    @test !isequal(eigenvalue(H, model.level(n)), eigenvalue(model.K, model.level(n)))
    finite = operator(:A, HilbertSpace(:finite_spectrum; dimension=3))
    @test_throws ArgumentError EigenFamily(:too_small, finite, 0:1; completeness=true, orthonormal=true)
end

@testset "Held spectral sums require proven coverage" begin
    @variables i j n m ω
    held = SymbolicQuantumTheory.BoundQuantumSum
    H = observable(:H, HilbertSpace(:held_spectral))
    for orthonormal in (false, true), completeness in (false, true)
        u = eigenket(:ψ, H; index=n, orthonormal, completeness)
        v = eigenket(:ψ, H; index=m, orthonormal, completeness)
        energy = eigenvalue(H, u)
        dyads = sum(u*u', n)
        spectral = sum(energy * u * u', n)
        @test dyads isa held && spectral isa held
        @test expand(spectral) === spectral
        @test isempty(free_indices(spectral))
        @test (simplify(u' * u) isa Number) == orthonormal
        @test (simplify(dyads) isa held) == !(orthonormal && completeness)
        @test (simplify(spectral) isa held) == !(orthonormal && completeness)
        if orthonormal && completeness
            @test simplify(spectral) == H
            @test simplify(simplify(dyads)*v) == v
            @test simplify(rename_index(spectral, :n => :m)*v) == simplify(H*v)
        end
        @test (SymbolicQuantumTheory.spectral_action(H,u) isa held) == (orthonormal && completeness)
    end

    ψ(i) = eigenket(:ψ,H; index=i)
    u = ψ(n)
    ε = eigenvalue(H,u)
    partial = sum(ε*u*u',n,0:2)
    @test simplify(partial) isa held
    @test simplify(partial*ψ(1)) == simplify(H*ψ(1))
    @test simplify(partial*ψ(m)) isa held
    facts = Relations(assumptions=(Assumption(m, IndexMembership(0:2)),))
    @test simplify(partial*ψ(m),facts) == simplify(H*ψ(m))
    @test simplify(sum(u*u',n,ℕ₀)) isa held
    @test simplify(sum(ψ(n+1)*ψ(n+1)',n,0:2)) isa held
    @test free_indices(rename_index(sum(ε*u*ψ(m)',n), :n=>:m)) == Set((m,))
    @test free_indices(substitute(sum(ε*u*ψ(m)',n), Dict(m=>n))) == Set((n,))

    finite = EigenFamily(:finite, H, 0:2; orthonormal=true, completeness=true)
    f = finite(n)
    @test simplify(sum(eigenvalue(H,f)*f*f',n,0:2)) == H
    @test simplify(sum(f*f',n,1:3)) isa held
    @test simplify(sum(f*f',n,(2,0,1))) == simplify(sum(f*f',n))
    @test simplify(sum(f*f'*f,n)) isa held
    @test simplify(sum(f*f',n,(0,1,1))) isa held
    @test simplify(sum(f*f',n,0:1)) isa held
    @test expand(sum(f*f',n)) == sum(finite(k)*finite(k)' for k in 0:2)
    @test_throws ArgumentError sum(u*finite(n)',n)
    member = eigenket(:pair,H;index=(i,j))
    @test free_indices(eigenvalue(H, member)) == Set((i,j))
    @test simplify(sum(eigenvalue(H, member)*member*member', (i,j))) == H
    @test simplify(sum(member*member',i)) isa held
end
