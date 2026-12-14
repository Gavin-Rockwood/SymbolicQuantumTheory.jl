# A family that uses only the shared extension interfaces. Names deliberately
# do not match a shipped family or its generators.
function toy_step_family(h,name)
    name===:step || throw(ArgumentError("unknown toy family"))
    o=operators(h)
    label(k)=only(k.atom.data.labels)
    action=(a,k)->isequal(a,o.jump) ? ket(k.atom.data.family,label(k)+1) : nothing
    mean=(a,k)->isequal(a,o.cost) ? label(k)^2 : nothing
    EigenFamily(h,name;observables=(o.sense,),eigenvalues=(identity,),
        validator=labels->length(labels)==1 && only(labels) isa Integer,
        orthogonal=true,action_hook=action,expectation_hook=mean)
end

function toy_step_product(a,b)
    o=operators(a.atom.data.space)
    isequal(a,o.sense) && isequal(b,o.jump) ? b*a+b : nothing
end

function toy_step_notation(name,latex)
    name===:jump && return (label=latex ? raw"\hat{B}^{\star}" : "B̂★",scripted=true)
    name===:sense || return nothing
    (label=latex ? raw"\hat{T}^{\star}" : "T̂★",scripted=true)
end

@testset "self-contained family hooks" begin
    alg=Algebra(;generators=(:sense,:jump,:cost),adjoints=(sense=:sense,cost=:cost),
        family_factory=toy_step_family,product_rule=toy_step_product,generator_notation=toy_step_notation)
    H=HilbertSpace(:toy_family;algebra=alg); o=operators(H)
    f=eigenfamily(H,:step); k=ket(f,3)
    @test simplify(o.sense*o.jump)==o.jump*(o.sense+identityoperator(H))
    @test simplify(o.sense*k)==3k
    @test simplify(o.jump*k)==ket(f,4)
    @test simplify(o.jump^2*k)==ket(f,5)
    @test expand(o.jump^2*k)==ket(f,5)
    @test collapse_scalars(expectation(o.cost,k))==9
    @test isequal(expectation(o.jump,k),k'*(o.jump*k))
    @test collapse_scalars(overlap(k,ket(f,4)))==0
    @test_throws ArgumentError ket(f,1//2)
    @test occursin(raw"\left(\hat{T}^{\star}\right)^{2}",repr(MIME"text/latex"(),o.sense^2))
    @test repr(o.sense^2)=="(T̂★)^2"
    @test occursin(raw"\left(\hat{B}^{\star}\right)^{\dagger}",repr(MIME"text/latex"(),o.jump'))

    K=HilbertSpace(:wrong_family_signature)
    bad=EigenFamily(H,:bad;
        action_hook=(a,k)->isequal(a,o.jump) ? ket(:wrong,K) : nothing,
        expectation_hook=(a,k)->o.cost)
    badket=ket(bad)
    @test_throws ArgumentError expectation(o.cost,badket)
    @test_throws SymbolicQuantumTheory.SymbolicUtils.RuleRewriteError simplify(o.jump*badket)
    @test_throws SymbolicQuantumTheory.SymbolicUtils.RuleRewriteError simplify(o.jump^2*badket)
end

@testset "declared solver generator roles" begin
    # Sparse normalizers interpret the declared ordered roles, not names.
    H=HilbertSpace(:renamed_ladder;algebra=Algebra(generators=(:down,:up,:count),
        adjoints=(down=:up,up=:down,count=:count),ladder_basis=(:down,:up,:count)))
    K=HilbertSpace(:renamed_spin;algebra=Algebra(generators=(:side,:phase,:axis),
        adjoints=(side=:side,phase=:phase,axis=:axis),spin_basis=(:side,:phase,:axis)))
    o,s=operators(H),operators(K)
    f=occupation_function(o.count,n->n^2+1)
    @test expand(o.down*f)==expand(occupation_function(o.count,n->(n+1)^2+1)*o.down)
    @test expand((s.side*f)*s.phase-im*s.axis*f).op===:zero
    @test_throws ArgumentError Algebra(generators=(:a,:n),ladder_basis=(:a,:a,:n))
end
