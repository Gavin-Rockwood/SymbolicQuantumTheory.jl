@testset "abstract presentations and scoped rewriting" begin
    F=AlgebraPresentation(:free;generators=(:X,:P),dagger=true,selfadjoint=(:X,:P))
    X,P=values(algebra_generators(F));I=identitymap(F.object)
    @test X*P!=P*X
    @test normalform(X*P)!=normalform(P*X)
    @test normalform(X*P-P*X).op===:add
    @test normalform((X+P)^2)==normalform(X^2+X*P+P*X+P^2)
    @test normalform((X*P)*X)==normalform(X*(P*X))
    @test normalform(X-X).op===:zero
    @test X'==X && P'==P
    @test signature(X^0)==signature(X)
    @test commutator(X,P)==normalform(X*P-P*X)
    @test anticommutator(X,P)==normalform(X*P+P*X)
    @test nested_commutator(X,P,2)==normalform(X^2*P-2X*P*X+P*X^2)
    @test_throws ArgumentError AlgebraPresentation(:bad;generators=(:x,:x))
    @test_throws ArgumentError AlgebraPresentation(:bad;generators=(:x,),selfadjoint=(:x,))
    @test_throws ArgumentError AlgebraPresentation(:bad;generators=(:x,),dagger=true,selfadjoint=(:missing,))
    # A relation is an equation; adding it alone does not rewrite expressions.
    relation=AlgebraRelation(X*P-P*X,im*I;label=:CCR)
    Q=with_relations(F,(relation,))
    @test isempty(F.relations) && length(Q.relations)==1
    @test normalform(P*X)==P*X
    before=(hash(P*X),(P*X).args)
    px=RewriteStrategy(Q,RelationRewrite(relation;leading=P*X))
    xp=RewriteStrategy(Q,RelationRewrite(relation;leading=X*P))
    @test normalform(P*X;strategy=px)==normalform(X*P-im*I)
    @test normalform(X*P;strategy=xp)==normalform(P*X+im*I)
    @test normalform(relation.left-relation.right;strategy=px).op===:zero
    @test normalform(relation.left-relation.right;strategy=xp).op===:zero
    @test normalform(P^2*X;strategy=px)==normalform(X*P^2-2im*P)
    @test before==(hash(P*X),(P*X).args)
    @test normalform(P*X)==P*X
    @test_throws ArgumentError RewriteStrategy(F,RelationRewrite(relation;leading=P*X))
    @test_throws ArgumentError RewriteStrategy(Q,RelationRewrite(relation;leading=I))
    @test_throws ArgumentError RewriteStrategy(Q,RelationRewrite(relation;leading=X+P))
    @test_throws ArgumentError RewriteStrategy(Q,RelationRewrite(relation;leading=X^3))
    cycle=RewriteStrategy(Q,RelationRewrite(relation;leading=P*X),RelationRewrite(relation;leading=X*P))
    @test_throws ArgumentError normalform(P*X;strategy=cycle)
    other=AlgebraPresentation(:free;generators=(:X,:P),dagger=true,selfadjoint=(:X,:P))
    o=algebra_generators(other)
    @test_throws ArgumentError normalform(o.P*o.X;strategy=px)
    @test_throws ArgumentError with_relations(other,(relation,))
    @test_throws ArgumentError AlgebraRelation(X,o.X)
    @test_throws ArgumentError normalform(morphism(:undeclared,F.object,F.object);strategy=px)
    # Trusted callbacks are explicit, validated and call-local, not algebra axioms.
    trusted=RewriteStrategy(F,TrustedRewrite(t->t==X*P ? P : nothing;provenance=:test_assumption))
    @test normalform(X*P;strategy=trusted)==P
    @test isempty(F.relations)
    @test normalform(X*P)==X*P
    bad=RewriteStrategy(F,TrustedRewrite(t->o.X))
    @test_throws ArgumentError normalform(X;strategy=bad)
    undeclared=morphism(:u,F.object,F.object)
    bad2=RewriteStrategy(F,TrustedRewrite(t->undeclared))
    @test_throws ArgumentError normalform(X;strategy=bad2)
    growing=RewriteStrategy(F,TrustedRewrite(t->t*X))
    @test_throws ArgumentError normalform(X;strategy=growing,max_depth=5)
    @test_throws ArgumentError normalform((X+P)^12;max_terms=5)
    @test_throws ArgumentError normalform(X^100;max_steps=10)
    @variables z
    symbolic_relation=AlgebraRelation(z*X,P)
    @test_throws ArgumentError RewriteStrategy(with_relations(F,(symbolic_relation,)),RelationRewrite(symbolic_relation;leading=X))
end
