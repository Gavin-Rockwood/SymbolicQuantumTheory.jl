function kernel_pauli_presentation()
    F=AlgebraPresentation(:Pauli;generators=(:x,:y,:z),dagger=true,selfadjoint=(:x,:y,:z))
    x,y,z=values(algebra_generators(F));I=identitymap(F.object)
    rs=(AlgebraRelation(x*x,I;label=:xx),AlgebraRelation(y*y,I;label=:yy),AlgebraRelation(z*z,I;label=:zz),
        AlgebraRelation(x*y,im*z;label=:xy),AlgebraRelation(y*z,im*x;label=:yz),AlgebraRelation(z*x,im*y;label=:zx),
        AlgebraRelation(y*x,-im*z;label=:yx),AlgebraRelation(z*y,-im*x;label=:zy),AlgebraRelation(x*z,-im*y;label=:xz))
    P=with_relations(F,rs)
    S=RewriteStrategy(P,(RelationRewrite(r;leading=r.left) for r in rs)...)
    P,S
end
@testset "finite representations and homomorphisms" begin
    P,S=kernel_pauli_presentation()
    x,y,z=values(algebra_generators(P));I=identitymap(P.object)
    mx=[0 1;1 0];my=[0 -im;im 0];mz=[1 0;0 -1]
    R=MatrixRepresentation(P,(x=mx,y=my,z=mz))
    @test R.dimension==2
    for relation in P.relations
        @test normalform(relation.left-relation.right;strategy=S).op===:zero
        @test represent(relation.left,R)==represent(relation.right,R)
    end
    @test normalform(x*y;strategy=S)==im*z
    @test normalform((x+y+z)^2;strategy=S)==3*I
    @test represent(I,R)==[1 0;0 1]
    @test represent(x+y,R)==mx+my
    @test represent((x+y)*(y+z),R)==(mx+my)*(my+mz)
    @test represent((im*x+y)',R)==(-im*mx+my)
    @test represent(x^3,R)==mx^3
    @test represent(normalform((x+y)*(y+z);strategy=S),R)==(mx+my)*(my+mz)
    mx[1,1]=99
    @test represent(x,R)==[0 1;1 0]
    copy_image=represent(x,R);copy_image[1,1]=33
    @test represent(x,R)==[0 1;1 0]
    @test_throws ArgumentError MatrixRepresentation(P,(x=[0 1;1 0],y=my,z=-mz))
    @test_throws ArgumentError MatrixRepresentation(P,(x=zeros(2,2),y=my,z=mz))
    @test_throws ArgumentError MatrixRepresentation(P,(x=[0 1;1 0],y=my))
    @test_throws ArgumentError MatrixRepresentation(P,(x=[0 1;1 0],y=my,z=zeros(3,3)))
    @test_throws ArgumentError MatrixRepresentation(P,(x=[0 1;1 0],y=my,z=mz);atol=-1)
    @test_throws ArgumentError MatrixRepresentation(P,(x=[0 1;1 0],y=my,z=mz);rtol=Inf)
    # A nonfaithful map does not add its kernel equations to its source algebra.
    F=AlgebraPresentation(:free;generators=(:a,:b),dagger=true)
    a,b=values(algebra_generators(F))
    zero_rep=MatrixRepresentation(F,(a=zeros(Int,2,2),b=[1 0;0 1]))
    @test represent(a,zero_rep)==zeros(Int,2,2)
    @test normalform(a)==a
    @test normalform(a*b-b*a).op!==:zero
    @test isempty(F.relations)
    @test_throws ArgumentError represent(a,R)
    @test_throws ArgumentError MatrixRepresentation(with_relations(F,(AlgebraRelation(a,identitymap(F.object)),)),(a=zeros(Int,2,2),b=[1 0;0 1]))
    h=AlgebraHomomorphism(F,P,(a=x,b=y);strategy=S)
    @test represent(a*b,h)==x*y
    @test represent(a',h)==x'
    @test represent(identitymap(F.object),h)==I
    @test represent(a+b,h)==x+y
    @test represent(a*b,compose(R,h))==represent(represent(a*b,h),R)
    ident=AlgebraHomomorphism(P,P,(x=x,y=y,z=z);strategy=S)
    @test represent(a*b,compose(ident,h))==represent(a*b,h)
    hzero=AlgebraHomomorphism(F,P,(a=zeromap(P.object,P.object),b=I);strategy=S)
    @test represent(a,hzero).op===:zero
    @test normalform(a)==a
    @test_throws ArgumentError AlgebraHomomorphism(P,F,(x=a,y=b,z=a*b))
    @test_throws ArgumentError AlgebraHomomorphism(F,P,(a=x,b=a);strategy=S)
    @test_throws ArgumentError compose(h,ident)
    @test_throws ArgumentError compose(zero_rep,h)
    other=AlgebraPresentation(:other;generators=(:u,))
    @test_throws ArgumentError AlgebraHomomorphism(F,P,(a=x,b=y);strategy=RewriteStrategy(other))
    # Trusted callback compatibility is scoped and still validates its output.
    native=@rule (~u * ~v) => (~u == x && ~v == y ? im*z : nothing)
    adapter=RewriteStrategy(P,TrustedRewrite(native;provenance=:legacy_callback))
    @test normalform(x*y;strategy=adapter)==im*z
    @test normalform(x*y)==x*y
end
