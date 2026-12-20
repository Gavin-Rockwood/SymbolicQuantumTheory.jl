@testset "@eigenfamily" begin
    h = HilbertSpace(:h; algebra=Algebra(generators=(:charge, :jump, :shift)))
    o = operators(h)
    @eigenfamily charge(n::Int) begin
        orthogonal = true
        o.charge * charge(n) => n * charge(n)
        o.jump * charge(n) => (charge(n + 1) + charge(n - 1)) / 2
        o.shift * charge(n) => 2charge(n + 1)
    end
    @test charge.name === :charge
    @test charge.observables == (o.charge,)
    @test charge.orthogonal
    @test simplify(o.charge * charge(2)) == 2charge(2)
    @test simplify(o.jump * charge(2)) == (charge(3) + charge(1)) / 2
    @test simplify(o.shift * charge(2)) == 2charge(3)
    @test collapse_scalars(overlap(charge(1), charge(2))) == 0
    @test_throws ArgumentError charge(1.5)
    @test_throws ArgumentError charge(1, 2)

    function bind_existing_name()
        charge = o.charge
        @eigenfamily charge(n) begin
            charge * charge(n) => charge(n)
        end
    end
    fixed = bind_existing_name()
    @test simplify(o.charge * fixed(:level)) == fixed(:level)

    function build_local_family(EigenFamily, label_type, scale)
        A = o.charge + o.shift
        B = o.shift * o.charge
        @eigenfamily local_charge(n::label_type, tag) begin
            validator = labels -> first(labels) >= 0
            A * local_charge(n, tag) => scale * n * local_charge(n, tag)
            o.shift * o.charge * local_charge(n, tag) => -local_charge(n, tag)
            o.jump * local_charge(n, tag) => n == 0 ?
                local_charge(n + 1, tag) : local_charge(n - 1, tag)
        end
        @test local_charge.observables == (A, B)
        @test simplify(A * local_charge(2, :tag)) == (2scale) * local_charge(2, :tag)
        @test simplify(B * local_charge(2, :tag)) == -local_charge(2, :tag)
        @test simplify(o.jump * local_charge(0, :tag)) == local_charge(1, :tag)
        @test simplify(o.jump * local_charge(2, "tag")) == local_charge(1, "tag")
        @test_throws ArgumentError local_charge(-1, :tag)
        local_charge
    end
    @test build_local_family(nothing, Int, 3)(1, :tag) != build_local_family(nothing, Int, 3)(1, :tag)

    @test_throws "duplicate label" macroexpand(@__MODULE__, :(@eigenfamily f(n, n) begin end))
    @test_throws "duplicate family setting" macroexpand(@__MODULE__, :(@eigenfamily f(n) begin
        orthogonal = true
        orthogonal = false
    end))
    @test_throws "declared labels" macroexpand(@__MODULE__, :(@eigenfamily f(n) begin
        o.charge * f(n + 1) => n * f(n)
    end))
    @test_throws "expected at least one spectral equation" macroexpand(@__MODULE__, :(@eigenfamily f(n) begin
        o.jump * f(n) => 2f(n + 1)
    end))
end

@testset "deferred @eigenfamily" begin
    function charge_template(o, EigenFamily, EigenFamilyTemplate, operators, label_type, scale)
        @eigenfamily charge(n::label_type) operators=o begin
            orthogonal = true
            o.charge * charge(n) => (scale * n) * charge(n)
            (o.charge + o.offset) * charge(n) => (3n) * charge(n)
            o.jump * charge(n) => let o = (divisor=2,)
                (charge(n + 1) + charge(n - 1)) / o.divisor
            end
        end
    end
    charge = charge_template(nothing, nothing, nothing, nothing, Int, 2)
    @test charge isa EigenFamilyTemplate
    @test EigenFamily(:charge) isa EigenFamilyTemplate

    alg = Algebra(generators=(:charge, :offset, :jump), families=(charge=charge,))
    h = HilbertSpace(:h; algebra=alg)
    g = HilbertSpace(:g; algebra=Algebra(alg; generators=(:scale,)))
    for space in (h, g)
        f = eigenfamilies(space).charge
        o = operators(space)
        @test f.space === space
        @test f(1) == ket(space, :charge, 1) == eigenfamily(space, :charge)(1)
        @test simplify(o.charge * f(2)) == 4f(2)
        @test simplify((o.charge + o.offset) * f(2)) == 6f(2)
        @test simplify(o.jump * f(0)) == (f(1) + f(-1)) / 2
        @test f.orthogonal
        @test_throws ArgumentError f(1.5)
    end
    @test eigenfamily(h, :charge)(1) != eigenfamily(g, :charge)(1)
    independent = charge(h)
    @test independent.space === h
    @test independent(1) != charge(h)(1)
    @test independent(1) != eigenfamily(h, :charge)(1)

    no_jump = HilbertSpace(:no_jump; algebra=Algebra(generators=(:charge, :offset),
        families=(charge=charge,)))
    no_offset = HilbertSpace(:no_offset; algebra=Algebra(generators=(:charge, :jump)))
    @test_throws "generator named jump" eigenfamily(no_jump, :charge)
    @test_throws "generator named offset" charge(no_offset)
    @test keys(operators(no_jump)) == (:charge, :offset)

    @test_throws "expected an operator namespace binding" macroexpand(@__MODULE__,
        :(@eigenfamily f(n) generators=o begin end))
    @test_throws "expected an operator namespace binding" macroexpand(@__MODULE__,
        :(@eigenfamily f(n) operators=outer.o begin end))
    @test_throws "cannot also be the family name" macroexpand(@__MODULE__,
        :(@eigenfamily f(n) operators=f begin end))
    @test_throws "cannot also be a label" macroexpand(@__MODULE__,
        :(@eigenfamily f(o) operators=o begin end))
end
