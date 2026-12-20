abstract type TestGroup <: AbstractStructure end

struct TestAdditiveGroup{F} <: TestGroup
    operation::F
    zero::Int
end

struct TestTopology <: AbstractStructure
    basis::Tuple
end

struct CollidingLabel
    value::Symbol
end

Base.hash(::CollidingLabel, seed::UInt) = hash(:collision, seed)

struct TestMetric <: AbstractStructure
    label::CollidingLabel
end

unbuilt_addition(args...) = error("Equality and hashing must leave operations unbuilt")

@testset "Structured space identity" begin
    X = Space(:X)
    additive = TestAdditiveGroup(unbuilt_addition, 0)
    topology = TestTopology(((0,), (0, 1)))
    connected = Property(:connected)
    S = Space(X, (additive, topology); properties=(connected,))
    reordered = Space(
        Space(:X),
        (TestTopology(((0,), (0, 1))), TestAdditiveGroup(unbuilt_addition, 0), topology);
        properties=(Property(:connected), connected),
    )

    @test S.underlying == X
    @test S == reordered
    @test isequal(S, reordered)
    @test hash(S) == hash(reordered)
    @test length(Set((S, reordered))) == 1
    @test S != Space(X, (TestAdditiveGroup(unbuilt_addition, 1), topology); properties=(connected,))
    @test S != Space(X, (additive, TestTopology(((0, 1),))); properties=(connected,))
    @test S != Space(Space(:Y), (additive, topology); properties=(connected,))
    @test S != Space(X, (additive, topology))
    @test Space(X, topology) == Space(X, (topology,))
end

@testset "Structure inheritance and selection" begin
    X = Space(:X)
    first_group = TestAdditiveGroup(unbuilt_addition, 0)
    second_group = TestAdditiveGroup(unbuilt_addition, 1)
    topology = TestTopology(((0, 1),))
    S = Space(X, first_group)

    @test S isa Space{<:TestGroup}
    @test hasstructure(S, typeof(first_group))
    @test hasstructure(S, TestGroup)
    @test structure(S, TestGroup) == first_group
    @test !hasstructure(S, TestTopology)
    @test !hasstructure(X, TestGroup)

    independent = Space(X, (first_group, topology, first_group))
    @test structure(independent, TestGroup) == first_group
    @test structure(independent, TestTopology) == topology
    @test_throws ArgumentError structure(independent, TestGroup, second_group)

    for declarations in ((first_group, second_group), (second_group, first_group))
        ambiguous = Space(X, declarations)
        @test hasstructure(ambiguous, TestGroup)
        @test_throws ArgumentError structure(ambiguous, TestGroup)
        @test structure(ambiguous, TestGroup, first_group) == first_group
        @test structure(ambiguous, TestGroup, second_group) == second_group
    end
end

@testset "Hash collisions preserve distinct declarations" begin
    first_label = CollidingLabel(:first)
    second_label = CollidingLabel(:second)
    @test hash(first_label) == hash(second_label)

    X = Space(:X)
    first_metric, second_metric = TestMetric(first_label), TestMetric(second_label)
    @test hash(first_metric) == hash(second_metric)
    @test Space(X, first_metric) != Space(X, second_metric)
    @test Space(X, first_metric) != Space(X, (first_metric, second_metric))
    @test Space(X, (first_metric, second_metric)) == Space(X, (second_metric, first_metric))
    @test hash(Space(X, (first_metric, second_metric))) ==
          hash(Space(X, (second_metric, first_metric)))
    @test_throws ArgumentError structure(Space(X, (first_metric, second_metric)), TestMetric)

    first_property = Property(:metric, first_label)
    second_property = Property(:metric, second_label)
    @test hash(first_property) == hash(second_property)
    @test !hasprop(Space(:X; properties=(first_property,)), second_property)
    @test Space(:X; properties=(first_property,)) != Space(:X; properties=(second_property,))
    @test length(Set((Space(:X; properties=(first_property,)), Space(:X; properties=(second_property,))))) == 2
end

@testset "Defining data is immutable" begin
    X = Space(:X)
    @test_throws ArgumentError Space(X, TestTopology(([0, 1],)))
    @test_throws ArgumentError Property(:basis, (vectors=[0, 1],))
end
