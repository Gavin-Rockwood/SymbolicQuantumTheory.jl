@testset "Bare spaces" begin
    X = Space(:X)
    same_name = Space(:X)
    Y = Space(:Y)
    @test X isa Space{NoStructure}
    @test X.method === identity
    @test X.arguments == (:X,)
    @test isempty(X.properties)
    @test X == same_name
    @test isequal(X, same_name)
    @test hash(X) == hash(same_name)
    @test hash(X, UInt(42)) == hash(same_name, UInt(42))
    @test length(Set((X, same_name))) == 1
    @test X != Y
    @test length(Set((X, same_name, Y))) == 2
end

@testset "Space property declarations" begin
    real_dimension = Property(:dimension, Space(:R), 2)
    complex_dimension = Property(:dimension, Space(:C), 2)
    connected = Property(:connected)
    X = Space(:X; properties=(real_dimension, connected))
    reordered = Space(:X; properties=(connected, real_dimension, connected))

    @test X == reordered
    @test isequal(X, reordered)
    @test hash(X) == hash(reordered)
    @test length(X.properties) == 2
    @test X != Space(:X; properties=(complex_dimension, connected))
    @test X != Space(:X)
    @test hasprop(X, Property(:dimension, Space(:R), 2))
    @test satisfies(X, real_dimension)
    @test !hasprop(X, complex_dimension)
    @test !satisfies(X, complex_dimension)
    @test !hasprop(Space(:X), connected)
    @test !satisfies(Space(:X), connected)
end
