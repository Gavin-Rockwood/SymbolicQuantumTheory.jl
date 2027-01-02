using Test
using SparseArrays: issparse, sparse

@testset "Periodic plaquette and vertex incidence" begin
    edges = ((1, 2, (0, 0)), (2, 1, (1, 0)), (3, 4, (0, 0)), (4, 3, (1, 0)),
             (1, 3, (0, 0)), (2, 4, (0, 0)), (3, 1, (0, 1)), (4, 2, (0, 1)))
    lattice = Lattice((2, 2); periodic=true)
    geometry = LatticeGeometry(lattice, ((0, 0), (1, 0), (0, 1), (1, 1));
                               periods=((2, 0), (0, 2)), links=edges)
    face_steps = ((1, 6, -3, -5), (2, 5, -4, -6), (3, 8, -1, -7), (4, 7, -2, -8))
    faces = map(steps -> LatticePath(geometry, steps), face_steps)
    cellulation = LatticeComplex(geometry, faces)
    @test plaquettes(cellulation) == face_steps
    @test links(cellulation) == links(geometry)
    @test length(bonds(geometry)) == 4
    @test length(links(geometry)) == 8
    @test all(face -> winding(face) == (0, 0), faces)

    d1 = boundary_matrix(cellulation, 1)
    d2 = boundary_matrix(cellulation, 2)
    @test issparse(d1) && issparse(d2)
    @test size(d1) == (4, 8)
    @test size(d2) == (8, 4)
    @test d1 == boundary_matrix(geometry, 1)
    @test d1 == [-1 1 0 0 -1 0 1 0;
                  1 -1 0 0 0 -1 0 1;
                  0 0 -1 1 1 0 -1 0;
                  0 0 1 -1 0 1 0 -1]
    @test d2 == [1 0 -1 0;
                 0 1 0 -1;
                -1 0 1 0;
                 0 -1 0 1;
                -1 1 0 0;
                 1 -1 0 0;
                 0 0 -1 1;
                 0 0 1 -1]
    @test iszero(d1 * d2)
    abstract_cellulation = LatticeComplex(lattice, face_steps; links=edges)
    @test plaquettes(abstract_cellulation) == face_steps
    @test boundary_matrix(abstract_cellulation, 1) == d1
    @test boundary_matrix(abstract_cellulation, 2) == d2

    winding_loop = LatticePath(geometry, (1, 2))
    @test winding(winding_loop) == (1, 0)
    @test_throws ArgumentError LatticeComplex(geometry, (winding_loop,))
    @test_throws ArgumentError LatticeComplex(lattice, ((1, 2),); links=edges)
    @test_throws ArgumentError LatticeComplex(geometry, (LatticePath(geometry, (1,)),))
    @test_throws ArgumentError LatticeComplex(geometry, ((9,),))
    @test_throws ArgumentError LatticeComplex(geometry, (LatticePath(geometry, (); source=1),))
    stretched = LatticeGeometry(lattice, ((0, 0), (2, 0), (0, 1), (2, 1));
                                periods=((4, 0), (0, 2)), links=edges)
    @test_throws ArgumentError LatticeComplex(stretched, faces)
    @test boundary_matrix(LatticeComplex(geometry, (reverse(first(faces)),)), 2) == -d2[:, 1:1]
    retraced = LatticePath(geometry, (1, -1, face_steps[1]...))
    @test boundary_matrix(LatticeComplex(geometry, (retraced,)), 2) == d2[:, 1:1]
    @test size(boundary_matrix(LatticeComplex(geometry, ()), 2)) == (8, 0)

    stars = isodd.(Matrix(d1))
    plaquette_checks = isodd.(Matrix(d2'))
    @test iszero(mod.(Int.(stars) * Int.(plaquette_checks'), 2))

    # Enumerate the span of the four checks in each family over GF(2).
    combinations = Iterators.product(ntuple(_ -> 0:1, 4)...)
    gf2_rank(checks) = trailing_zeros(length(Set(
        Tuple(mod.(checks' * collect(coeffs), 2)) for coeffs in combinations)))
    @test gf2_rank(stars) == gf2_rank(plaquette_checks) == 3
    @test length(links(geometry)) - gf2_rank(stars) - gf2_rank(plaquette_checks) == 2

    @algebra ToricEdgePauli HilbertSpace(:toric_edge_template; dimension=2) begin
        @operator X :unitary :hermitian
        @operator Y :unitary :hermitian
        @operator Z :unitary :hermitian
        @products begin
            X * Z => -im * Y
            Z * X => im * Y
        end
    end
    qubits = ntuple(i -> ToricEdgePauli(Symbol(:toric_edge_, i)), size(d1, 2))
    X_stars = [prod(qubits[i].X for i in findall(stars[site, :])) for site in sites(geometry)]
    Z_faces = [prod(qubits[i].Z for i in findall(plaquette_checks[face, :]))
               for face in eachindex(faces)]
    @test is_unitary(first(X_stars)) && is_unitary(first(Z_faces))
    X = sparse([0 1; 1 0])
    Z = sparse([1 0; 0 -1])
    bindings = Dict(op => matrix for qubit in qubits for (op, matrix) in ((qubit.X, X), (qubit.Z, Z)))
    matrix(op) = to_numeric(op, bindings; spaces=qubits, storage=:sparse)
    star_matrices = map(matrix, X_stars)
    face_matrices = map(matrix, Z_faces)
    for star in star_matrices, plaquette in face_matrices
        @test star * plaquette == plaquette * star
    end

    # Reversing the declaration changes orientation but preserves the image's qubit ID.
    image_id = abs(link_index(cellulation, reverse(LatticeLink(edges[2]...))))
    @test image_id == 2
    @test image_id != link_index(geometry, LatticeLink(edges[1]...))
    @test findall(plaquette_checks[:, image_id]) == [2, 4]  # X error
    @test findall(stars[:, image_id]) == [1, 2]             # Z error
    code = CSSCode(cellulation)
    @test code.x_checks == stars
    @test code.z_checks == plaquette_checks
    @test (code.x_rank, code.z_rank) == (3, 3)
    @test logical_qubits(code) == 2
    @test CSSCode(abstract_cellulation).z_checks == code.z_checks
    image_error = falses(length(qubits))
    image_error[image_id] = true
    function measured_syndrome(checks, error)
        map(checks) do check
            a, b = check * error, error * check
            @test a == b || a == -b
            a != b
        end
    end
    @test measured_syndrome(face_matrices, matrix(qubits[image_id].X)) == plaquette_checks[:, image_id]
    @test measured_syndrome(star_matrices, matrix(qubits[image_id].Z)) == stars[:, image_id]
    @test syndrome(code, image_error, image_error) ==
          (; x_checks=stars[:, image_id], z_checks=plaquette_checks[:, image_id])
end
