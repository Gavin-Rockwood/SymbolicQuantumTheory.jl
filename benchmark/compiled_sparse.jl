using SparseArrays: nnz, spdiagm, spzeros
using SymbolicQuantumTheory
using Symbolics: @variables

function sparse_fixture(dimension)
    @variables g
    space = HilbertSpace(Symbol(:sparse_benchmark_, dimension); dimension)
    A, B = (operator(name, space) for name in (:A, :B))
    a = spdiagm(-1 => ones(dimension - 1), 1 => ones(dimension - 1))
    b = spdiagm(0 => complex.(ones(dimension)))
    b[1, 1] += 1e-12im
    return A + g * B, space, Dict(A => a, B => b)
end

function sparse_allocations(dimension, herm_check)
    expression, space, operators = sparse_fixture(dimension)
    plan = SymbolicQuantumTheory.compile(expression, space, operators; herm_check)
    destination = spzeros(ComplexF64, dimension, dimension)
    evaluate!(destination, plan, 0.5)
    compile_bytes = @allocated SymbolicQuantumTheory.compile(expression, space, operators; herm_check)
    evaluate_bytes = @allocated evaluate!(destination, plan, 0.75)
    return (; dimension, herm_check, stored_entries=nnz(destination), compile_bytes, evaluate_bytes)
end

for dimension in (100, 400, 1000), herm_check in (0.0, 1e-8)
    println(sparse_allocations(dimension, herm_check))
end
