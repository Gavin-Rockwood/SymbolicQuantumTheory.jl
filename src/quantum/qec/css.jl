using SparseArrays: SparseMatrixCSC, sparse, nonzeros, rowvals, nzrange, dropzeros!

"""
    CSSCode(complex::LatticeComplex)
    CSSCode(x_checks, z_checks)

Represent a Calderbank–Shor–Steane code by its binary check matrices.
Rows index checks and columns index qubits. For a lattice complex, qubits
follow the declared physical link order. X checks are vertex incidence
modulo two and Z checks are transposed plaquette incidence modulo two.

Matrix inputs must contain binary integers or Booleans, use the same
column count, and have even overlap between every X and Z check.
The properties `x_checks` and `z_checks` return sparse Boolean copies.
The ranks `x_rank` and `z_rank` are computed over GF(2).
"""
struct CSSCode
    _x_checks::SparseMatrixCSC{Bool,Int}
    _z_checks::SparseMatrixCSC{Bool,Int}
    x_rank::Int
    z_rank::Int

    function CSSCode(x_checks::SparseMatrixCSC{Bool,Int}, z_checks::SparseMatrixCSC{Bool,Int},
                     ::Val{:checked})
        size(x_checks, 2) == size(z_checks, 2) ||
            throw(DimensionMismatch("CSS checks must use the same number of qubits"))
        overlap = Int.(x_checks) * transpose(Int.(z_checks))
        all(iseven, nonzeros(overlap)) ||
            throw(ArgumentError("each X check must overlap each Z check on an even number of qubits"))
        return new(x_checks, z_checks, css_binary_rank(x_checks), css_binary_rank(z_checks))
    end
end

function Base.getproperty(code::CSSCode, name::Symbol)
    name === :x_checks && return copy(getfield(code, :_x_checks))
    name === :z_checks && return copy(getfield(code, :_z_checks))
    return getfield(code, name)
end

Base.propertynames(::CSSCode, private::Bool=false) =
    private ? (:x_checks, :z_checks, fieldnames(CSSCode)...) : (:x_checks, :z_checks, :x_rank, :z_rank)

css_bit(value) = value isa Integer && (iszero(value) || isone(value))

css_check_entries(checks::AbstractMatrix) = checks
css_check_entries(checks::SparseMatrixCSC) = nonzeros(checks)

function css_binary_checks(checks::AbstractMatrix)
    all(css_bit, css_check_entries(checks)) ||
        throw(ArgumentError("CSS check entries must be binary integers"))
    result = sparse(Bool.(checks))
    dropzeros!(result)
    return convert(SparseMatrixCSC{Bool,Int}, result)
end

function css_binary_rank(checks::SparseMatrixCSC{Bool,Int})
    row_storage = copy(transpose(checks))
    basis = Dict{Int,BitSet}()
    rows = rowvals(row_storage)
    for index in axes(checks, 1)
        row = BitSet(rows[pointer] for pointer in nzrange(row_storage, index))
        while !isempty(row)
            pivot = first(row)
            if !haskey(basis, pivot)
                basis[pivot] = row
                break
            end
            symdiff!(row, basis[pivot])
        end
    end
    return length(basis)
end

CSSCode(x_checks::AbstractMatrix, z_checks::AbstractMatrix) =
    CSSCode(css_binary_checks(x_checks), css_binary_checks(z_checks), Val(:checked))

function CSSCode(complex::LatticeComplex)
    x_checks = isodd.(boundary_matrix(complex, 1))
    z_checks = isodd.(copy(transpose(boundary_matrix(complex, 2))))
    return CSSCode(x_checks, z_checks)
end

"""
    logical_qubits(code::CSSCode)

Return the number of physical qubits minus the two GF(2) check ranks.
"""
logical_qubits(code::CSSCode) = size(getfield(code, :_x_checks), 2) - code.x_rank - code.z_rank

function css_syndrome(checks, errors)
    length(errors) == size(checks, 2) ||
        throw(DimensionMismatch("an error mask needs one entry per physical qubit"))
    all(css_bit, errors) || throw(ArgumentError("error mask entries must be binary integers"))
    result = falses(size(checks, 1))
    rows = rowvals(checks)
    for (column, bit) in enumerate(errors)
        iszero(bit) && continue
        for pointer in nzrange(checks, column)
            row = rows[pointer]
            result[row] = !result[row]
        end
    end
    return result
end

"""
    syndrome(code::CSSCode, x_errors, z_errors)

Return Boolean violation masks `(; x_checks, z_checks)` in the original check
row orders. The X-check syndrome is computed from `z_errors` and the Z-check
syndrome from `x_errors`. Each error mask is a binary vector or tuple in
physical qubit order. Setting both bits at a qubit describes a Y error.
"""
function syndrome(code::CSSCode, x_errors::Union{AbstractVector,Tuple},
                  z_errors::Union{AbstractVector,Tuple})
    x_checks = css_syndrome(getfield(code, :_x_checks), z_errors)
    z_checks = css_syndrome(getfield(code, :_z_checks), x_errors)
    return (; x_checks, z_checks)
end
