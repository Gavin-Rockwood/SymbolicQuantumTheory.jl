struct SparseCompiledEntrySum{E,P,S,T}
    entries::E
    pattern::P
    constant_slots::S
    term_slots::T
end

function append_compilation_pattern!(rows, columns, matrix::SparseArrays.SparseMatrixCSC)
    for column in axes(matrix, 2), index in SparseArrays.nzrange(matrix, column)
        iszero(matrix.nzval[index]) && continue
        push!(rows, matrix.rowval[index])
        push!(columns, column)
    end
    return nothing
end

function prepare_compilation_entries(entries::CompiledEntrySum{<:SparseArrays.SparseMatrixCSC})
    rows, columns = Int[], Int[]
    append_compilation_pattern!(rows, columns, entries.constant)
    for matrix in entries.matrices
        append_compilation_pattern!(rows, columns, matrix)
    end
    pattern = SparseArrays.sparse(rows, columns, trues(length(rows)), size(entries.constant)..., |)
    constant_slots = compilation_pattern_slots(pattern, entries.constant)
    term_slots = map(matrix -> compilation_pattern_slots(pattern, matrix), entries.matrices)
    return SparseCompiledEntrySum(entries, pattern, constant_slots, term_slots)
end

function compilation_pattern_slots(pattern, matrix)
    slots = zeros(Int, SparseArrays.nnz(matrix))
    @inbounds for column in axes(matrix, 2)
        position = first(SparseArrays.nzrange(pattern, column))
        for index in SparseArrays.nzrange(matrix, column)
            iszero(matrix.nzval[index]) && continue
            while pattern.rowval[position] < matrix.rowval[index]
                position += 1
            end
            slots[index] = position
        end
    end
    return slots
end

function compilation_aliases(destination::AbstractMatrix, matrix::SparseArrays.SparseMatrixCSC)
    return Base.mightalias(destination, matrix) || Base.mightalias(destination, matrix.nzval)
end

function compilation_aliases(destination::SparseArrays.SparseMatrixCSC, matrix::AbstractMatrix)
    return Base.mightalias(destination, matrix) || Base.mightalias(destination.nzval, matrix)
end

function compilation_aliases(destination::SparseArrays.SparseMatrixCSC, matrix::SparseArrays.SparseMatrixCSC)
    return Base.mightalias(destination.nzval, matrix.nzval) ||
           Base.mightalias(destination.rowval, matrix.rowval) ||
           Base.mightalias(destination.colptr, matrix.colptr)
end

compilation_aliases(destination, expression::SparseCompiledEntrySum) =
    compilation_aliases(destination, expression.pattern) || compilation_aliases(destination, expression.entries)

function resize_compilation_pattern!(destination, pattern)
    destination.colptr == pattern.colptr && destination.rowval == pattern.rowval && return destination
    count = SparseArrays.nnz(pattern)
    resize!(destination.rowval, count)
    resize!(destination.nzval, count)
    copyto!(destination.rowval, pattern.rowval)
    copyto!(destination.colptr, pattern.colptr)
    fill!(destination.nzval, 0)
    return destination
end

function write_sparse_compilation!(destination, pattern, constant, matrices, weights)
    fill!(destination, 0)
    first_row, first_column = first(axes(destination, 1)), first(axes(destination, 2))
    @inbounds for column in axes(pattern, 2), index in SparseArrays.nzrange(pattern, column)
        row = pattern.rowval[index]
        value = compilation_entry(constant[row, column], matrices, weights, row, column)
        destination[first_row + row - 1, first_column + column - 1] = value
    end
    return destination
end

function write_sparse_compilation!(destination::SparseArrays.SparseMatrixCSC, pattern, constant, matrices, weights)
    resize_compilation_pattern!(destination, pattern)
    @inbounds for column in axes(pattern, 2), index in SparseArrays.nzrange(pattern, column)
        row = pattern.rowval[index]
        destination.nzval[index] = compilation_entry(constant[row, column], matrices, weights, row, column)
    end
    return destination
end

function write_compilation_result!(destination, expression::SparseCompiledEntrySum, values)
    entries = expression.entries
    weights = compilation_weights(entries, values)
    return write_sparse_compilation!(destination, expression.pattern, entries.constant, entries.matrices, weights)
end

@inline function sparse_scatter_type(type, constant, matrices, weights)
    isempty(matrices) && return true
    (type === eltype(constant) || iszero(constant)) || return false
    first_product = Base.promote_op(*, typeof(first(weights)), eltype(first(matrices)))
    Base.promote_op(+, eltype(constant), first_product) === type || return false
    for (matrix, weight) in zip(matrices, weights)
        product = Base.promote_op(*, typeof(weight), eltype(matrix))
        Base.promote_op(+, type, product) === type || return false
    end
    return true
end

@inline function add_compilation_entries!(destination, slots, values, weight)
    @inbounds for index in eachindex(slots, values)
        slot = slots[index]
        iszero(slot) || (destination[slot] += weight * values[index])
    end
    return nothing
end

function write_sparse_entries!(destination, expression, weights)
    entries, pattern = expression.entries, expression.pattern
    if !sparse_scatter_type(eltype(destination), entries.constant, entries.matrices, weights)
        return write_sparse_compilation!(destination, pattern, entries.constant, entries.matrices, weights)
    end
    resize_compilation_pattern!(destination, pattern)
    fill!(destination.nzval, 0)
    @inbounds for (slot, value) in zip(expression.constant_slots, entries.constant.nzval)
        iszero(slot) || (destination.nzval[slot] = value)
    end
    for (matrix, slots, weight) in zip(entries.matrices, expression.term_slots, weights)
        add_compilation_entries!(destination.nzval, slots, matrix.nzval, weight)
    end
    return destination
end

function write_compilation_result!(destination::SparseArrays.SparseMatrixCSC, expression::SparseCompiledEntrySum, values)
    return write_sparse_entries!(destination, expression, compilation_weights(expression.entries, values))
end

function allocate_compilation_result(expression::SparseCompiledEntrySum, values)
    entries, pattern = expression.entries, expression.pattern
    weights = compilation_weights(entries, values)
    type = compilation_result_type(eltype(entries.constant), entries.matrices, weights)
    destination = SparseArrays.SparseMatrixCSC(size(pattern)..., copy(pattern.colptr),
                                               copy(pattern.rowval), Vector{type}(undef, SparseArrays.nnz(pattern)))
    return write_sparse_entries!(destination, expression, weights)
end

function overwrite_compilation!(destination, source::SparseArrays.SparseMatrixCSC, ::Tuple{}, ::Tuple{})
    return write_sparse_compilation!(destination, source, source, (), ())
end
