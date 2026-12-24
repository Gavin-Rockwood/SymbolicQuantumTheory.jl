function braid_upper_bound(strands)
    count = scalar_raw(strands)
    if strands isa Symbolics.Num && count isa SymbolicUtils.BasicSymbolic && belongs(strands, RealField())
        return strands - 1
    end
    count isa Integer && !(count isa Bool) && 2 <= count <= typemax(Int) ||
        throw(ArgumentError("a braid chain needs at least two strands or a formal real strand count"))
    return Int(count) - 1
end

"""
    BraidOperators(name::Symbol, strands)

Declare unitary exchanges `B[i]` of neighboring strands `i` and `i + 1` on
one system. The strand count is a concrete integer at least two or a
formal real count, with generator range `1:strands-1`. The returned
algebra can be reused under another name.

Distant exchanges commute. When their indices have an established
order, simplify writes the smaller index first. For adjacent indices,
it rewrites the higher-lower-higher braid to the lower-higher-lower
braid, for both generators and their inverses.
"""
function BraidOperators(name::Symbol, strands)
    space = HilbertSpace(name)
    @algebra chain{CanonicalQuantumMechanics} space begin
        @operator B(i ∈ 1:braid_upper_bound(strands)) :unitary
        @relations begin
            @when (abs(i - j) > 1) B(i) * B(j) == B(j) * B(i)
            @when (abs(i - j) > 1) B(i) * B(j)' == B(j)' * B(i)
            @when (abs(i - j) > 1) B(i)' * B(j)' == B(j)' * B(i)'
            @when (j == i + 1) B(i) * B(j) * B(i) == B(j) * B(i) * B(j)
            @when (j == i + 1) B(i)' * B(j)' * B(i)' == B(j)' * B(i)' * B(j)'

            @when (j > i + 1) B(j) * B(i) => B(i) * B(j)
            @when (j > i + 1) B(j) * B(i)' => B(i)' * B(j)
            @when (j > i + 1) B(j)' * B(i) => B(i) * B(j)'
            @when (j > i + 1) B(j)' * B(i)' => B(i)' * B(j)'

            @when (j == i + 1) B(j) * B(i) * B(j) => B(i) * B(j) * B(i)
            @when (j == i + 1) B(j)' * B(i)' * B(j)' => B(i)' * B(j)' * B(i)'
        end
    end
    return chain
end
