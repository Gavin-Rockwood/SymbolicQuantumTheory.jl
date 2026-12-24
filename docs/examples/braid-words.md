# Simplifying braid words

Number four strands from left to right. The generator `B[i]` exchanges
strands at positions `i` and `i+1`. Its adjoint represents the reverse
crossing, so `B[i]' * B[i]` simplifies to the identity.

```@example example-braid-words
using SymbolicQuantumTheory

chain = BraidOperators(:four_strands, 4)
cancelled = simplify(chain.B[1]' * chain.B[1])
@assert cancelled == chain.B[1]^0 # hide
cancelled
```

Crossings of disjoint pairs can trade places. For overlapping pairs, the
braid relation exchanges three crossings at a time. Simplification
directs this triple from larger index first to smaller index first.
The following
products use pairs $(3,4)$ and $(1,2)$ for the distant exchange, and
$(2,3)$ and $(1,2)$ for the adjacent triple.

```@example example-braid-words
distant = simplify(chain.B[3]' * chain.B[1])
triple = simplify(chain.B[2] * chain.B[1] * chain.B[2])
@assert distant == chain.B[1] * chain.B[3]' # hide
@assert triple == chain.B[1] * chain.B[2] * chain.B[1] # hide
(; distant, triple)
```

## Check the identities with matrices

Swapping the corresponding columns of the identity matrix gives
ordinary swaps $P_i$. The phase-weighted swaps $iP_i$ also satisfy the
distant exchange and the adjacent braid relation. The same word
$B_1^2$ maps to $+I$ with the first choice and $-I$ with the second.
These identities depend on the representation. The abstract square
stays as written.

```@example example-braid-words
using LinearAlgebra: I

identity_matrix = Matrix{Complex{Int}}(I, 4, 4)
P1 = identity_matrix[:, [2, 1, 3, 4]]
P2 = identity_matrix[:, [1, 3, 2, 4]]
P3 = identity_matrix[:, [1, 2, 4, 3]]
@assert P3 * P1 == P1 * P3
@assert P2 * P1 * P2 == P1 * P2 * P1
first, second, third = im * P1, im * P2, im * P3
@assert first' * first == identity_matrix
@assert third' * first == first * third'
@assert second * first * second == first * second * first
@assert second * first != first * second
@assert simplify(chain.B[1]^2) == chain.B[1]^2
@assert P1^2 == identity_matrix
@assert first^2 == -identity_matrix
(; ordinary_square=P1^2, phased_square=first^2)
```

The symbolic generators can be used independently of this matrix
representation. When the relation between two generator indices is
unknown, the product stays as written.

```@example example-braid-words
using Symbolics: @variables
@variables i j
pending = chain.B[j]' * chain.B[i]
@assert simplify(pending) == pending # hide
pending
```

These directed rules simplify common patterns. Deciding equality of
arbitrary braid words requires a more general algorithm. See [guarded indexed
relations](../guide/rewriting.md#Use-a-guarded-relation) for declaring
rules with index conditions, and [Fibonacci braids](fibonacci-braids.md)
for another representation on a two-dimensional fusion space.
