# Mathematical display

Quantum expressions use Julia's normal display interface: readable text in the
terminal and `text/latex` output in notebooks that support it. LaTeX export uses
[Latexify, as in Symbolics](https://docs.sciml.ai/Symbolics/stable/manual/io/).
`Latexify` and `LaTeXStrings` are direct package dependencies, so loading this
package enables Symbolics' corresponding extension for scalar coefficients too.

```julia
using SymbolicQuantumTheory
using Latexify

H = HilbertSpace(:spin; dimension=2, algebra=pauli_algebra())
s = operators(H)
psi = ket(:ψ, H)
expr = s.sx * psi

display(expr)                         # uses the frontend's supported MIME type
latexify(expr)                        # LaTeXString in an equation environment
latexify(expr; env=:raw)              # LaTeX fragment for embedding/export
repr(MIME"text/latex"(), expr)         # notebook math representation
```

Named operators and generators carry hats in both LaTeX and terminal output:
`Â`, `â†`, and `σ̂x` correspond to $\hat A$, $\hat a^\dagger$, and
$\hat\sigma_x$. In LaTeX, a multi-letter base uses `\widehat`, as in
$\widehat{AB}_i$. Subscripts, dagger markers, powers, mode labels, and space
labels remain outside the accent. For example, `n_charge` displays as
$\hat{n}_{\mathrm{charge}}$. Abstract typed endomorphisms also carry hats; general arrows
between distinct objects retain their map notation. State labels, scalar
parameters, and space names are not hatted. The identity keeps its distinct
$\mathbb I$ notation.

Scalar coefficients use parentheses only when their precedence requires them.
For example, `2A`, `A/2`, and `2im*A` display as $2\hat A$,
$\tfrac12\hat A$, and $2i\hat A$; `(1+2im)*A` displays as
$(1+2i)\hat A$. Symbolic sums such as `(α+β)*A` and operator sums remain grouped.
These are rendering choices, not algebraic rewrites.

For a generic `A`, `B`, and `C` on the same space, terminal output includes
`Â * |ψ⟩`, `(Â * B̂) * Ĉ`, and `Â * (B̂ * Ĉ)`. The two product groupings remain
visibly different. Repeated identical operator factors display as powers, so
`p*p` constructs `p^2`, displayed as `p̂^2`. Expansion distributes sums while retaining powers of
repeated factors: `(x+p)^2` expands to `x^2 + x*p + p*x + p^2`. Mixed products
retain their order and grouping.
Independent state factors use tensor-product notation; independent operator
factors use the compact space-label convention described below. The renderer covers bras,
kets, labeled generators, adjoints, sums, scaling, powers, exponentials, typed
identities, partial traces, and formal sums/integrals. Zero is displayed as `0`;
use `signature` to inspect its retained boundary information.

`position' * momentum` renders directly in its requested bra–ket order as a
scalar quantum expression. Conjugation swaps its operands. Collapsed unresolved
overlaps display as `𝕆(q | k)` through `QuantumDisplay`. For an unwrapped native
`Complex{Num}`, Symbolics/Latexify still controls real/imaginary formatting.
Explicit `real` and `imag` projections remain explicit. The notebook's labeled
result helper already uses the package view for native scalars.

The exported `hbar` scalar prints as `ℏ` in text and `\hbar` in LaTeX, including
inside coefficients and powers. Its symbolic name remains `hbar`, and substitution
continues to use the same exported value.

Scalar coefficients retain Symbolics/Latexify formatting, including fractions,
radicals, and Greek letters. Formal overlaps, traces, deltas, and accumulations
have quantum-aware scalar display hooks. Complex symbolic values may still show
Symbolics' real/imaginary decomposition; rendering does not change that scalar
representation. Arrays of `QExpr` support LaTeX display and `latexify` as well.

A bound index's scalar has display-name metadata, while its UUID-bearing identity
remains unchanged. Labels and family degeneracies are included in state output.
Printed names are not unique identifiers: two independent declarations may have
the same printed name. Compare the objects themselves when identity matters.

The example notebook calls `display(value)` instead of implementing its own
expression formatter. Its identity and state-notation sections include saved
text and LaTeX outputs, refreshed by executing all cells in order.

## Implementation

- `src/qexpression/display_context.jl`: the `QuantumDisplay` view and space-context inference.
- `src/qexpression/display.jl`: text/math traversal and notation, preserving grouping.
- `src/qexpression/latex.jl`: Latexify recipe and LaTeX MIME methods.
- `src/qexpression/scalar_display.jl`: Symbolics operation hooks and SymbolicUtils
  printing hooks specialized on this package's scalar function heads and index
  metadata. It does not replace generic `Num` or `BasicSymbolic` display methods.

The scalar hooks are checked against the pinned Symbolics 7.46.0 and
SymbolicUtils 4.51.0 APIs. Test them before broadening those dependency versions.

## Identity notation

An identity on a nonempty legacy space displays as `𝕀` in text and
$\mathbb{I}$ in LaTeX, without a space label. The empty-boundary scalar unit
displays as `1`, and a scaled scalar unit displays as just its coefficient.
In composite expressions, untouched identity factors are omitted in compact
display; explicit display retains them as $\hat{A}\otimes\mathbb{I}$.

The display does not change the operator's domain: use `signature` to inspect its
input and output spaces. Ordinary operators named `I` display as `Î`, and
typed zeros display as `0`. Identity multiplication and traces retain their
existing semantics.

## Eigenstate notation

Family names no longer appear as prefixes inside kets. Families carry immutable
`StateNotation` metadata with an optional outside qualifier. This keeps labels
separate from the notation used to identify their family.

| Family | Terminal | LaTeX notation |
| --- | --- | --- |
| Number | `\|1⟩` | $\lvert 1\rangle$ |
| Position | `\|q⟩_x` | $\lvert q\rangle_x$ |
| Momentum | `\|k⟩_p` | $\lvert k\rangle_p$ |
| Coherent | `\|α⟩_coh` | $\lvert\alpha\rangle_{\mathrm{coh}}$ |
| Angular momentum | `\|j, m⟩` | $\lvert j,m\rangle$ |
| Custom family | `\|λ⟩_energy` | $\lvert\lambda\rangle_{\mathrm{energy}}$ |
| With degeneracy | `\|λ; d⟩_energy` | $\lvert\lambda;d\rangle_{\mathrm{energy}}$ |

The coherent qualifier is retained for numeric amplitudes, so the coherent state
`|1⟩_coh` differs visibly from the number state `|1⟩`. Bras place their qualifier
on the left (`_x⟨q|`). Formal overlaps retain each side's qualifier, for example
${}_x\langle q\mid k\rangle_p$. Explicit scalar collapse changes the notation
but retains the full states, including their qualifiers, in the symbolic arguments.

Custom families default to their name as an upright qualifier. Configure them at
declaration time:

```julia
family = EigenFamily(H, :energy;
    notation=StateNotation(qualifier=:E, roman=false))
ket(family, 2)                       # |2⟩_E

bare = EigenFamily(H, :custom; notation=StateNotation())
ket(bare, 2)                         # |2⟩
```

`StateNotation(qualifier=:name)` uses upright LaTeX lettering by default;
`roman=false` treats the qualifier as a mathematical symbol. `qualifier=nothing`
omits it. No raw LaTeX is needed for these presets. Named kets such as `ket(:ψ,H)`
continue to display as $|\psi\rangle$.

The family owns the metadata; the shared renderer reads it for kets, bras, and
formal overlaps. State labels, degeneracy, normalization, signatures, identity,
and eigenvalue rules do not depend on it. Substitution and algebraic operations
preserve the family's notation automatically.

## Composite-space context and implicit identities

When an expression contains more than one space, non-identity operators carry
space labels. Independent operator factors use ordinary juxtaposition, and pure
identity factors are omitted. On a known joint space $H\otimes K$:

| Stored expression | Compact display |
| --- | --- |
| `A*identityoperator(K)` for `A` on `H` | $\hat{A}^{(H)}$ |
| `identityoperator(H)*B` for `B` on `K` | $\hat{B}^{(K)}$ |
| `A*B` on independent factors | $\hat{A}^{(H)}\hat{B}^{(K)}$ |
| `identityoperator(H)*identityoperator(K)` | $\mathbb{I}$ |

Single-space expressions omit support labels. The inferred context uses all
spaces in the surviving expression, including quantum operands embedded in scalar
coefficients, traces, and overlaps; it is not limited to the outer signature.
For example, `tr(B)*A` labels both operators when their spaces differ, even though
its operator signature mentions only `H`.

Supply a full space when it cannot be inferred, or request explicit stored tensor
factors through a presentation view:

```julia
H, K = HilbertSpace(:H), HilbertSpace(:K)
A = operator(:A, H)
embedded = A*identityoperator(K)

display(embedded)                                  # Â^(H)
display(QuantumDisplay(embedded; explicit=true))    # Â ⊗ 𝕀
display(QuantumDisplay(A; space=TensorSpace((H,K)))) # Â^(H)
latexify(QuantumDisplay(embedded; explicit=true))
```

`space` also accepts a tuple of spaces. It must include every space represented
in the expression. Supplying it is a display choice, not a mathematical embedding:
`signature(A)` remains `Signature(H,H)`. Use actual multiplication by identities
to construct the operator on the larger domain. Explicit mode shows stored
factors; it does not synthesize factors supplied only as display context.

Use `QuantumDisplay(scalar_expression)` for a scalar-only combination such as
`tr(A)+tr(B)` to infer and share the full context across its scalar terms.
Symbolics' native scalar display remains in charge outside this view, and each
quantum scalar call infers its own context. Inside a displayed `QExpr`, scalar
coefficients inherit the enclosing context automatically. Display options are
local to the view, with no global settings.

Identity omission applies only to disjoint endomorphism factors. Kets, bras,
contractions, and noncommuting product grouping retain their structure. Tensor
products of states still use $\otimes$. Outer-product operators are labeled as a
whole; generic maps with different input/output spaces show the direction, such
as $T^{(H\to K)}$. All-identity expressions remain $\mathbb{I}$, and operators
merely named `I` are never suppressed.
