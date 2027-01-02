# Indexed algebras, particle sectors and braids

**Design and delivery plan.** Use an ordinary Hilbert space and
one algebra with indexed operator families. A multiparticle constructor
supplies a particular set of rules and an occupation representation.
Fusion states provide a second example with different labels and
actions. Both use the same expression and rule machinery.
[Lattice geometry](#lattice-geometry) supplies spatial data to model builders.

The existing `BosonModes`, `FermionModes`, `Lattice` and explicit
matrix selections remain available. F2a introduced indexed relations,
F2b added domains for operator arguments, F2c introduced occupation
models and F2d added particle queries and sector selections.
The [worked examples](#teaching-sequence)
use the current public API. See the [delivery order](#delivery-order)
for the package work still to do.

## General indexed operators

An algebra can declare operator families and equations involving their
indices. F2b adds explicit index domains. The right side can contain other
operators. For example, in units with $\hbar=1$, local spins obey

$$
[S_i^x,S_j^y]=\mathrm i\,\delta_{ij}S_i^z.
$$

This equation needs neither a vacuum nor a particle count. The same
mechanism should accept multiple index labels, index-dependent scalar
coefficients and rules with hypotheses such as $i<j$. Use a rule only
when its hypotheses are established. Hold unresolved deltas and phases.
An equation can be recognized in either orientation. Reordering a longer
word needs a consistent choice of order to prevent rewrite cycles.

Build on the existing [family patterns](../../src/quantum/formalisms/canonical/algebras/parameterized_rules.jl).
The current [mode relation](../../src/quantum/formalisms/canonical/many_body/relations.jl)
uses a Boolean choice between commutation and anticommutation. Move the
general support for indexed equations into the algebra declaration
layer. Preserve the existing fast paths for exact bosons and fermions
where they follow from those declarations.

### Indexed declarations

Use `@algebra` as the entry point. Its sections bind labels on the
left of the rule. In a guarded declaration, `@when` precedes the
relation and uses these same labels.

| Intent | Example inside a declaration |
| --- | --- |
| Index an operator by mode and spin | `@operator c(i, σ)` |
| Give the existing bracket syntax indexed operands | `[Sx(i), Sy(j)] => im * delta(i, j) * Sz(i)` inside `@commutators` |
| Declare a unitary family | `@operator B(i) :unitary` |
| Express a conditional equality in `@relations` | `@when (abs(i-j) > 1) B(i)*B(j) == B(j)*B(i)` |
| Reuse a label in a longer relation | `@when (j == i+1) B(i)*B(j)*B(i) == B(j)*B(i)*B(j)` |
| Reduce a product inside a longer word | `E(i,j)*E(j,k) => E(i,k)` |

The [indexed parser](../../src/quantum/formalisms/canonical/algebras/indexed_relation_parser.jl)
reads `==` as declaration data. Both sides are words of operator
families with the same set of bound labels. Use `simplify(left - right)`
to check either orientation. Direct Julia equality still compares the
expressions structurally. A directed replacement `=>` needs a product
of at least two family operators on the left. Its right side can
contain scalar weights, sums and computed labels. The bracket section
accepts `[A(i), B(j)]`, `commutator(A(i), B(j))` and
`anticommutator(A(i), B(j))`. All three take a directed right side.

One guard can compare scalar index expressions using equality,
inequality or order. A guard can use arithmetic and `abs`. The parser
distinguishes bound labels from captured scalar parameters. The
declaration checks pattern shape, with concrete domain and endpoint
checks at application. Keep future constructors on the same rule
tables so they can supply rules without generating macro calls.

### Declarations and evaluation

1. **Bind names locally.** Each pattern binds the arguments of its
   operator families. Two occurrences of the same index must agree.
   A label such as $(i,\sigma)$ can combine a site and spin. Each
   argument has its own domain. Keep `D(α)` as an ordinary parameterized
   operator unless a domain for indexing or summation was declared.
   A free index, a bound sum index and a rule variable have distinct
   scopes. Rename binders before a substitution could capture a label.
2. **Match a finite word.** Start with existing products, commutators,
   anticommutators and adjoints. Accept a scalar, a word or a sum on the
   right. A scalar in an operator identity multiplies the identity on
   the matched endpoints. Check arity, declared names, domains and
   endpoints. Match within the declaring algebra instance. Keep the
   rest of a larger product in its original order.
3. **Check the hypotheses.** Use the current local `Relations` and
   declared index domains. Compare concrete indices directly. A proven
   guard allows the step, a disproven guard excludes it, and missing
   evidence leaves the guarded step pending. For example, absent a
   proof of $i\ne j$, a distinct-site exchange cannot discard a contact
   term. Never treat two different variable names as proof of inequality.
4. **Choose a direction.** An equality may be tested in either
   orientation. Only an explicitly directed rule or a decreasing
   ordering step may automatically rewrite a word. Use the existing
   [ordering machinery](../../src/quantum/formalisms/canonical/transformations/ordering.jl)
   for adjacent swaps. A braid relation can change three factors at
   once. Do not turn it into a pairwise swap. Preserve cycle detection
   and step limits. A local rewrite system need not decide every
   equality between long braid words.
5. **Share the execution path.** Compile declarations into the existing
   rule tables. Keep relation data inspectable so that adjoints, display
   and explicit ordering agree. Validate at declaration and at binding
   when a symbolic restriction becomes decidable. Ordinary `simplify`
   uses the [canonical scheduler](simplifier_implementation.md#stage-5-implementation).
   Preserve the single Hilbert endpoint, typed zeros and domain conditions.
   Reuse the existing closed procedure-loading mechanism for any saved
   rules. Never evaluate expressions loaded from files.

The first test outside particle physics is a local spin algebra. For
$i=j$ recover $\mathrm i S_i^z$. For distinct sites obtain a typed
zero. If equality is unknown, keep $\mathrm i\delta_{ij}S_i^z$.
Then bind one index inside a sum and check that the other stays free.
The first test beyond adjacent swaps is the three-strand braid below.

### F2a verification

The [local spin notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/indexed_spins.ipynb) covers
equal, distinct and unknown labels, a scoped equation, and a directed
rule requiring consecutive labels. The [indexed tests](../../test/quantum/canonical/indexed_relations.jl)
also check both orientations of a braid, instance isolation, typed
zeros, repeated indices and denominator conditions. The [fixed rule tests](../../test/quantum/canonical/algebra_simplification.jl)
preserve brackets such as `[A(1), B]` that refer to a specific member
of a family.

The [runtime probes](../../benchmark/expression_runtime.jl) cover a
symbolic spin commutator, the same commutator with a local equation,
and an exchange with a proven guard. Run with `--require-zero` to
check that simplifying these expressions stays within `QExpr`.

On Julia 1.13.2 the package passed 6,660 tests, including 82 indexed
checks. All 31 expression probes reported zero formal map calls.
Both Symbolics import orders passed, the ambiguity check reported
zero conflicts and the VitePress build completed.

### Index domains and held sums

The [site and spin example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/indexed_sums.ipynb) declares
`@operator c(i ∈ 1:L, σ ∈ (-1, 1))`. The summation variables can have
different names from these arguments. In `sum(c(i,σ)' * c(j,σ), (i,σ))`
the first argument supplies the site range and the second supplies both
spin values. The source site `j` and the upper bound `L` remain free.

The [inference code](../../src/quantum/formalisms/canonical/many_body/sums.jl)
uses direct occurrences of each requested variable. A bare argument
like `α` in `D(α)` carries no domain. For a shifted label like `i+1`,
conflicting declarations or different systems, supply an explicit
domain. Use a symbol such as `:sites` to name an unspecified set.
The [declaration tests](../../test/quantum/canonical/operator_domains.jl)
and [sum tests](../../test/quantum/canonical/indexed_sums.jl) exercise
these cases and substitutions that could capture a dummy variable.

The built-in modes accept a symbolic site count. Its role is a formal
upper bound. A concrete count must be a positive integer. Substitution
in a sum specializes its range and leaves the original algebra intact.
Use a concrete mode instance when the full finite occupation basis
is needed. See the [mode tests](../../test/quantum/canonical/many_body.jl).

### F2b verification

Run the [indexed sum notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/indexed_sums.ipynb) in a
fresh Julia session with default optimization. In Julia 1.13.2 the first
adjoint triggered prolonged inference through the declaration lookup.
Both automatic and lazy adjoints now use a [shared lookup](../../src/quantum/expressions/qexpr.jl)
that keeps the choice of rule at runtime. Replaying the complete notebook
also exercises the first call to `free_indices`, which showed the same
problem in isolation.

The [instrumented calculation](../../benchmark/expression_runtime.jl)
infers two domains, checks the free upper bound, substitutes two sites
and expands four terms. The 32 expression probes recorded zero formal
map calls. The indexed spin, two-fermion and boson hopping notebooks
also passed with default optimization. Both Symbolics import orders
passed and the ambiguity check found no conflicts.

## Multiparticle wrapper

Use `multiparticle(θ, L; max_occupation=nothing, name=:multiparticle)`.
It returns a reusable `QAlgebra` with an annihilator `a(i)`, a number
operator `N(i)`, an occupation basis `fock` and a `vacuum`. Use a
different name for each independent system. The site count $L$ can be
a positive integer, a formal symbolic upper bound or omitted. Distinguish
symbolic $L$ with a declared domain $1,\ldots,L$ from an unspecified
index set. Retain the former as a bound of sums even when enumeration
is impossible. A plain `Num` does not establish integrality by itself.
Keep $L$ distinct from the particle total and the per-site cap.

### Exchange on an ordered chain

For the standard Hilbert adjoint, consider the mixed relation

$$
a_i a_j^\dagger-q_{ij}a_j^\dagger a_i=\delta_{ij}I.
$$

Taking the adjoint interchanges the indices and conjugates the
coefficient. Hence a consistent rule for nonzero exchanged products
needs $q_{ji}=\overline{q_{ij}}$. A constant unit phase for all pairs
works for $+1$ and $-1$. At equal indices both products are self-adjoint,
so a general complex phase also fails locally.

Use the [one-dimensional anyon convention, Eq. (2)](https://arxiv.org/pdf/1604.02466#page=3)
with real $\theta$. For distinct ordered sites set

$$
q_{ij}=e^{\mathrm i\theta\,\operatorname{sgn}(j-i)},\qquad
a_i a_j^\dagger=q_{ij} a_j^\dagger a_i,\qquad
a_i a_j=\overline{q_{ij}}a_j a_i.
$$

Obtain the creator relations by adjunction. An independent check is to
act with $a_i$ on an occupation ket. Multiply the ordinary local
lowering coefficient by
$\exp(-\mathrm i\theta\sum_{k<i}n_k)$. Raising uses the conjugate
phase. Test both orders with $\theta=\pi/2$, since the endpoints alone
cannot catch a reversed phase. The choice of order is part of this
representation. A general indexed algebra need not assume ordered sites.

### Equal sites and occupation

Choose the local ladder independently of exchange between distinct
sites. Fixing the angle alone leaves the local ladder unbounded.

| Call | Distinct sites | Same site |
| --- | --- | --- |
| `multiparticle(0, L)` | Commute | Ordinary unbounded oscillator |
| `multiparticle(π, L)` | Anticommute | Unbounded oscillator, giving pseudofermions |
| `multiparticle(π, L; max_occupation=1)` | Anticommute | Occupations 0 and 1, $\{a_i,a_i^\dagger\}=I$, $a_i^2=0$ |
| `multiparticle(0, L; max_occupation=1)` | Commute | Same local two-state ladder |
| `multiparticle(θ, L; max_occupation=K)` | Ordered phase | Ladder with highest occupation $K$ |

Treat the cap as an inclusive maximum. With ordinary square-root
coefficients and a finite cap, $[a_i,a_i^\dagger]=I-(K+1)P_{i,K}$,
where $P_{i,K}$ selects occupation $K$ at site $i$ with all spectators
unchanged. The last row can describe models beyond fermions even when
the distinct-site phase is $-1$. Retain `BosonModes` and `FermionModes`
as the familiar exact specializations.

A capped instance exposes the top-occupation projector as `Pmax(i)`.
On a state with $n_i=K$, the commutator has eigenvalue $-K$.
At $K=0$ the vacuum is the only state, the projector is the identity
and both ladders annihilate the vacuum. This case also tests the
contraction of an annihilator and creator against the vacuum.

`FermionModes` supplies both $\pi$ and a cap of one, keeping its `c`
family and existing syntax. Likewise `BosonModes` supplies zero angle
and the unbounded ladder. Preserve exact phases at special angles.
Avoid testing floating-point proximity to decide whether an algebra
is fermionic.

### F2c verification

The [short notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/multiparticle.ipynb) checks
opposite phases for creation and annihilation. The [exchange article](../../docs/examples/anyon-exchange.md)
builds a second representation by multiplying the bosonic ladder by
a diagonal phase matrix. Its rows and columns provide an independent
check on the ordered-site convention.

The [exchange tests](../../test/quantum/canonical/mode_exchange.jl)
use `simplify` to check weighted identities and `order_operators` to
request a specific orientation. They also check the symbolic-angle
round trip $a_2^\dagger a_2|1,n\rangle=n|1,n\rangle$ for $n=1,2$.
The coefficient pass separates a numeric amplitude from a phase when
the phase has proven unit modulus. This lets a linear operator act
on its ket and the inverse phases cancel. The [runtime probes](../../benchmark/expression_runtime.jl)
check this composition, the two ordered phases, the occupation cap
and a symbolic matrix element without constructing formal maps.

On Julia 1.13.2, all 6,893 tests passed and all 36 runtime probes
reported zero formal map calls. Both import orders with Symbolics
passed and the ambiguity check found no conflicting methods. The
multiparticle, two-fermion and boson hopping notebooks ran in fresh
Julia sessions at default optimization.

## Occupation representations and sectors

Keep the existing declaration `b = BosonModes(:b, 2)`. It gives one
algebra with two indexed modes. The 2 counts modes. Particle number
can change freely.

For the usual boson and fermion representations, one can additionally
identify the occupation space with a Fock construction. This is optional
mathematical structure. Let $h$ be the one-particle Hilbert space.
For a specified set of
orthonormal modes $I$, use $h = \ell^2(I)$. For an unspecified set,
leave $I$ formal. In these representations `b.space` has the form

$$
\mathcal F_\pm(h) = \bigoplus_{n=0}^{\infty} \mathcal H_n,
\qquad
\mathcal H_n =
\begin{cases}
\operatorname{Sym}^n h & \text{for bosons},\\
\bigwedge^n h & \text{for fermions}.
\end{cases}
$$

Both constructions have $\mathcal H_0=\mathbb C|0\rangle$ and
$\mathcal H_1\simeq h$. For $m$ fermionic modes the sectors above $m$
vanish. Occupation kets give normalized basis vectors. The existing
increasing mode order fixes the fermionic sign convention.

Give each sector a parent and a particle count. It is a subspace of
the parent system. It must never appear as another independent tensor
factor alongside its parent. The inclusion $\iota_n$ embeds its states
in Fock space, and $P_n=\iota_n\iota_n^\dagger$ projects onto it.
An ordinary occupation ket keeps the parent endpoint. Membership in a
sector is knowledge about the ket, so adding kets with different totals
still works. A superposition need not have a definite particle number.

### What the algebra knows

Keep a single set of indexed operator rules for the system. The algebra
supplies the mode actions, exchange relations and adjoints. A lattice
can supply the mode labels.
Changing its bonds alone changes the hopping Hamiltonian, leaving the
space and algebra intact.

Use `particle_number(ψ)` for the total on an occupation ket and
`particle_change(A)` for the change induced by an operator. An
annihilator has change $-1$, a creator $+1$ and a number operator
$0$. Changes add in products and reverse under adjoint. A sum has
a definite change only when its surviving terms agree. A result of
`nothing` leaves the question open. In particular, a drive
$a_1+a_1^\dagger$ has two possible changes. Its diagonal blocks
vanish, but it can take a state out of a fixed sector.

For a definite change $d$, acting on a state of total $n$ can give
only zero or a state of total $n+d$. A matrix element in row $m$
therefore vanishes whenever $m\ne n+d$. Apply this test to the
complete operator after validating the selected systems.

For bosons the exact ladder rules hold on the invariant span of finite
occupation kets. Declaring a completed Hilbert space does not prove
every ladder operator is bounded or defined everywhere. With unspecified
modes, a nonzero occupation background remains formal. Infer a finite
total only when the assignments and the size of the background justify
it. Preserve uncertainty about coincident symbolic labels.

### The two-mode test

For two bosons in two modes, the sector has basis
$|2,0\rangle, |1,1\rangle, |0,2\rangle$. The hop
$a_1^\dagger a_2$ takes $|1,1\rangle$ through $|1,0\rangle$ to
$\sqrt{2}|2,0\rangle$. The intermediate state is in the one-particle
sector. Projecting each ladder separately into the two-particle sector
would incorrectly give zero.

`sector(b, 2)` selects the subspace. A call such as
`operator_matrix(H, sector(b, 2))` takes the block of the
**whole** expression. For different target and source sectors the
block is $\iota_m^\dagger H\iota_n$. This also gives rectangular
creation and annihilation matrices. For the hop above, composing blocks
through the one-particle sector must agree with the whole product.
Calling a diagonal block a restriction of the dynamics requires evidence
that the Hamiltonian preserves the sector.

### Three different selections

On two bosonic modes the following questions have different answers.

| Question | Selection | States |
| --- | --- | ---: |
| Where can exactly two particles sit? | $n_1+n_2=2$ | 3 |
| What if up to two particles are available? | $n_1+n_2\le 2$ | 6 |
| What if each mode can hold at most two? | $n_1,n_2\le 2$ | 9 |

Use `sector(b, 2)` for the first choice and `sector(b, 0:2)` for the
second. For the third, pass `labels=(0:2, 0:2)` to the ordinary
`b.fock` matrix calculation. All three selections use the same ladder
actions.

Use `length(s)` to count the states before constructing a matrix.
For $L$ unbounded modes the fixed-total count is
$\binom{n+L-1}{L-1}$. For a local cap $K$ it is the coefficient of
$x^n$ in $(1+x+\cdots+x^K)^L$. A sector above $LK$ is empty.
The ordered list from `occupation_labels(s)` runs through increasing
totals. Within a total it starts with the largest allowed occupation
of site 1, then of site 2, and so on. An unspecified mode set cannot
be enumerated from a finite particle bound alone. The vacuum is a
useful exception.

Keep matrix selection separate from an explicit local cap. Multiplying
compressed ladders inserts projections between factors. In one mode
the commutator of compressed ladders is $I-(K+1)|K\rangle\langle K|$.
Taking the same block of the exact commutator gives $I$. For a total
particle cutoff across multiple modes, use the actual projection.
The single-mode boundary term does not describe that case.

### F2d verification

The [particle tests](../../test/quantum/canonical/particles.jl)
exercise one declared mode system at a time. For an expression such
as `sum(b.a[i]' * b.a[j], (i, j))`, the body establishes a change
of zero without enumerating sites. An arbitrary Julia callback can
choose different operators for different inputs. The query returns
`nothing` without calling it.

The [selection tests](../../test/quantum/canonical/sector_selections.jl)
cover counts, label order, empty sectors, overflow and formal vacua.
A separate enumeration checked 2,550 counts and label lists for one
to five sites and local caps from zero to four.

The [block tests](../../test/quantum/canonical/sector_matrices.jl)
check both directions of an anyon transition, a fermionic sign, a
mixed drive and the bosonic hop. In the [V1 two-mode example](../../V1/examples/occupation_and_multimode.ipynb)
the forward and reverse exchanges have opposite local changes. Both
have total change zero. On the ordered two-particle basis the first
number operator has diagonal $(2,1,0)$.

On Julia 1.13.2, all 7,028 tests passed. All 38 symbolic runtime
probes reported zero formal map calls. The fresh Symbolics imports
passed in both orders and the ambiguity check found no conflicts.
The [notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/occupation_sectors.ipynb) ran at default
optimization and the VitePress build passed.

## Non-Abelian exchange

### Abstract braid relations

An indexed family of unitary operators $B_i$ exchanges neighboring
strands $i$ and $i+1$. For $n$ strands, $1\le i<n$. In a fixed
representation on identical strands require

$$
\begin{aligned}
B_i^\dagger B_i &= B_i B_i^\dagger=I,\\
B_i B_j &= B_j B_i && (|i-j|>1),\\
B_i B_{i+1} B_i &= B_{i+1} B_i B_{i+1}.
\end{aligned}
$$

The inverse reverses an exchange. A second exchange in the same
direction need not undo the first. Thus $B_i^2$ stays in the word.
The guard on distant strands is essential. For three strands the two
generators are adjacent and can fail to commute.

The [declaration](../../src/quantum/formalisms/canonical/many_body/braids.jl)
uses `BraidOperators(:chain, n)` with a concrete strand count of at
least two or a symbolic count. On four strands, the last generator
is `chain.B[3]`. A generator acts at positions $i$ and $i+1$ in one
system. Each product is an ordinary quantum expression.

The equality $B_iB_j=B_jB_i$ requires only evidence of separation.
Choosing which word to write also requires evidence of order. When
$j>i+1$, simplification puts $i$ first for both directions of each
crossing. When $j=i+1$, the triple starting with $j$ becomes the
triple starting with $i$. Its inverse follows the same convention.
Both moves decrease the sequence of indices in lexicographic order.
These directed rules do not guarantee a unique form for every word.

### F2e verification

The [family tests](../../test/quantum/canonical/braid_operators.jl)
cover index bounds, sums, substitution and reuse. The [word tests](../../test/quantum/canonical/braid_words.jl)
check inverse cancellation, powers and scoped facts. A fact that two
indices agree can cancel a unitary with its inverse for that call.
Reversing the difference inside an absolute value leaves its magnitude
unchanged. Neither fact authorizes an unsupported adjacent swap.

The [matrix comparison](../../test/quantum/canonical/braid_representation.jl)
illustrates why a [presentation and a representation](../core/algebra/presentations.md#a-group-its-operators-and-their-linear-combinations)
need separate identities. The current constructor declares relations
between symbolic unitary operators. The planned core extension will
also make the abstract group and its actions available independently.

All 7,155 tests passed on Julia 1.13.2. The 40 symbolic runtime
probes reported zero formal map calls. Both Symbolics import orders
passed with no method ambiguities. The [short notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/braid_words.ipynb)
ran in a fresh session at default optimization and the documentation
build passed.

### A representation on fusion states

Start with [three Fibonacci anyons](../../docs/examples/fibonacci-braids.md)
of charge $\tau$ and total charge $\tau$. The rule
$\tau\times\tau=1+\tau$ gives two channels for the first pair.
Treat the channel as an ordinary basis label. A change of pairing $F$
lets the two exchange operators act as $B_1=R$ and $B_2=FRF^{-1}$
in the convention of [Trebst et al., equations 2.4–2.8](https://arxiv.org/pdf/0902.3275).
Compare the actions on both basis kets with independent matrices.
This is a finite example of a representation of the abstract relations.
It needs neither a site occupation operator nor an exchange angle.

For a reusable construction, separate the following data.

| Data | Meaning | First check |
| --- | --- | --- |
| Charges, vacuum and fusion multiplicities $N_{ab}^c$ | Allowed outcomes when $a$ and $b$ fuse | Reject forbidden paths. Keep a multiplicity label when a channel occurs more than once. |
| Ordered external charges, total charge and fusion tree | Choice of basis for a fixed space of states | Three $\tau$ particles have two paths to $\tau$ and one to $1$. |
| $F$ | Change between two ways to group the charges | A move and its inverse restore every basis vector. |
| $R$ | Oriented exchange on a specified channel | Reversing the braid undoes it. Track the target ordering for unlike charges. |

Preserve the fusion tree as **basis data**. QExpr products still
flatten associatively. Different pairings of charges can give different
coordinates for the same state. A change of pairing requires an
explicit basis transformation. Treating each anyon as an independent
tensor factor would give the wrong state count.

First accept user-supplied finite data. Check dimensions, channel
compatibility and unitarity. Verify pentagon and hexagon consistency
before certifying general recoupling and braiding. A three-strand
numerical check alone gives evidence only for that representation.
Keep unverified symbolic conditions visible. Inferring fusion data
from an angle or solving arbitrary consistency equations is outside
this delivery.

### F2f verification

[`FusionSector`](../../src/quantum/formalisms/canonical/many_body/fusion.jl)
represents three identical charges at a fixed total charge. It checks the
complete path lists and retains their order separately in both bases. A path
`(c, μ, ν)` records the intermediate charge and the two fusion-vertex labels.
Use `sector.F` to convert coordinates and `sector.B[1]` or `sector.B[2]` to
apply an exchange. The [sector tests](../../test/quantum/canonical/fusion_states.jl)
compare the Fibonacci exchanges and inverse moves against independent matrices.
Rephasing the recoupling matrix checks the direction of the coordinate change.
An independent multiplicity fixture checks that a nondiagonal exchange block
acts on `μ` while preserving `ν`, even when the two path orders differ.

[`FusionTreeSector`](../../src/quantum/formalisms/canonical/many_body/fusion_trees.jl)
extends the fixed-total construction to all five binary trees for four
identical charges. Recoupling uses local F blocks and preserves the charge
and multiplicity labels of spectator vertices. The constructor checks the
pentagon, adjacent braid relations, and distant commutation in that sector.
The [four-anyon tests](../../test/quantum/canonical/four_anyon_fusion.jl)
compare all five Fibonacci bases and independently check multiplicity labels.

[`OrderedFusionSector`](../../src/quantum/formalisms/canonical/many_body/ordered_fusion.jl)
represents three external charges in their distinct orderings at fixed total
charge. Each ordering has its own space and recoupling matrix.
`fusion_exchange(model, order, i)` maps the supplied order to its adjacent
swap. Positive exchanges use oriented R blocks. Inverse exchanges use the
adjoint of the positive map in the opposite direction. The constructor
compares the braid routes between the same ordered endpoints. The
[ordered-sector tests](../../test/quantum/canonical/ordered_fusion.jl) cover
both directions, cross-space products, and pair multiplicity.

Larger ordered fusion trees and category-wide pentagon and hexagon
verification remain future work.

## Lattice geometry

Three kinds of information often use the same integers in a notebook.
Keep their roles separate.

| Information | Owner | Example |
| --- | --- | --- |
| Index domain and any chosen total order | Algebra or representation | A mode can have a spin label. An ordered chain fixes the sign of an exchange phase. |
| Connectivity | Existing [lattice](../../src/core/lattices/connectivity.jl) and Hamiltonian | Change a chain into a ring by adding a bond. Keep the same ladder actions. |
| Embedding, lengths, directions and periodic images | [Lattice geometry](../../src/core/lattices/geometry.jl) | Evaluate a hopping amplitude from the displacement of an oriented link. |

Keep `sites`, `bonds`, the existing grid and periodic constructors,
and explicit edge lists working throughout. Their sorted edge pairs
encode undirected adjacency. Never use that sorting to choose a braid
orientation. The order of the strands in a braid also differs from
the numbering of lattice sites. Closing a chain into a ring does not
determine the phase across the closing bond.

[`hopping_hamiltonian`](../../src/quantum/formalisms/canonical/many_body/hopping.jl)
uses each oriented link and its adjoint on the existing mode algebra.
The [hopping tests](../../test/quantum/canonical/lattice_hopping.jl) place the
same graph at two spacings and check the change in hopping strengths,
along with distinct periodic image contributions.
[`LatticePath`](../../src/core/lattices/paths.jl) keeps oriented link
identities and periodic winding. Tests check that site rephasing preserves
the closed hopping product and its normalized flux phase.

[`LatticeComplex`](../../src/core/lattices/complexes.jl) attaches explicit
plaquettes with closed, zero-winding boundaries. `boundary_matrix` gives
the sparse signed vertex–edge and edge–face incidence matrices in stored
link order. The [periodic toric-code fixture](../../test/quantum/canonical/lattice_complex.jl)
checks boundary cancellation, two encoded qubits, and the vertex and
plaquette syndromes of single-link Pauli errors. Its Pauli matrices use a
common explicit edge order because symbolic simplification preserves the
written order of factors on different spaces.

[`bond_current`](../../src/quantum/formalisms/canonical/many_body/hopping.jl)
gives the oriented particle current of a single link. In the
[current tests](../../test/quantum/canonical/bond_current.jl), the signed
sum into each vertex equals the number-operator time derivative for both
bosons and fermions. Parallel images carry separate currents, and a
self-image link contributes zero to the site's net inflow.

[`peierls_probe`](../../src/quantum/formalisms/canonical/many_body/hopping.jl)
uses the projected displacement of each physical image link to build the
zero-probe Hamiltonian, total current, and diamagnetic term. The
[probe tests](../../test/quantum/canonical/peierls_probe.jl) check the two
derivatives against finite phase shifts and include seams, reversed
declarations, and periodic self-links.

[`longitudinal_conductivity`](../../src/quantum/formalisms/canonical/many_body/conductivity.jl)
uses these matrices in a finite sector with a unique ground state.
It evaluates zero-temperature response over a frequency grid from one
eigensystem and returns the ground-state energy curvature. The
[response tests](../../test/quantum/canonical/conductivity.jl) check zero
static curvature on an open bond and compare the periodic-ring result to
independent ground-energy finite differences.

[`CSSCode`](../../src/quantum/qec/css.jl) accepts binary check matrices or
builds them from the lattice boundaries modulo two. It checks their
orthogonality and exposes the logical-qubit count and error syndromes.
The [CSS tests](../../test/quantum/qec/css.jl) cover the binary interface,
and the periodic toric-code fixture checks it against Pauli matrices in
the common edge order.

General response models, error decoding, and the conversion of spatial
trajectories to braid words remain separate work.

## Package boundaries

The current [mode constructor](../../src/quantum/formalisms/canonical/many_body/modes.jl)
uses a named Hilbert space and stores statistics and mode count in the
declaration. Keep that division of responsibilities. Preserve copying
to a new system and consistent identity for repeated declarations.
Check incompatible declarations under the same system name explicitly.

Keep generic subspaces, inclusions, direct sums and permutation actions
in core. Canonical mechanics assigns their physical roles. The shared
simplifier uses local facts from the declaration and the usual endpoints.
Reserve formal construction for explicit realization and declaration
checks. Extend the [matrix selection path](../../src/quantum/formalisms/canonical/representations/operator_matrices.jl)
for finite sectors. No second evaluation algorithm is needed.

## Delivery order

Each row is a separate piece of work. The braid branch can start
after indexed relations. It has no dependency on occupation sectors,
Wick expansion or lattice geometry.

| Stage | Depends on | Deliver and verify |
| --- | --- | --- |
| F2a · Indexed relations (complete) | Existing family rules | The [indexed declaration parser](../../src/quantum/formalisms/canonical/algebras/indexed_relation_parser.jl) and matcher support repeated labels, typed right sides and scoped guards. The [tests](../../test/quantum/canonical/indexed_relations.jl) cover local spins, conditional swaps, three-factor braids and invalid declarations. |
| F2b · Index domains (complete) | F2a | User families and modes share [held sum inference](#index-domains-and-held-sums). Omitted, symbolic and concrete sizes are distinct. Only explicit expansion enumerates finite labels. |
| F2c · Occupation models (complete) | F2a–b | The [shared declarations](../../src/quantum/formalisms/canonical/many_body/modes.jl) build the multiparticle, boson and fermion models. The [matrix checks](../../test/quantum/canonical/multiparticle.jl) cover exchange phases in both directions, finite caps including zero, vacuum, exact ladders and symbolic sites. |
| F2d · Sector selections (complete) | F2c | [Particle queries and sector blocks](#f2d-verification) preserve intermediate states and distinguish total cutoffs from local occupation caps. |
| F2e · Braid words (complete) | F2a | [Guarded braid relations](#f2e-verification) handle inverse cancellation, distant commutation and adjacent triples. Independent matrices show that adjacent exchanges can fail to commute. |
| F2f · Fusion states | F2e | Declare channel bases and supplied $F,R$ actions, starting with a fixed Fibonacci sector. Extend to multiplicities and alternate trees after the two-state example passes. Check invalid paths and incoherent data. |
| F2g · Geometry | Stable indexed and exchange examples | Design geometric inputs independently of the existing graph. Test the two-spacing example before adding spatial path operations. |

For each stage, assign code and tests to Sol agents. Exercise the
public syntax and compare with a small independent construction.
Run the [verification procedure](../implementation.md#how-to-verify-a-phase),
including the [runtime probe](../../benchmark/expression_runtime.jl)
with `--require-zero`. Adding a symbolic site count must not increase
work in proportion to the count when simplifying a fixed word.
Check fresh imports and the existing boson and fermion examples.
Keep F3 ordering and Wick work separate. It can use the completed
mode rules without waiting for the fusion branch.

## Teaching sequence

Start by asking the reader to predict a single matrix element or a
sign. Derive it by hand, run the example and change one ingredient.
The current articles are independent checks when new APIs arrive.

| Lesson | Question to test |
| --- | --- |
| [Local spin commutators](../../docs/examples/indexed-spins.md) and [guarded words](../../docs/guide/rewriting.md#Use-a-guarded-relation) | When can we simplify an expression before knowing either index? |
| [Sites and spin](../../docs/guide/sums.md#Sum-over-sites-and-spin-labels) | Which labels remain free in a sum over destination sites and spins? |
| [Boson and fermion modes](../../docs/guide/many-body.md) | Why does reversing fermionic creation order change the sign? |
| [Hopping](../../docs/examples/lattice-hopping.md) | What changes when one bond closes the chain? |
| [Occupation sectors](../../docs/examples/occupation-sectors.md) | How does a missing vacuum state erase a hopping amplitude? |
| [Anyon exchange](../../docs/examples/anyon-exchange.md) | Which direction gives $+\mathrm i$, and can two pseudofermions occupy one site? |
| [Braid words](../../docs/examples/braid-words.md) | Which crossings can you swap, and when must you exchange a triple instead? |
| [Fibonacci braids](../../docs/examples/fibonacci-braids.md) | How can two generators obey the braid relation while failing to commute? |

The [sector notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/occupation_sectors.ipynb) compares
the whole hop with a product of rectangular blocks through the vacuum.
With F2f show how an abstract braid word acts on each fusion channel.
Keep new syntax in this plan until its executable examples pass.
