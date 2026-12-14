# Static Schrieffer–Wolff transformations

`schrieffer_wolff` chooses an anti-Hermitian generator for the existing
`power_series(exp(S)*H*exp(-S); ...)` machinery. It returns ordinary operator
expressions, with a result record to keep the generator, assumptions and
calculated order together. There is no separate perturbation-expression type.

For a real formal parameter λ, write

```math
H(λ)=H_0+\sum_{n\ge1}λ^n H_n,\qquad S(λ)=\sum_{n\ge1}λ^n S_n.
```

At order n, expand using the already calculated generator coefficients, call the
remaining coefficient Rₙ, and solve `[H0,Sn] = offdiagonalpart(Rn, blocks)`.
With our convention `exp(S)*H*exp(-S)`, the added `[Sn,H0]` cancels that coupling.
Each coefficient must satisfy `Sn' == -Sn` and `diagonalpart(Sn,blocks) == 0`.
The driver independently verifies the solver's equation and cancellation through
every calculated order.

## Start with a prescribed generator

To check a transformation before choosing blocks or solving for a generator, use
`power_series` directly. For `H = H0 + y*V` and `S = y*S1 + y^2*S2`, with all four
operators independent of the real parameter `y`, compute:

```julia
P = power_series(exp(S)*H*exp(-S); parameter=y, order=3)
```

Writing `P = H0 + y*C1 + y^2*C2 + y^3*C3`, the coefficients are

```math
\begin{aligned}
C_1 &= V+[S_1,H_0],\\
C_2 &= [S_2,H_0]+[S_1,V]+\tfrac12[S_1,[S_1,H_0]],\\
C_3 &= [S_2,V]+\tfrac12\bigl([S_1,[S_2,H_0]]+[S_2,[S_1,H_0]]
       +[S_1,[S_1,V]]\bigr)+\tfrac16[S_1,[S_1,[S_1,H_0]]].
\end{aligned}
```

The generator stops at degree two, so there is no `[S3,H0]` term here. Both mixed
nestings must be retained when `S1` and `S2` do not commute. The returned polynomial
omits higher orders; it does not assert that they vanish. Hermitian `H0,V` and
anti-Hermitian `S1,S2` give a Hermitian polynomial for real `y`.

The runnable [prescribed similarity example](../../examples/series_and_calculus.ipynb)
checks these formulas with generic operators and uses a two-level example with
`H0=3σz/2`, `V=2σx/5+σz/7`, `S1=iσy/3`, and `S2=iσx/5`. Direct matrix
exponentials verify that halving `y` reduces the cubic approximation's error by
about sixteen. This is a local truncation check, not a convergence-radius claim.
The notebook shows the same workflow immediately before the SW examples.

A prescribed generator need not eliminate couplings. The block decomposition and
solver described below provide the additional information for that task.

## A complete two-level example

```julia
using SymbolicQuantumTheory
using Symbolics: @variables

h = HilbertSpace(:spin; algebra=pauli_algebra())
s = operators(h)
@variables λ Δ g
I = identityoperator(h)
blocks = BlockDecomposition(((I+s.sz)/2, (I-s.sz)/2))
sp = (s.sx + im*s.sy)/2
solver = EigenoperatorSolver((sp=>Δ, sp'=>-Δ))
H = (Δ/2)*s.sz + λ*g*s.sx
result = schrieffer_wolff(H; parameter=λ, order=4,
                         decomposition=blocks, solver)
drive = transform(s.sx, result; order=2)
```

The generator is `im*(λ*g/Δ - 4λ^3*g^3/(3Δ^3))*s.sy`, and the effective
Hamiltonian is `(Δ/2 + λ^2*g^2/Δ - λ^4*g^4/Δ^3)*s.sz`.
The drive becomes `(1-2λ^2*g^2/Δ^2)*s.sx + 2λ*g/Δ*s.sz` through second order.
Both Δ and −Δ are listed as nonzero denominator conditions (equivalent here).

## Choosing blocks and the ambient space

`BlockDecomposition((P1,P2,...))` verifies that the supplied operators are
Hermitian, idempotent, mutually orthogonal, and sum to the ambient identity.
It defines the diagonal part as `sum(P*A*P for P in projectors)`.

Alternatively, `BlockDecomposition(space, diagonal_callback)` specifies a linear,
adjoint-preserving projection directly. For spin blocks in a spin–oscillator
space, for example:

```julia
oscillator = ContinuousSpace(:oscillator)
o = operators(oscillator)
full = (h, oscillator)
Z = expand(s.sz; space=full)
blocks = BlockDecomposition(full, A -> (A + Z*A*Z)/2)
```

The callback receives an operator embedded in `full`; it must return an
endomorphism on that same space, or a scalar interpreted as a scalar identity.
The driver checks identity/zero preservation, idempotence, complementary-sector
annihilation and adjoint compatibility on the inputs it uses. Linearity is an
extension contract, not something finite symbolic checks can prove universally.
`H0` must already be block diagonal. Couplings *within* a retained block remain;
block diagonalization is not full diagonalization.

`diagonalpart(A,blocks)` and `offdiagonalpart(A,blocks)` also accept operators
supported on a subset of the declared space. All returned quantum expressions
keep the full ambient signature. Extracting `P*result.effective_hamiltonian*P`
selects a block in that space; changing to a smaller basis is a separate task.

## Solvers and denominator conditions

`EigenoperatorSolver((T1=>gap1,...))` verifies `[H0,Tj] == gapj*Tj` and that
all declared eigenoperators belong to the eliminated sector. It solves the
remainder in their scalar linear span, so eigenoperators may be sums such as
spin raising/lowering operators. Overcomplete declarations are allowed; free
coordinates are set to zero. With no declarations, `EigenoperatorSolver()` tries
to infer a scalar gap for each normalized monomial. This works for oscillator
ladder operators, but a Pauli x operator needs explicit raising/lowering terms.

Known zero gaps raise an error: resonant couplings need to remain in a block.
Unknown scalar gaps and symbolic elimination pivots are returned in
`result.denominators`, each required to be nonzero. These are formal conditions,
not numerical certifications of convergence or smallness. Occupation-dependent gaps use `OccupationSolver`, described below; the scalar
eigenoperator solver does not treat them as commuting numbers.

For an extension, implement

```julia
solve_generator(my_solver, H0, remainder, blocks; kwargs...)
```

or pass a callable accepting `(H0, remainder, blocks)`. Return
`GeneratorSolution(Sn; denominators=(...))`; a bare `QExpr` is allowed when the
solver introduces no denominator conditions. Custom solvers must report their
own conditions. The driver checks ambient signature, parameter independence,
anti-Hermiticity, off-diagonal gauge and the commutator equation even for custom
solvers. Unsupported terms or unverifiable equalities fail explicitly.

## Results, observables and scope

`SWResult` stores:

- `generator` and `generator_coefficients` (indexed from S₁);
- `transformed_hamiltonian` and its `effective_hamiltonian` block part;
- `residual`, the off-diagonal polynomial **through the requested order**;
- `parameter`, `order`, `decomposition` and nonzero `denominators`.

A zero residual does not assert exact diagonalization or provide a bound on the
omitted terms. `transform(A,result; order=result.order)` applies the same
`exp(S)*A*exp(-S)` expansion to an operator, including a parameter-dependent
drive. The requested order cannot exceed the generator order. It does not
project the operator or transform a state.

The static calculation expands at λ=0. It supports general
parameter-dependent input through the existing series engine and takes `H0`
from the zeroth coefficient. `max_steps`, `max_terms`, and `max_depth` bound
individual symbolic expansions. It does not infer a physical block selection or construct numerical truncations.
Time-dependent frames and SW use the extensions described below.

## Occupation-dependent gaps

For one unlabeled bosonic mode, `OccupationSolver(n)` handles `H0=E(n)` and
remainders written as ladder terms with functions on the right. It uses the same
SW driver and independently checked generator equation as `EigenoperatorSolver`.

```julia
osc = ContinuousSpace(:osc)
o = operators(osc)
@variables ω K λ g
H0 = ω*o.n + (K/2)*o.n*(o.n-1)
blocks = BlockDecomposition(osc, A -> occupation_diagonal(A, o.n))
solver = OccupationSolver(o.n; levels=0:6)
result = schrieffer_wolff(H0 + λ*g*(o.a+o.adag);
    parameter=λ, order=2, decomposition=blocks, solver)
drive = transform(o.a+o.adag, result; order=1)
```

Here `occupation_diagonal` retains zero occupation-change terms. Writing
`d(n)=ω+K*n`, the first generator coefficient is

```math
S_1=g\left[a^\dagger\frac{1}{d(n)}-a\frac{1}{d(n-1)}\right].
```

The second-order effective Hamiltonian is

```math
H_{\rm eff}=H_0+\lambda^2g^2\left[\frac{n}{d(n-1)}-\frac{n+1}{d(n)}\right].
```

The driver also computes a nonzero S₂ to cancel induced two-quantum couplings.
The transformed drive contains diagonal and two-quantum contributions at first
order. Both are illustrated in the [occupation and multimode notebook](../../examples/occupation_and_multimode.ipynb). Setting K=0 recovers the harmonic
oscillator displacement and constant energy shift −λ²g²/ω.

### Operator functions and ordering

`occupation_function(o.n, ν -> 1/(ω+K*ν))` is an ordinary `QExpr` representing
a function of n. Alternatively use `occupation_function(o.n, ν, expression)`
with an atomic real Symbolics variable ν. The coordinate is bound internally;
substitution and series expansion operate on the physical parameters, not that
bound coordinate. Functions support adjoints, powers, formal inverses, parameter
series, number-state action, and native terminal/LaTeX display. Known poles in
explicit number-state evaluation raise errors.

Explicit `expand` uses a single-oscillator function/ladder representation
when these nodes occur. It also accepts ordinary polynomial number/ladder terms
in the same expression. The canonical terms are Lₖ f(n), with
Lₖ=(a†)ᵏ for k≥0 and Lₖ=a⁻ᵏ for k<0. Thus

```math
a f(n)=f(n+1)a,\quad a^\dagger f(n)=f(n-1)a^\dagger,\qquad
[E(n),L_k f(n)]=L_k\,[E(n+k)-E(n)]\,f(n).
```

This preserves order when dividing by the gap. Scalar-function coefficients are
combined by symbolic rational simplification, and opposite ladders contract using
the exact falling/rising occupation factors. Existing ordinary negative-power
construction still requires declared invertibility; using an explicit function
is a formal domain assumption, not a new proof that n is globally invertible.

### Conditions and resonance checks

`result.denominators` may now include `OccupationDenominator` records with fields
`number`, `shift`, `gap`, and `levels`. A gap for shift k must be nonzero at every
integer source occupation n≥max(0,−k). The optional `levels` tuple records source
levels checked explicitly; it **does not** truncate the expression, relax the
remaining domain condition, or certify an infinite spectrum. Level checks with
unresolved symbolic parameters still leave nonzero assumptions.

Identically zero gaps are rejected. Concrete affine gaps are checked for physical
integer roots without a cutoff. Other nonlinear gaps are checked at supplied
levels, and retain formal domain conditions elsewhere. In particular, ω=2,K=−1
has a known one-quantum resonance at n=2 and is rejected. Unsupported or
unverifiable solver equations also fail explicitly.

For a lowering term the coefficient is required only on sources where the ladder
acts nontrivially. A formal inverse can have an excluded-level pole, such as
`a*(1/n)` at the vacuum. This is a transition-domain expression: it must be
restricted/extended on the annihilated states when constructing a matrix. It is
not a declaration of a globally defined inverse of n. The scalar function alone
still has its ordinary domain restrictions.

The scalar-number form supports one unlabeled bosonic number generator with the
built-in boson or canonical algebra; tuples support multiple modes as described below. Nonlinear functions need not be Kerr
polynomials, provided symbolic equalities can be verified. Independent identity
spectators can be retained in the ambient signature. Labeled fields, quadrature terms without conversion to ladders, unrecognized generic operators and custom rewrite rules in this function normal form are not yet
supported; such inputs fail explicitly. This solver does not infer resonant
blocks automatically or establish convergence bounds.

## Several occupation-dependent modes

Use an ordered tuple of distinct number operators and one callback argument per
mode. The functions remain ordinary QExpr values with the union of the modes'
spaces as their signature:

```julia
h1, h2 = ContinuousSpace(:one), ContinuousSpace(:two)
a, b = operators(h1), operators(h2)
ns = (a.n, b.n)
@variables ω1 ω2 K χ λ g
F = occupation_function(ns, (x,y) -> 1/(ω1+K*x+χ*y))
E = occupation_function(ns, (x,y) -> ω1*x+ω2*y+K*x*(x-1)/2+χ*x*y)
blocks = BlockDecomposition((h1,h2), A -> occupation_diagonal(A,ns))
solver = OccupationSolver(ns; levels=((0,1),(1,0),(1,1)))
T = a.adag*b.a
result = schrieffer_wolff(E+λ*g*(T+T'); parameter=λ, order=1,
                         decomposition=blocks, solver)
```

Each ladder shifts only its own coordinate. Explicit normalization uses a vector
k and a product of ladders Lₖ, with a scalar function of all occupations on the
right. Opposite ladders contract independently in each mode. The solver divides
by **E(n+k)−E(n)**, in that right-side convention. Functions on a subset of modes
can be combined with operators on the other modes; mode ordering is rebound
consistently during normalization. Joint number-state action, substitution,
adjoints, powers, scalar-parameter series and mathematical display are supported.

For a multimode condition, `OccupationDenominator.number` and `.shift` are tuples.
Each source coordinate must satisfy nᵢ≥max(0,−kᵢ). Checked `levels` are explicit
joint tuples; they are neither separate cutoffs nor a certification of the entire
integer lattice. The solver rejects identically zero gaps, tested-level zeros,
and concrete affine roots along physical coordinate rays from the minimum source
corner. General multivariate resonance sets remain nonzero conditions. Retaining
resonant sectors requires an appropriate block choice and solver; no automatic
resonant-block construction is performed.

The notebook contains a second-order exchange-coupled nonlinear example with
exact rational energy parameters and symbolic coupling. Rational parameters keep
the output and simplification manageable without introducing a numerical Hilbert
space truncation. Fully symbolic multi-mode fractions can grow quickly at higher
orders; the supplied expansion budgets do not bound the cost of a single scalar
rational simplification.

## Time-dependent frames and SW

The convention is **|ψ′⟩=U|ψ⟩**. Accordingly,

```math
H'=UHU^\dagger+i\hbar\dot U U^\dagger
   =UHU^\dagger-i\hbar U\dot U^\dagger.
```

`frame_transform(H,U; time=t, parameter=λ, order=N, hbar=1, space=nothing)`
returns the ordinary expression through order N at λ=0. Time and λ must be
distinct atomic real symbolic variables; hbar must be a finite real scalar
independent of both. The function embeds operands in the inferred or supplied
ambient space and verifies U U†=U† U=I through the requested order. A truncated
unitary polynomial is allowed when it satisfies that order-specific condition.
`differentiate(A,t)` preserves ordered products and differentiates scalar
coefficients, including occupation functions. Undeclared time-dependent atom
labels and unverified noncommuting exponential derivatives are rejected.

For U=exp(S) with zero constant generator coefficient and an anti-Hermitian
retained generator, the connection is calculated as

```math
\dot e^S e^{-S}=\sum_{j\ge0}\frac{1}{(j+1)!}\operatorname{ad}_S^j(\dot S).
```

This includes the commutator corrections when S and its derivative do not
commute. For general U, the series coefficients are differentiated and multiplied
in order. Nonzero zeroth-order frames are supported when the series and derivative
machinery can evaluate them. Passing exp(S₀+λS₁) with noncommuting S₀,S₁ retains
the existing operator-exponential series restrictions.

```julia
@variables t ν Δ λ g
h = HilbertSpace(:spin; algebra=pauli_algebra())
s = operators(h)
I = identityoperator(h)
blocks = BlockDecomposition(((I+s.sz)/2,(I-s.sz)/2))
sp = (s.sx+im*s.sy)/2
H = (Δ/2)*s.sz + λ*g*cos(ν*t)*s.sx
solver = HarmonicSolver((sp=>Δ,sp'=>-Δ))
result = schrieffer_wolff(H; parameter=λ, time=t, order=2,
                         decomposition=blocks, solver)
```

With `time=t`, the existing SW recursion solves
**[H0,Sn]−iℏ∂t Sn=off(Rn)** and independently checks that differential equation,
anti-Hermiticity, gauge, signature and residual cancellation. `SWResult` records
`time` and `hbar`; static results have `time === nothing`. Observables still use
`transform(A,result)`, which applies U A U† without the Hamiltonian connection.

### Harmonic analytic solvers

`HarmonicSolver(EigenoperatorSolver(...))`, or the tuple shorthand above,
uses time-independent scalar-gap eigenoperators and finite harmonic scalar
coefficients. A term exp(iνt) T has denominator **Δ+ℏν**. Sines, cosines,
complex phases, sums, products and nonnegative powers are decomposed using finite
Fourier arithmetic. Frequency and amplitude may be symbolic, but must be time
independent. Known zero denominators are rejected; unknown gaps are recorded.

`HarmonicSolver(OccupationSolver(ns; levels=...))` uses the same harmonic
machinery with occupation-dependent gaps **E(n+k)−E(n)+ℏν**, for one or several
modes. Conditions retain the physical source-transition domain and optional
joint-level checks. H0 must be time independent and diagonal in the specified
occupations.

These solvers choose a harmonic particular solution. They do not add arbitrary
homogeneous transients, solve secular resonant dynamics, infer boundary conditions,
or integrate a numerical ODE. General envelopes, chirps and time-dependent H0
require an extension implementing

```julia
solve_time_generator(my_solver,H0,remainder,blocks; time,hbar,kwargs...)
```

Return `GeneratorSolution(Sn; denominators=(...))` or a bare QExpr when there are
no new conditions. The driver verifies the differential equation independently.
A static solver is also accepted when both H0 and the remainder are independent
of time. General frame transformations are broader than these built-in SW solvers;
for example polynomial time dependence in an already specified S can be expanded
without solving a harmonic generator equation.

## Partial elimination and retained resonances

Use `transition_blocks` to select the operator transitions that remain in the
effective Hamiltonian. Selection is explicit; symbolic detunings never imply an
automatic near-resonance threshold. `retainedpart(A,blocks)` and
`eliminatedpart(A,blocks)` name the two sectors (aliases of `diagonalpart` and
`offdiagonalpart`). An arbitrary mask selects an operator sector; only suitable
conserved-quantity masks correspond to actual Hilbert-space blocks.

```julia
osc = ContinuousSpace(:osc)
spin = HilbertSpace(:spin; algebra=pauli_algebra())
o, s = operators(osc), operators(spin)
full = (osc,spin)
@variables ω Ω g λ
H0 = expand(ω*o.n;space=full) + expand((Ω/2)*s.sz;space=full)
H = H0 + λ*g*(o.a+o.adag)*s.sx
blocks = transition_blocks(full; occupations=(o.n,), spins=(s.sz,),
    retain = tr -> sum(tr.occupation_changes)+sum(tr.spin_changes)==0)
solver = TransitionSolver(; occupations=(o.n,), spins=(s.sz,))
result = schrieffer_wolff(H;parameter=λ,order=2,decomposition=blocks,solver)
```

The retained sector conserves total excitation. It contains exchange
`a*σplus + adag*σminus`, even at Ω=ω. Counter-rotating terms are eliminated using
the sum gap Ω+ω. Through second order,

```math
H_\mathrm{eff}=H_0+\lambda g(a\sigma_++a^\dagger\sigma_-)
 +\frac{\lambda^2g^2}{\Omega+\omega}
 \left[(n+\tfrac12)\sigma_z-\tfrac12\mathbb I\right].
```

The second generator coefficient removes induced two-quantum terms. A separate
full-elimination mask (all occupation/spin changes zero) also works away from
resonance, but correctly rejects Ω=ω. Retaining a resonance does not certify
strong-coupling validity: the *eliminated* sectors still need adequate gaps.

### Transition descriptors and mixed algebra

The predicate receives a `Transition` with:

- `occupations` and `occupation_changes`, in the supplied tuple order;
- `spins`, `spin_initial`, `spin_final`, and derived `spin_changes`;
- `frequency`, zero for static decomposition or the signed harmonic frequency.

Spin labels are excitation values: 0 has sz=−1, and 1 has sz=+1. Spelling out
`spins=(s.sz,)` selects that quantization axis. The predicate must return Bool and
make the same retention choice for a transition and its adjoint. Identity
preservation, idempotence and adjoint consistency are checked on encountered
inputs; these checks do not prove a user callback's purity or global linearity.

Mixed occupation-function products now normalize with exact Pauli matrix-unit
multiplication internally and return ordinary QExpr values in a Pauli basis.
Bosonic arguments shift independently, Pauli operators commute with functions
on other spaces, and repeated spin products reduce by the declared Pauli algebra.
This is exact for the declared bosonic/Pauli algebra; it does not approximate a
multilevel transmon as a spin automatically. Unrecognized generic operators,
labeled field modes and custom rules in this normal form still fail explicitly.

`TransitionSolver` requires H0 diagonal in the supplied number/sz basis. For an
occupation change k and spin source→target it solves with the right-side gap
**E_target(n+k)−E_source(n)**. Only the eliminated remainder reaches the solver.
`TransitionDenominator` records the descriptor, gap and optional checked source
`levels`; bosonic level checks use joint tuples, including for a single mode.
Physical source domains and unresolved multivariate resonances have the same
limitations as `OccupationDenominator`. Spin labels already specify the finite
source/target states. No numerical diagonalization is performed.

### Retaining selected harmonics

Supply `time=t` to `transition_blocks`, use the same time in SW, and wrap the
solver in `HarmonicSolver`. The projector decomposes finite harmonic coefficients
before applying the selector. For a driven spin with carrier ν:

```julia
blocks = transition_blocks(spin; spins=(s.sz,), time=t,
    retain = tr -> isequal(tr.frequency,-sum(tr.spin_changes)*ν))
solver = HarmonicSolver(TransitionSolver(;spins=(s.sz,)))
```

This retains zero-frequency spin-diagonal terms and the resonant rotating terms,
while removing the opposite harmonic and induced oscillatory diagonal terms.
The denominators for eliminated harmonics are
**E_target(n+k)−E_source(n)+hbar*frequency**. At Ω=ν the retained drive is finite;
only attempting to eliminate it produces a resonance error. General nonharmonic
selection needs another projection/solver; this interface does not silently
average finite envelopes.

### Connection to device analysis

The notebook also eliminates coupler-changing transitions in a three-mode model
while retaining qubit exchange, including degenerate qubits. The
[QuantumDevices analysis roadmap](../development/quantumdevices_analysis.md)
connects these checked models to the dev tutorials for transmon–resonator and
flux-tunable coupler control, and distinguishes current capabilities from the
remaining multilevel, shaped-pulse and unit-convention work.
