# Degenerate perturbation theory for states and energies

**E5 design.** See the [implementation plan](perturbation_implementation.md)
for the agreed defaults, order limits, assignments and tests. Start from a Hamiltonian,
an eigenstate or an eigenspace, and the action of the perturbation.
Find the energy branches and their states order by order. A one-dimensional
eigenspace is the simplest case of the same calculation.

## Start with an unspecified eigenstate

Ordinary `ket(:ψ, H.space)` remains a general ket. The call
`u = eigenket(:ψ, H)` adds just the eigenstate law

$$
H|\psi\rangle=\psi|\psi\rangle .
$$

Here `u` is a nonzero ket and `eigenvalue(H, u)` is an unknown scalar.
They share a printed label and have different types. This is shorthand
for the existing `eigenket(:ψ, H, value)` with a fresh scoped symbolic
value. Require no numerical value, normalization or basis declaration.
Repeated queries must return the same scalar. Independent algebra
instances must not share symbols accidentally.

### Give a standalone eigenket a free index

~~~julia
@variables n
u = eigenket(:ψ, H; index=n)
ε = eigenvalue(H, u)
simplify(H * u)
~~~

This declares $H|\psi_n\rangle=\psi_n|\psi_n\rangle$ without choosing
a label range or declaring an algebra. The keyword labels the ket.
The optional third positional argument still specifies the eigenvalue.
For a degenerate subset, `eigenket(:ψ, H, E; index=n, completeness=false)`
gives each member the same energy $E$ when $E$ is independent of $n$.

Keep $n$ free in both the ket and its inferred eigenvalue. Substituting
$n=2$ must give the same ket, scalar and action law as constructing
`eigenket(:ψ, H; index=2)` in the same scope. Binding $n$ in
`sum(ε * u * u', n, ℕ₀)` must bind both occurrences in the dyad and
the index of the scalar. The sum stays formal.

### Indexed eigenkets are orthonormal by default

The indexed constructor declares an orthonormal family, including
when an explicit eigenvalue is supplied. Two calls for the same name,
operator instance, scope and index arity refer to the same family.

~~~julia
@variables n m
u = eigenket(:ψ, H; index=n)
v = eigenket(:ψ, H; index=m)
simplify(u' * u)    # 1
simplify(u' * v)    # delta(n, m)
~~~

Keep the Kronecker delta until the labels are known equal or unequal.
For tuple indices, use one delta per component. For example,
`eigenket(:ψ, H, E; index=(j, m), completeness=false)` gives

$$
\langle\psi_{j,m}|\psi_{j',m'}\rangle
=\delta_{jj'}\delta_{mm'} .
$$

This holds even if all these states share the same energy $E$.
Orthonormality supplies the overlaps needed for projection. It implies
neither a complete basis nor a nonzero gap. Never apply this rule across
different families just because their indices agree.

Use `eigenket(:χ, H; index=n, orthonormal=false, completeness=false)`
to declare only the eigenstate law and nonzero ket. Leave overlaps unresolved unless other
facts determine them. Keep existing defaults for unindexed kets and
explicit `@eigenfamily` declarations. Reuse the existing orthonormal
overlap rules and reject conflicting declarations of the same family.

### Declare completeness independently

The indexed constructor defaults to `orthonormal=true` and
`completeness=true`. The whole family spans the Hilbert space of $H$
after taking the closure, even when a call selects just one member.
Use `completeness=false` for a partial family or when completeness is
unknown. This preserves orthonormality by default.

~~~julia
@variables n
ψ(n) = eigenket(:ψ, H; index=n)
u = ψ(n)
Iψ = sum(u * u', n)
Hψ = sum(eigenvalue(H, u) * u * u', n)
~~~

Here the two-argument `sum` infers the family's full label set
when unambiguous. That set may remain abstract. Both sums stay held on
construction. With the default orthonormality, explicit simplification
can recognize $I_ψ=I$ and $H_ψ=H$ without enumerating the labels.
An explicit domain in `sum(u * u', n, domain)` must cover the entire
family exactly once for those identities to apply. A known proper
subset gives a projector. Keep the sum formal when coverage is unknown.

With `orthonormal=false, completeness=true`, only the spanning property
is declared. The same dyad sum cannot be reduced to the identity from
that fact alone. Completeness also gives no guarantee of distinct
energies or a finite list of degenerate partners.

### Declare a complete indexed eigensystem inside an algebra

Use the short form of `@eigen` in the [state declarations](state_families.md).
Here is a complete discrete
eigensystem with unknown energies.

~~~julia
@algebra Model begin
    @operator H :hermitian
    @basis ψ(n ∈ ℕ₀) begin
        @eigen H
    end
end

@variables n m
u = Model.ψ(n)
ε = eigenvalue(Model.H, u)
Hspec = sum(ε * u * u', n, ℕ₀)
~~~

This should display $|\psi_n\rangle$, $\psi_n$ and the held expression

$$
H=\sum_{n\in\mathbb N_0}\psi_n|\psi_n\rangle\langle\psi_n|.
$$

Use `@eigenfamily` in place of `@basis` when only the eigenstate law is
known. A sum over an orthonormal subset represents the restriction
extended by zero outside that span. Only a complete orthonormal
eigenbasis justifies the full discrete spectral identity, on its
appropriate domain. Do not infer a discrete basis from `Spec(H)`.
The sum runs over **state labels**, so repeated energies retain their
multiplicity. Continuous spectra require a different construction.

The short declaration means the eigenvalue is unknown. Keep
`@eigen H => E(n)` for a specified symbolic expression and
`@eigen H => ω * (n + 1//2)` for a known oscillator law. Support the
same omitted value in `EigenFamily(:ψ, H, labels)`. Resolve
`eigenvalue(H, u)` from the same action rules used by `simplify(H*u)`.
Do not generate an eigenvalue for a general ket without an eigenstate
declaration or a proved action.

### What a symbolic label means

- A free label is a parameter throughout a solve. An indexed energy
  is a Symbolics-compatible scalar expression depending on that label,
  never a string made by appending a subscript. Substitution, renaming
  and binding act on the energy and ket together. A Hermitian $H$ gives
  real eigenvalues. Qualify the printed scalar when several observables
  have eigenvalue laws on the same ket.
- In `Hspec`, $n$ is bound. Applying the sum to $|\psi_m\rangle$ with
  $m\in\mathbb N_0$ contracts $\delta_{nm}$ and returns
  $\psi_m|\psi_m\rangle$ without enumerating the domain. The free $m$
  must survive a change of dummy variable. Retain unresolved membership
  conditions. Reuse `sum`, `free_indices`, `rename_index` and `delta`.
- Extend the same rules to multiple labels and an unspecified label
  set. For instance $|j,m\rangle$ can have energy $E_j$ shared across
  $m$. The indexed constructor makes these states orthonormal. Equality
  of energies does not merge distinct kets.
- Keep sparse action rules such as $V|n\rangle$ when they are known.
  With a declared complete eigenbasis and unspecified matrix elements,
  allow the held form $\sum_m|\psi_m\rangle\langle\psi_m|V|\psi_n\rangle$.
  Keep the complementary sum outside the **entire** degenerate subspace.
  Excluding just $m=n$ would be unsafe. If that subspace is unknown,
  retain a projected eigenproblem and the missing conditions.

### First symbolic regression

~~~julia
@variables n ω g
H0 = ω * Osc.N
V = g * (Osc.a + Osc.a')
r = perturbation(H0, V, Osc.fock(n); order=2, relations=facts)
~~~

Take $n\in\mathbb N_0$, $\omega>0$ and real $g$, with the usual
oscillator actions. The seed is $|n\rangle$ for every allowed $n$.
The coefficients of $\lambda$ in the ket and $\lambda^2$ in the
energy of $H_0+\lambda V$ must be

$$
|\psi_n^{(1)}\rangle =
\frac{g}{\omega}\big(\sqrt n\,|n-1\rangle-
\sqrt{n+1}\,|n+1\rangle\big),\qquad E_n^{(2)}=-\frac{g^2}{\omega}.
$$

At the vacuum discard the zero-amplitude branch before constructing
$|-1\rangle$. Track label validity on each path, including intermediate
states on longer paths. Specializing $n=0,1,2$ must agree with starting
at those labels directly. A symbolic state is a valid input even when
the calculation must return conditions or unresolved blocks.

## What the user supplies for a degenerate pair

For $H(\lambda)=H_0+\lambda V$, give SQT a seed and an order.
Here is the interface for an exactly resonant pair. The
existing `@eigenfamily`, `@eigen` and `@action` carry the physics.

~~~julia
@algebra Doublet begin
    @operator H :hermitian
    @operator X :hermitian
    @eigenfamily level(n ∈ 0:1) begin
        @orthonormal
        @eigen H => 5
        @action X => level(1 - n)
    end
end

r = perturbation(Doublet.H, Doublet.X, Doublet.level(0); order=2)
r.branches
~~~

Both levels have energy 5. The first action reaches the second level.
In this closed sector the first-order matrix is $X$. Its eigenvectors
$(|0\rangle\pm |1\rangle)/\sqrt{2}$ give the leading kets, with energies
$5\pm\lambda$. Returning the original seed as the unique zeroth-order
ket would be wrong. Return both branches with their seed overlaps.

A local declaration should describe the same problem without requiring
an algebra. Proposed syntax, given operators `H0` and `X` and kets `u`
and `v` on the same space,

~~~julia
r = perturbation(H0, X, u; order=2,
    eigenvalues=(u => 5, v => 5),
    actions=(X * u => v, X * v => u),
    orthonormal=(u, v))
~~~

These are scoped equations. `u => 5` means $H_0u=5u$ only inside the
eigenvalue declarations. Use the same preparation and checks for local
and algebra-derived rules. Reject conflicts. Support linear combinations
and products of perturbing operators through ordinary `QExpr` action and
simplification. For composite $H_0$, accept a resolved action
$H_0|m\rangle=E_m|m\rangle$ without requiring a named Hamiltonian operator.

An eigenvalue equation by itself supplies neither a unit norm nor an
orthogonal complement. Use declared overlaps, orthonormal families or
orthogonality proved from Hermiticity and distinct eigenvalues. Identify
missing norm or overlap data explicitly. A complete global basis, a
Fock cutoff and a matrix for the full Hamiltonian are unnecessary.

## Picking the degenerate sector

- A seed specifies an energy and a sector of interest. If a finite
  declared eigenspace is available, use it. A caller can supply a tuple
  of kets to include known degenerate partners from the outset.
- With only action rules, follow the states reached by successive
  applications of the perturbation. Collect new equal-energy partners
  before any division, enlarge the retained space and recompute affected
  lower orders. Include partners reached only through virtual transitions.
  Cache actions and energies independently of the current block.
- Distinguish a proved complete eigenspace, a user-specified sector and
  a sector explored only through a finite order. An isolated seed cannot
  reveal a disconnected degenerate partner. Report the scope of every
  result. A finite search cannot certify absence of unseen partners or
  unique branch vectors. Require a declared sector or closure evidence
  for claims that depend on that information.
- Classify gaps as exactly zero, established nonzero or undecided under
  `Relations`. Zero joins the retained space. An undecided symbolic
  gap requires an equality, a nonzero assumption or explicit inclusion
  in a joint block. Never guess that two different symbols differ.
  For near resonance the caller may keep unequal energies in one
  block or put a small detuning in $V$ at its physical degree.
- If a rule is missing, retain a formal matrix element when justified.
  Otherwise report the ket, operator and first degree needing it.
  Preserve the coefficients already established.
  Bound work on infinite families and report incomplete searches.

## Resolving the energy branches

First obtain the Hermitian series $K$ on the retained space and its
embedding $D$ as described below. Next solve the small matrix series
itself. Returning the matrix alone does not give dressed eigenstates.

1. Inside a common energy $E_0$, diagonalize $K_1=B^\dagger V B$.
   A simple eigenvalue selects a branch. Repeated eigenvalues give
   smaller subspaces that must be carried forward.
2. Within each unresolved subspace subtract its common scalar terms,
   factor out the common power of $\lambda$ and repeat the reduction.
   Include the virtual effects of already separated branches in later
   coefficients. Simply diagonalizing each raw $K_j$ independently
   misses these terms.
3. For example, when $K_1$ is scalar on the whole degenerate space and
   $H=H_0+\lambda V+\lambda^2 W$, the degree-two splitting is set by

   $$
   (K_2)_{ab}=W_{ab}+\sum_{m\notin P}
   \frac{V_{am}V_{mb}}{E_0-E_m}.
   $$

   Here $P$ denotes the retained set of states. Only external states
   contribute denominators. This is the key test for a coupler-mediated
   splitting.
4. Construct physical states by multiplying the resulting internal
   eigenvector series by $D$ and truncating by degree. Fix a phase
   relative to each selected leading ket and normalize order by order.
   Compare projectors when phases or a remaining internal rotation
   are arbitrary.
5. Track valid orders separately for energies, the dressed subspace
   and individual kets. If splitting first occurs at degree $s$, a ket
   coefficient at degree $k$ can require $K$ through degree $s+k$.
   Report the additional orders needed beyond the requested order. If
   data runs out, label the last justified state order and return the
   remaining subspace. Never silently fill unknown terms with zeros.
6. Preserve exact symbolic answers for simple blocks. If symbolic
   branching cannot be decided, return the projected eigenproblem,
   unresolved conditions and the dressed subspace. Numeric evaluation
   after explicit substitution is a separate operation. Diagonalizing
   a polynomial at $\lambda=1$ is not a coefficient-by-coefficient solve.

See [Zwiebach's treatment of first- and second-order degeneracy](https://ocw.mit.edu/courses/8-06-quantum-physics-iii-spring-2018/a0889c5ca8a479c3e56c544d646fb770_MIT8_06S18ch1.pdf#page=21).

## Results and the device workflow

~~~julia
pair = (ψ(1,0,0), ψ(0,1,0))
r = perturbation(H0, (V, W), pair; order=2, parameter=λ, relations=facts)
r.branches
r.unresolved
r.effective_hamiltonian
transform(bc.N, r)
~~~

- Each resolved branch exposes `state`, `energy`, `state_coefficients`
  and `energy_coefficients`. Entry `k+1` gives degree `k`. Keep ordinary
  `QExpr` kets, scalar energies, validity orders and seed overlaps.
  Give a unique branch direct `r.state` and `r.energy` access only when
  unambiguous. Do not choose a branch by sorted eigenvalue.
- Expose corrections by degree as they become available. A branch may
  first be identifiable after a later coefficient splits a degeneracy.
  Until then show the common energy series and dressed subspace.
- A single operator counts as degree one. A tuple `(V, W)` specifies
  $\lambda V+\lambda^2W$. Default to a symbolic real $\lambda$.
  Keep coefficients independent of the expansion variable and retain
  them when evaluating the truncated polynomial at a numeric value.
- Return the effective matrix in the supplied order and the associated
  original-space kets even when some degeneracy survives. Project
  observables into that same basis. Let users identify it with a
  two-qubit space explicitly before building a two-qubit `QExpr`.
- In the [coupler calculation](../../demos/two_qubit_one_coupler_v2.ipynb),
  reuse the exact oscillator instances from the procedure history.
  Subtract the dressed vacuum energy for transitions. At resonance
  compare both single-excitation branches and their splitting. For
  the four computational states retain the full logical block and
  inspect coupler population and leakage.

## One mathematical contract

Let $B$ have the selected orthonormal bare kets as its columns and
$E=B^\dagger H_0B$ be diagonal. Seek a rectangular series $D$ and a
small Hermitian series $K$, with $D_0=B$ and $K_0=E$. Through degree $r$,

$$
HD=DK,\qquad D^\dagger D=I,\qquad K=D^\dagger HD .
$$

Choose $B^\dagger D$ Hermitian and positive near $\lambda=0$ to fix the
internal rotation. For one column this gives a real positive bare overlap
and the [normalized Rayleigh–Schrödinger expansion](https://link.springer.com/article/10.1007/s00023-021-01150-0).
For several columns it gives an orthonormal basis for a dressed subspace.

At degree $n>0$, compute

$$
R_n=\sum_{j=1}^{n}H_jD_{n-j}
    -\sum_{j=1}^{n-1}D_{n-j}K_j,\qquad
C_n=-\tfrac12\sum_{j=1}^{n-1}D_j^\dagger D_{n-j}.
$$

The component of $D_n$ in the retained space is $BC_n$. For a bare
state $m$ outside the block and a retained column $a$, the rest is

$$
(D_n)_{ma}=\frac{(R_n)_{ma}}{E_a-E_m},\qquad
K_n=B^\dagger R_n+EC_n-C_nE .
$$

The commutator with $E$ matters for unequal retained energies. No
internal gap appears in a denominator. With a single column the same
recurrence yields the scalar energy correction and the normalization
correction along the seed. Check these identities degree by degree.

For an observable $A$, compute the coefficients of $D^\dagger A D$
by convolution. A product of two truncated kets can otherwise contain
terms beyond the known order. Use the same rule for transition matrix
elements between separately dressed states with compatible expansions.

## Relationship to Schrieffer–Wolff

In [SQT's frame convention](algebraic_schrieffer_wolff.md#one-frame-convention)
$H'=UHU^\dagger$. If the chosen block is decoupled, its physical states
are the columns of $U^\dagger B$. Compare with the
[direct rotation formulation of SW](https://arxiv.org/abs/1105.0675).
The two calculations can differ by a unitary rotation inside a block.
Compare projectors and spectra first. Compare matrix entries only after
matching the retained space, basis convention and perturbative split.

Keep the existing algebraic SW path for commutator-only calculations.
It needs no basis actions. Share series arithmetic, gap checks and
observable conventions where their contracts match. A future `dress(sw, ket)`
would apply the inverse frame. It would produce an eigenstate only if
the input already diagonalizes the retained Hamiltonian to that order.

## Coupled Duffing acceptance calculation

Use $H_0=\sum_j[\omega_j N_j+\alpha_j N_j(N_j-1)/2]$ and take
$V=\sum_{j=1,2}g_{jc}(a_j^\dagger a_c+a_j a_c^\dagger
-a_j^\dagger a_c^\dagger-a_j a_c)$, with real couplings.
Let $W=g_{12}(a_1^\dagger a_2+a_1 a_2^\dagger)$.
This retains the counter-rotating qubit–coupler terms of the demo.
Define $\Delta_j=\omega_j-\omega_c$ and $\Sigma_j=\omega_j+\omega_c$.

The three paths from $|100\rangle$ must give

$$
|\psi_{100}^{(1)}\rangle =
\frac{g_{1c}}{\Delta_1}|001\rangle+
\frac{\sqrt{2}g_{1c}}{\Sigma_1+\alpha_1}|201\rangle+
\frac{g_{2c}}{\Sigma_2}|111\rangle .
$$

For an isolated branch away from the qubit crossing, subtract the
vacuum energy before comparing with the measured transition.
The degree-two contribution to $E_{100}-E_{000}$ must be

$$
g_{1c}^2\left(\frac1{\Delta_1}-\frac2{\Sigma_1+\alpha_1}
+\frac1{\Sigma_1}\right).
$$

Setting $\alpha_1=0$ recovers the harmonic-gap SW shift. For the retained
single-excitation pair, the degree-two exchange must be

$$
g_{12}+\frac{g_{1c}g_{2c}}2
\left(\frac1{\Delta_1}+\frac1{\Delta_2}
-\frac1{\Sigma_1}-\frac1{\Sigma_2}\right).
$$

At $\omega_1=\omega_2$ with the coupler detuned, let $d_1,d_2$ be the
diagonal entries of $K_2$ and $J$ the exchange above. The degree-two
energy splitting must be $\sqrt{(d_1-d_2)^2+4|J|^2}$. With equal shifts
and real nonzero exchange, recover the symmetric and antisymmetric
combinations. At resonance the bare-state calculation above gives a
column of the embedding. Subtract the vacuum shift from both eigenvalues
of the retained block to obtain transition corrections.
Also tune a leakage level into resonance with
$|110\rangle$. Check that it joins the block before any gap division.

## Execution and safety of the approximation

- Put the recurrence and coefficient arithmetic under `quantum/algorithms/`.
  The canonical formalism supplies basis actions, scalar simplification,
  adjoints, endpoint validation and reconstruction. Keep dependencies
  one way. Follow the [quantum execution contract](formalisms.md#quantum-execution-contract).
- Start with static Hermitian coefficients and the eigenstates needed
  by the calculation. Accept local rules, an orthonormal eigenfamily or
  products of independent states. Validate reached actions and overlaps.
  Local checks cannot prove global Hermiticity or isolation.
- Visit only the states reached at each degree. Reuse actions and bare
  energies across columns. Keep caches scoped to a solve and its facts.
  Never enumerate a Fock basis or silently introduce a cutoff. Report
  the order and target when a work limit is exceeded.
- Combine paths to a target before testing its denominator. A surviving
  zero external gap requires a larger block. A symbolic gap needs evidence
  such as `Assumption(Δ, Nonzero())`. Report the actual missing condition.
  A tiny numeric gap warrants a warning about mixing. Do not silently
  choose a resonance threshold or assert convergence.
- Preserve exact rational arithmetic, complex phases and symbolic roots.
  Ensure exact intermediate numbers can be stored in immutable `QExpr`
  coefficients. The initial prototype hit a `Rational{BigInt}` failure in
  the runtime probe. Also cover powers and adjoints in the Duffing
  interaction using declared actions, without demanding boundedness.
- Keep `@procedure` focused on Hamiltonians. First analyze its output
  with `history.algebras` and existing substitutions. Later provide a
  Hamiltonian-returning block projection step with explicit output bases
  and a replayable record of the retained states and order. Preserve the
  distinction between an approximation and exact parameter replacements.

## Delivery gates

1. **Symbolic eigenstates and sector selection.** Verify the unnamed
   eigenvalue, indexed spectral sum, oscillator with free $n$, vacuum
   specialization, and a family with repeated energies. Check symbolic
   and concrete overlaps, tuple labels, independent families and all
   four combinations of orthonormality and completeness. Compare a full
   resolution with a restricted sum. Exercise the same degenerate
   doublet using local laws and an eigenfamily.
   Cover an omitted partner, conflicting rules, symbolic gap conditions,
   missing overlaps and a state first reached through two actions.
2. **Block recurrence.** Verify Hermiticity, basis permutations, $HD=DK$
   and $D^\dagger D=I$ degree by degree. Test a one-column limit,
   complex amplitudes, exact scalars, an unbounded ladder at high
   occupation, work limits and zero formal map calls.
3. **Branch resolution.** Start with the exactly degenerate doublet.
   Test splitting at first order, splitting only at second order,
   a partially split triplet, and degeneracy persisting to the requested
   order. Include a higher-order mixing term that changes an earlier ket
   coefficient. Compare with independent small matrices and verify
   eigenvalue equations, orthogonality and normalization by degree.
4. **Observables and SW.** Verify projected number, transition amplitudes
   and the direction of the inverse frame. Compare the same isolated
   block using finite SW and independent direct diagonalization.
5. **Device workflow.** Add a short two-mode notebook and the three-mode
   calculation to V2. Compare all four logical seeds against a separate
   tensor-matrix calculation with enough levels for every path through
   the requested degree. Check the symbolic transition, avoided crossing
   and substitution back to circuit variables. Build the guide and run
   the suite and runtime instrumentation before marking E5 complete.

Leave time-dependent perturbations, non-Hermitian problems and independent
multivariate power counting for separate designs. The first version
should handle a static polynomial in one real parameter well.
