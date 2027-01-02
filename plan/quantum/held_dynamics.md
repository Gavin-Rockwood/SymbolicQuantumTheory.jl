# Symbolic integrals, products and evolution

The [first notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/held_dynamics.ipynb) demonstrates
ordered products and nested integrals. The [qubit notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/propagators.ipynb)
uses symbolic propagation and two approximations to study how reversing
two pulses changes a gate. These are the first steps toward
[live gate sequences](qd_sequences.md).

## Three ways to bind a variable

| Expression | Meaning | Evaluation |
|---|---|---|
| `sum(A(k), k, 1:3)` | Sum over discrete labels | Expand to $A_1+A_2+A_3$ |
| `prod(A(k), k, 1:3)` | Multiply in the supplied order | Expand to $A_1 A_2 A_3$ |
| `integral(H, t, (0, T))` | Integrate over a real variable | Hold until an integration rule is requested |

For a symbolic upper bound use `index_range(1, N)` in either discrete
operation. Julia tries to compare the endpoints while constructing
`1:N` and cannot decide that comparison for a symbolic `N`. A negative
stride works the same way, as in `index_range(N, -1, 1)`. After replacing
the free parameter `N`, call `expand` to materialize a finite product.

Follow the [existing sum](../../src/quantum/formalisms/canonical/transformations/sums.jl)
for fresh bound variables, capture-free substitution, display names and
finite expansion limits. Keep the expression body as data for procedures.
The bound variable is local to its body. Limits belong to the enclosing
scope. In $\int_0^T dt_1\int_0^{t_1}dt_2\,H(t_1)H(t_2)$, the inner
upper limit refers to the outer variable. Substituting a free parameter
with a symbol named $t_2$ must preserve its freedom.

Held products and integrals are QExpr nodes. An operator product requires
full-domain endomorphisms on a fixed support. Integrals inherit the
endpoints of the integrand. Both use local quantum endpoint checks.
Explicit map generation requires resolving the held expression first.

Keep integrals held at construction and during ordinary expansion.
On explicit simplification, equal limits give a zero with the original
endpoints. A constant integrand gives its value times the signed width
of the interval. Leave time-dependent integrals symbolic in this stage.

## Discrete multiplication and chronological application

The three-argument form of `Base.prod` holds a symbolic body and index.
Ordinary Julia reductions keep their existing behavior. An ordered
domain can contain repeated labels. Operator products reject unordered
sets. A product with an unknown length stays symbolic under `expand`.

```julia
P = prod(U(k), k, 1:3)
S = prod(U(k), k, 3:-1:1)

expand(P)  # U(1) * U(2) * U(3)
expand(S)  # U(3) * U(2) * U(1)
```

Here $S|\psi\rangle$ runs gate 1 first. A sequence supplied in experiment
order should reverse the factors once at the sequence boundary. If the
operation includes a chronological keyword later, define its result by
this same reversal. Preserve order within each factor. An adjoint reverses
the outer order and adjoints each factor. An empty product is the identity
on the declared support. Nonempty products stay held under `simplify`.

## Continuous evolution

`propagator(H, (t0, t1); time=t, hbar=1)` denotes the held solution
of $i\hbar\partial_{t_1}U(t_1,t_0)=H(t_1)U(t_1,t_0)$ with identity
initial condition. It binds $t$ inside $H$ and retains both endpoints of
the interval. A symbolic Planck constant carries a nonzero condition.
Unitary cancellation requires evidence that the Hamiltonian is Hermitian
and that its domain conditions hold. With QD inputs in cycles/ns,
convert $H/h$ to angular frequency using $2\pi$ once.

For a constant Hamiltonian, simplification gives
$\exp[-i(t_1-t_0)H/\hbar]$. For a time-dependent Hamiltonian, the
exact propagator remains held. The ordinary exponential of the integral
would require a justification such as pairwise commutation at all times.

## Expansions

Call `dyson(U; order=2)` or `magnus(U; order=2)` on the held propagator.
The order counts powers of the Hamiltonian. With several pulses, it
counts the total degree across the sequence. Call
`magnus(U; order=2, generator=true)` for the exponent itself.

Write $A(t)=-iH(t)/\hbar$. The first two Dyson corrections are

$$
D_1=\int_0^T A(t_1)\,dt_1,\qquad
D_2=\int_0^T dt_1\int_0^{t_1}dt_2\,A(t_1)A(t_2).
$$

The second-order Dyson result is $I+D_1+D_2$. For Magnus replace
$A(t_1)A(t_2)$ in $D_2$ by half their commutator to obtain
$\Omega_2$, then return $\exp(D_1+\Omega_2)$. Both results keep
time-dependent integrals symbolic. A static Hamiltonian gives an exact
Magnus exponential at every positive order.

For a single held interval, [`fer(U; order=2)`](../../docs/guide/fer.md)
returns $\exp(D_1)\exp(\Omega_2)$. At higher degrees Fer integrates the
evolution remaining after each rotation. Degree four can require three
factors. The [notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/fer.ipynb) checks the order of
multiplication and compares gate errors against direct evolution.

For [commutator-free propagation](../../docs/guide/commutator-free.md),
use `commutator_free(U; order=2)` for exponential midpoint or
`commutator_free(U; order=4)` for the two-exponential step. Here the
order measures global convergence as the grid spacing decreases.
Both sample the generator at absolute times and leave no time integrals.
The [notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/commutator_free.ipynb) compiles a single
step with free endpoints and composes the steps with later times on the left.

To [subdivide a pulse](../../docs/guide/commutator-free.md#Keep-the-drive-phase-continuous),
compile a step with `free_parameters=(start, stop, amplitude)`. Then call
`propagate(step, (a, b), strength; steps=8)`. Extra positional arguments
remain fixed while the two endpoints move. Add `boundaries=(switch_time,)`
at discontinuities. Pass `tol` for adaptive subdivision and
`diagnostics=true` to inspect the work. Check with a finer starting grid
to catch aliasing. A step comparison is only an estimate.

For a product $U_2 U_1$ on the same support, the Dyson coefficients
combine by ordered multiplication. Magnus uses the Baker–Campbell–Hausdorff
formula through degree three. If $B_1$ and $B_2$ are constant generators
multiplied by their respective durations, the second correction is
$[B_2,B_1]/2$. The [tests](../../test/quantum/canonical/propagators.jl)
compare against independent matrix calculations in both pulse orders.

The [series builder](../../src/quantum/formalisms/canonical/transformations/time_series.jl)
accepts orders from 0 through 33 for a single propagator. The default
work budget is 4096. At fourth order and above, a sum of fixed operators
with scalar envelopes uses the [graded Magnus recurrence](../../src/quantum/algorithms/time_ordering.jl).
The scalar solver reuses histories in products of inner integrals.
Use `algorithm=:ordered` for the permutation formula, which also handles
opaque time-dependent operators. Its factorial cost limits the default
budget to fifth order. The [I/Q example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/interaction_picture_iq.ipynb)
uses `interaction_picture` to remove a static reference and restore both
lab-frame endpoint phases. Check convergence before using a truncation in a fit.

## Separate the pulse shape from the operators

The [pulse notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/pulse_coefficients.ipynb) derives
one symbolic generator and compiles it for a small sweep. Call
`factor_integrals(expr)` to inspect the scalar integrals. Call
`evaluate_integrals(expr)` to factor and integrate polynomial envelopes
with harmonic carriers in one step. Both are explicit transformations. Constructing
a propagator or expanding it still leaves the time integrals held.

The [factoring pass](../../src/quantum/formalisms/canonical/transformations/factor_integrals.jl)
traverses the expression from inner integrals outward. It checks the
operator endpoints and pending conditions before accepting a change.
The [scalar evaluator](../../src/quantum/formalisms/canonical/transformations/scalar_integrals.jl)
integrates terms of the form $t^p e^{-i\nu t}$ over signed intervals.
Gaussian envelopes and unresolved frequencies remain held.
Numerical quadrature requires an explicit solver choice.
Both passes limit expression growth through `max_terms`.

For an ordered word $A H(t) B$, only pull out the fixed factors on
their original sides. For a scalar envelope $f$, this gives

$$
\int_0^T A f(t) B\,dt =
\left(\int_0^T f(t)\,dt\right) A B.
$$

The order of the operators matters even when the scalar integrals can
be evaluated independently. In a nested integral the inner upper bound
may depend on the outer variable. Carry that dependence through the
inner calculation before attempting to integrate the outer expression.

### A two-axis drive

Choose $H(t)=gX+btZ$, set $\hbar=1$ and use the interval $[0,T]$.
The two cross terms in the second Dyson correction provide a useful
ordering check. The earlier time appears in the coefficient of $XZ$,
and the later time appears in the coefficient of $ZX$.

$$
\begin{aligned}
D_1 &= -i(gTX+bT^2 Z/2),\\
D_2 &= -g^2 T^2 X^2/2 - gbT^3 XZ/6 - gbT^3 ZX/3 - b^2T^4 Z^2/8,\\
\Omega_1 &= D_1,\qquad \Omega_2 = gbT^3[X,Z]/12 .
\end{aligned}
$$

The two mixed coefficients differ by a factor of two. A premature
replacement of the ordered double integral by half the square of the
single integral would give them the same coefficient and lose the
commutator. Derive the expressions with symbolic parameters, then
substitute several values without repeating the derivation.

## Compile the evaluated operator

The [compilation example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/compile_operators.ipynb)
shows how to specify the Hilbert-space order and the matrices for
the local operators. For a pulse, first evaluate the integrals in the
chosen truncation. Then compile the generator or its exponential.
Changing a scalar amplitude or duration reuses the callable. Changing
the basis or the operator matrices requires a new compilation. A
numerical matrix exponential still incurs work at each new parameter
value. Keep the truncation order and valid pulse range with the model.

## Compile scalar integrals first

The [implementation plan](time_evolution_implementation.md) sets the
delivery order, solver contract and acceptance tests. The example here
is the first independent check on the shared scalar calculation.

The [matrix compiler](../../src/quantum/formalisms/canonical/compilation/compile.jl)
can integrate scalar coefficients of fixed operators when the caller
explicitly enables the [adaptive solver](../../ext/SymbolicQuantumTheoryTsit5Ext.jl).
Dyson, Magnus and Fer share this path. Ordinary symbolic evaluation remains
exact and leaves unsupported integrals held. The [smooth pulse notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/compiled_pulse_integrals.ipynb)
checks the following example and times an amplitude sweep.

### First example and acceptance test

Take $H(t)=D+A f(t) X$ in angular units on $[a,b]$. Use the actual
envelope times the carrier, $f(t)=G(t)\cos(\omega t+\phi)$. The time
argument follows the caller's phase convention. With $m=(a+b)/2$,
the Magnus generator through second order is

$$
\begin{aligned}
M_0 &= \int_a^b f(t)\,dt, &
M_1 &= \int_a^b (t-m)f(t)\,dt,\\
\Omega^{(2)} &=
 -i(b-a)D-i A M_0 X + A M_1 [D,X].
\end{aligned}
$$

The two time orderings weight the earlier sample by $b-t$ and the
later sample by $t-a$. Their difference, including the sign from
$(-i)^2/2$, gives the centered moment. A single scalar integration
can accumulate both moments. With all inputs except $A$ fixed, each
new amplitude needs only a matrix sum and, for a gate, an exponential.
This is an independent check on a general ordered-integral algorithm.
Use $f(t)=t$ to recover the positive $(b-a)^3/12$ coefficient above.

### Implementation sequence

1. **Separate operators and scalar inputs.** Start with the existing
   `magnus(U; order=2, generator=true)` and `factor_integrals`. Simplify
   the operator words, remove zero commutators and collect equal operators
   in QExpr. Preserve whole-word matrix bindings, order and domain conditions.
   Factor out amplitudes independent of all enclosed integration variables.
   Keep `evaluate_integrals` available for exact reductions. Reject any
   remaining time-dependent operator under an integral with a specific error.
2. **Share ordered integrals.** For each oriented interval, represent
   the empty word by $J_\emptyset=1$. For a scalar function $f$ and an
   inner word $w$, integrate $\dot J_{fw}(t)=f(t)J_w(t)$ with
   $J_{fw}(a)=0$. Store each distinct inner word once and advance the
   scalar system together. Compare bindings up to renaming, respecting
   scope, limits and free parameters. Keep complex phases. Support shared
   lower limits and upper limits at the immediately enclosing time first.
   Diagnose other dependencies explicitly. Bound work and report the number
   of scalar states separately from the number of operator matrices.
3. **Compile and reuse.** Make numerical integration an explicit option
   on `compile`, with tolerances and a work limit. Keep the existing call
   signature for evaluating a plan. Bound times stay local. Compute fixed
   moments once and share runtime results across all terms in a call.
   Track dependencies on both integrands and endpoints. Keep mutable solver
   state local to each evaluation. Integrate before matrix assembly and
   preserve dense, sparse and QuantumToolbox output contracts. Compile
   $\Omega$ for a generator or $\exp(\Omega)$ for a dense gate. Propagate
   integration failures. Never silently fall back to matrix evolution.
4. **Prove reuse and accuracy.** Test constant, polynomial, Gaussian
   and two independent I/Q drives, reversed and zero intervals, and
   overlapping inner words. Verify the single-drive formula above and
   a noncommuting pair against independent quadrature. Count scalar solves
   during amplitude-only sweeps and when width, phase or endpoints change.
   Test that increasing the basis with fixed scalar words leaves the
   number of integrated states unchanged. Measure assembly and exponential
   costs separately since both still depend on matrix size.
5. **Validate the complete workflow.** In the [transmon example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/transmon_x_gate.ipynb)
   compare with direct `sesolve` for the same Hamiltonian and smooth
   pulse, including fractional carrier cycles and nonzero start phases.
   Vary solver tolerance, expansion order and interval subdivision
   independently. Transform both endpoints back to a common frame and
   multiply later intervals on the left. Report phase-aligned gate error,
   X fidelity, setup, first gate and repeat time across a pulse sweep.
   Distinguish model error from integration and truncation errors.

The [procedure loader](../../src/quantum/procedures/loader.jl) recognizes
`propagator`, `dyson`, `magnus`, `fer`, `commutator_free`, `factor_integrals`
and `evaluate_integrals`.
Replay [a saved pulse](../../docs/guide/procedures.md#replay-a-pulse-calculation)
with the original external time variable. Each propagator creates its own
local integration variable. The [round-trip tests](../../test/quantum/procedure_storage.jl)
cover free endpoints, parameter history and the exact binding list in
older files. Compile with local matrices and solver options after loading.

The [polynomial harmonics example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/polynomial_harmonics.ipynb)
shows how to supply frequency facts. Zero and cancelling frequencies
use polynomial moments. Unresolved frequencies stay held. When the
recurrence risks losing precision, use the original integral with an
explicit numerical integrator.

## Reuse a periodic drive

The [Floquet–Magnus guide](../../docs/guide/floquet.md) works through
both endpoint corrections for a gate with a fractional number of cycles.
For a fixed periodic Hamiltonian, construct a single model with
`F = floquet_magnus(H; time=t, period=T, origin=r, order=4)`.
`propagator(F, (a, b))` gives the reconstructed gate. A sweep can keep
the constant amplitudes symbolic and compile the gate once.

The Magnus recurrence uses the same fixed operator brackets for a
shaped pulse and a periodic drive. For the periodic case, represent
each scalar by powers of the elapsed angle and integer Fourier modes.
The same primitive gives the full cycle at $2\pi$ and the micromotion
at a fractional time. There is
no numerical integration for a new pair of endpoints. Check accumulated
error at the gate duration of interest. Never freeze a shaped pulse or
round its duration to a carrier period implicitly.

For a zero-mean periodic kick, construct
`V = van_vleck(H; time=t, period=T, order=2)`. The
[van Vleck guide](../../docs/guide/van-vleck.md) shows how to use
`V.kick(t)`, `V.micromotion(t)` and `propagator(V, (a, b))`.
Shifting the whole drive in time shifts the kick and leaves the
effective Hamiltonian invariant. Keep both endpoint factors even for
an integer number of periods.

## First checks

- Reverse two noncommuting quarter turns and compare their actions on
  the same ket. Check the adjoint and the empty sequence too.
- Use two consecutive constant pulses. Their exact propagator is
  $e^{A_2\Delta t_2}e^{A_1\Delta t_1}$. The second Magnus term must be
  $[A_2,A_1]\Delta t_2\Delta t_1/2$. This tests both ordering conventions.
- For a constant generator, recover $D_2=T^2 A^2/2$ and $\Omega_2=0$.
  Verify the zero-duration integral is a typed zero and the zero-duration
  propagator is an identity.
- Compare repeated logical quarter turns with the closed probability
  formula in the [sequence benchmark](qd_sequences.md#start-with-an-experiment).
