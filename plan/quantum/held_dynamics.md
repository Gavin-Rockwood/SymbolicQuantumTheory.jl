# Symbolic integrals, products and evolution

The [first notebook](../../examples/held_dynamics.ipynb) demonstrates
ordered products and nested integrals. The [qubit notebook](../../examples/propagators.ipynb)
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

For a product $U_2 U_1$ on the same support, the Dyson coefficients
combine by ordered multiplication. Magnus uses the Baker–Campbell–Hausdorff
formula through degree three. If $B_1$ and $B_2$ are constant generators
multiplied by their respective durations, the second correction is
$[B_2,B_1]/2$. The [tests](../../test/quantum/canonical/propagators.jl)
compare against independent matrix calculations in both pulse orders.

The [series builder](../../src/quantum/formalisms/canonical/transformations/time_series.jl)
accepts orders from 0 through 33 for a single propagator. The default
work budget is 4096. At fourth order and above, the [Magnus formula](../../src/quantum/algorithms/time_ordering.jl)
for a time-dependent drive sums permutations. Its factorial cost limits
the default budget to fifth order. Check convergence separately before
using any truncation in a fit.

## Separate the pulse shape from the operators

The [pulse notebook](../../examples/pulse_coefficients.ipynb) derives
one symbolic generator and compiles it for a small sweep. Call
`factor_integrals(expr)` to inspect the scalar integrals. Call
`evaluate_integrals(expr)` to factor and evaluate polynomial pulse
integrals in one step. Both are explicit transformations. Constructing
a propagator or expanding it still leaves the time integrals held.

The [factoring pass](../../src/quantum/formalisms/canonical/transformations/factor_integrals.jl)
traverses the expression from inner integrals outward. It checks the
operator endpoints and pending conditions before accepting a change.
The [scalar evaluator](../../src/quantum/formalisms/canonical/transformations/scalar_integrals.jl)
integrates each polynomial over its signed interval. Other envelopes
such as $\sin(t)$ remain symbolic. No numerical quadrature is implicit.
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

The [compilation example](../../examples/compile_operators.ipynb)
shows how to specify the Hilbert-space order and the matrices for
the local operators. For a pulse, first evaluate the integrals in the
chosen truncation. Then compile the generator or its exponential.
Changing a scalar amplitude or duration reuses the callable. Changing
the basis or the operator matrices requires a new compilation. A
numerical matrix exponential still incurs work at each new parameter
value. Keep the truncation order and valid pulse range with the model.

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
