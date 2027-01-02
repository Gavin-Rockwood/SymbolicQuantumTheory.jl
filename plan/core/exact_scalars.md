# Exact coefficients and explicit numerical evaluation

**Status** Implemented. The only new public function is `numerical`.
Exact coefficients use the existing Symbolics and Julia number types.

## Simplifying an exact coefficient

Let `ψ` be a ket, and let `c` and `s` be the cosine and sine of the same
exact angle. Distributivity gives the first equality. A scalar identity
gives the second.

$$
\cos^2(2)\,|\psi\rangle + \sin^2(2)\,|\psi\rangle
= \bigl(\cos^2(2)+\sin^2(2)\bigr)|\psi\rangle
= |\psi\rangle.
$$

Symbolics 7.46.0 already simplifies `c^2 + s^2` to one. Previously, ket
collection stopped at the middle step. Now the same scalar identity
applies to a single ket and to a product of kets.

~~~julia
using SymbolicQuantumTheory
using Symbolics: Num

@algebra Boson begin
    @operator a
    @derived N = a' * a
    @basis fock(n ∈ ℕ₀) begin
        @eigen N => n
    end
end

b1 = Boson(:b1)
ψ = b1.fock(2)
c, s = cos(Num(2)), sin(Num(2))

# Exact simplification and explicit approximation
@assert simplify(c^2 * ψ + s^2 * ψ) == ψ
@assert simplify((c^2 + s^2) * ψ) == ψ
@assert simplify(cos(b1.N) * ψ) == c * ψ
@assert numerical(cos(b1.N) * ψ) == cos(2.0) * ψ
~~~

The last line deliberately requests a decimal approximation. The ket
label remains the integer `2`. Neither operation needs a Fock cutoff.

## Representation and ownership

Keep native integers, rationals, `Symbolics.Num` and Julia complex values.
A held scalar call retains its real function head and its operands.
For example, our held cosine compares equal under `isequal` to
`cos(Num(2))`. This lets Symbolics see both sides of a trigonometric
identity. An opaque symbol named `cos(2)` would hide the argument.

Keep the shared `simplify` and `substitute` bindings. Never replace Julia's
`cos(::Int)`, arithmetic on ordinary numbers, or Symbolics' methods on
`Num`. Julia has already evaluated `cos(2)`, `sqrt(2)` and `1 / 2` by the
time an enclosing SQT constructor receives them. Use `cos(Num(2))`,
`sqrt(Num(2))` and `1//2` for exact scalar input. Preserve supplied
floating-point data without guessing an exact value.

| Layer | Responsibility |
| --- | --- |
| [Core scalar integration](symbolic_integration.md) | Construct supported exact scalar calls, reduce scalar identities and approximate closed scalar values on request. Know nothing about kets or operators. |
| [Core linear algebra](../../src/core/algebra/operations.jl) | Identify compatible terms, check field membership and domain conditions, then reduce the combined weight. |
| [Canonical quantum mechanics](../quantum/formalisms.md#quantum-execution-contract) | Identify coefficient positions, apply local rules, preserve factor order, bindings, pairings and endpoints, and rebuild typed results. |
| [Display](../../src/quantum/formalisms/canonical/display/dirac.jl) | Render the value that was computed. Printing must never trigger simplification or approximation. |

Exactness and numerical readiness are different questions. Both `cos(2)`
and `cos(θ)` can be held exactly. Only the former has a known numerical
value without supplying more information. Keep `is_concrete_scalar`
conservative. In particular, a held `Num` is never evidence that a
denominator is nonzero.

## 1. Reduce coefficients where they are formed

The internal [scalar reducer](../../src/core/symbolic/exact.jl)
receives a weight and the applicable relations. It returns a weight,
with no dependency on the surrounding term.

1. Keep the ordinary numeric path cheap. Collapse a rational with
   denominator one and a complex value with provably zero imaginary part.
   Preserve nonzero imaginary components. Keep a typed complex wrapper
   when a caller needs it for a declared label or domain.
2. For a supported symbolic coefficient, use `Symbolics.simplify` with
   scalar expansion enabled where it can help. If the estimated expansion
   exceeds 4,096 terms, use a non-expanding pass. Unwrap literal results
   and compare unchanged expressions structurally with `isequal`.
3. Preserve [domain requirements](domains.md). Check unresolved nonzero
   denominators and nonnegative real root arguments before and after
   reduction. Accept the result only if those requirements match.
   Keep guarded quotients and unknown calls intact. Disable general
   fraction simplification.
4. Call the reducer when a weight is combined or returned, including
   the single-weight case. Reuse a weight already in normal form.
   Avoid a recursive `simplify(::QExpr)` from the scalar routine.

| Integration point | Required change |
| --- | --- |
| [Local products and ket collection](../../src/quantum/formalisms/canonical/simplification/local.jl) | Reduce the product weight in `quantum_product_coefficients` and the sum in `quantum_collect_kets`. Remove a unit coefficient and return the correct zero ket for cancellation. |
| [Joint reduction](../../src/quantum/formalisms/canonical/simplification/joint.jl) | Use the same reduction in `joint_collect_sum`. Retain support when a term vanishes, including a system represented only by that term. |
| [Ordered coefficients](../../src/quantum/formalisms/canonical/transformations/coefficients.jl) and core collection | Reduce weights within the existing `collect_coefficients` operations. Keep collection of distinct operator terms explicit. Never commute `A * B` into `B * A`. |
| [Contractions](../../src/quantum/formalisms/canonical/simplification/scalar_contraction.jl) and early returns in `simplify_quantum` | Normalize the final scalar or newly emitted weight once. Cover direct actions, overlaps, expectations and partially reduced expressions with an unresolved operator function. |

Keep `coefficient`, `terms` and `find` structural. They inspect what is
stored. They should not run a simplifier. Preserve the existing precedence
of local algebra rules, step budgets and guarded replacements.

The [operator functions example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/operator_functions.ipynb)
reduces the scalar factor $(x+y)(x-y)$ to $x^2-y^2$ while keeping the
operator product $(X+Z)(X-Z)$ factored. A separate `expand` distributes
the operators.

The [quartic oscillator regression](../../test/quantum/canonical/exact_scalars.jl)
illustrates why the reducer checks a whole coefficient. In

$$
-E_J\sqrt{\frac{2E_C}{E_J}}-\frac12 E_J\frac{2E_C}{E_J}
=-E_J\sqrt{\frac{2E_C}{E_J}}-E_C,
$$

the root still requires $E_J\ne 0$ on both sides. Cancelling the same
factor in the second term alone would lose that requirement unless
the caller had already established it.

### Collecting reciprocal square roots

For a transmon, the quadratic charge and phase terms contribute equally
to the first transition energy. Write $r=2E_C/E_J$. On the domain of
the original calculation, $E_J\ne0$ and $r>0$, so

$$
\frac{2E_C}{\sqrt r}+E_J\sqrt r-E_C
=\frac{2E_C+E_Jr}{\sqrt r}-E_C
=\frac{4E_C}{\sqrt r}-E_C.
$$

This form retains the denominator. Moving the numerator under the
root requires knowing its sign. If both energies are negative, the
ratio is still positive and the numerator is negative.

For positive energies, the [operator functions example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/operator_functions.ipynb)
uses local facts to reach $\sqrt{8E_C E_J}-E_C$. The `positive`
keyword supplies `Nonnegative()` and `Nonzero()` for each real
parameter. Passing the resulting `Relations` to `simplify(gap, facts)`
selects the SQT method even when `gap` is already a `Symbolics.Num`.
Calling `simplify(gap)` on a bare scalar still selects Symbolics' own
method. The facts apply only to calls that receive them.

For a joint Hamiltonian `H4`, form the difference before simplifying.
The joint reducer applies the declared Fock actions on both sides
of the subtraction, then combines the scalar terms.

~~~julia
facts = Relations(positive=(EC1, EJ1))
vacuum = ψ(0, 0, 0)
excited = ψ(1, 0, 0)
gap = simplify(excited' * H4 * excited - vacuum' * H4 * vacuum, facts)
~~~

The reducer groups terms by the expression under the square root.
It treats `sqrt(r)` and `r^(1//2)` as the same real root. Each mode
retains its own denominator until the local facts justify cancellation.
The compact square root rule covers ratios of real variables with exact
integer or rational factors. More general radicals can remain unevaluated.

### Positive bases and powers

The same local facts justify power identities beyond square roots.
For example, $(x^4)^{1/4}=x$ for positive $x$. Without that information,
$x$ could be negative and the fourth root would give $|x|$. The
[power rules](../../src/core/symbolic/radicals.jl) check the bases
before grouping exact rational powers. This works for exponents
such as $2/3$ as well as $1/4$.

For the coupling between two modes, take all four energy parameters
to be positive. The two phase factors combine into one fourth root.

$$
\left(\frac{2E_{C1}}{E_{J1}}\right)^{1/4}
\left(\frac{2E_{Cc}}{E_{Jc}}\right)^{1/4}
=
\left(\frac{4E_{C1}E_{Cc}}{E_{J1}E_{Jc}}\right)^{1/4}.
$$

The coupling also contains a prefactor. Write $X=E_{C1}E_{Cc}$,
$Y=E_{J1}E_{Jc}$ and $d=E_{C1c}>0$. Dividing by the phase factors
subtracts $1/4$ from the power of $X$ and adds $1/4$ to the power of
$Y$. The numerical factor becomes $2/4^{1/4}=\sqrt{2}$.

$$
g_{1c}=\frac{2X}{d(4X/Y)^{1/4}}
      =\frac{\sqrt{2}\,X^{3/4}Y^{1/4}}{d}.
$$

For the direct qubit coupling, set $X=E_{C1}E_{C2}$, $Y=E_{J1}E_{J2}$
and $d=E_{C12}>0$. The numerator includes a second contribution.
Only a factor common to both summands can be pulled out.

$$
g_{12}=\frac{2(X+dE_{Cc})}{d(4X/Y)^{1/4}}
      =\frac{\sqrt{2}\,(X+dE_{Cc})Y^{1/4}}{dX^{1/4}}.
$$

The [coupling tests](../../test/quantum/canonical/exact_scalars.jl)
check both signs, exact arithmetic and repeated simplification.
When extracting a numerical power would introduce a floating-point
coefficient, the reducer can keep that power in the original ratio.

Use exact rational exponents in Julia. A floating-point exponent
does not declare an exact fraction. With real symbolic exponents
$p,q$ and a positive scalar $x$, the same-base rules can also combine
$x^p x^q$, $x^p/x^q$ and $(x^p)^q$. The exponents become $p+q$,
$p-q$ and $pq$, respectively. These rules apply to scalar coefficients.
Products of quantum operators retain their order.

One separate limitation concerns an explicitly guarded division. For
`q = guarded_divide(x, x)`, a negated `QExpr(q)` can retain the quotient
under a local `Nonzero()` assumption. Recheck `guarded_divide(q, facts)`
before negating it when the new scope establishes the denominator.
This case uses `ScalarQuotient`. The energy calculation uses native
Symbolics coefficients.

**Exit check.** The motivating examples work for local and joint kets.
`collect_coefficients(c^2 * A + s^2 * A)` returns `A`. Applying
`simplify` again leaves the result unchanged. No new call to
`interpret` or `generate_map` is needed for any scalar identity.

## 2. Share exact construction across scalar entry points

The methods in [exact.jl](../../src/core/symbolic/exact.jl) dispatch
on the scalar function and argument. Operator overloads and Taylor
coefficients live in [operator_functions/](../../src/quantum/formalisms/canonical/operator_functions/).

| Input | Exact behavior |
| --- | --- |
| `cos`, `sin`, `exp` on integers and rationals | Hold the native call. Reduce zero to 1, 0 and 1 respectively. Normalize signs for even cosine and odd sine where a negative literal is explicit. |
| Square roots | Reuse the perfect-square check on numerator and denominator. Hold an irrational root. Preserve the real-domain check for negative inputs. |
| Symbolic constants and variables | Preserve `π` and symbolic parameters. Test exact special angles only where their structure is still available. Never infer a multiple of π from a decimal. |
| Complex coefficients | Reduce real and imaginary components separately. For an exact real angle `t`, use the existing Euler form for `exp(im*t)` with held cosine and sine. Preserve conjugation and the distinction between a real angle and a complex parameter. |
| Explicit floating-point input | Keep ordinary numeric behavior and existing finite-value checks. Do not introduce tolerances into symbolic equality. |

The [algebra parser](../../src/quantum/formalisms/canonical/algebras/parser.jl)
routes unqualified `sqrt`, `sin`, `cos` and `exp` calls in basis and
parameterized rules through the shared constructor. This also covers
[operator functions acting on eigenstates](../../src/quantum/formalisms/canonical/operator_functions/actions.jl).
The zero ladder weight still short-circuits before construction of an
out-of-range state.

The [displacement example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/coherent_states.ipynb) uses
`(1//2) * (α * conj(β) - conj(α) * β)` for the exponent. Dividing an
integer expression by `2` in Julia can introduce a float before `exp`
runs. The [tests](../../test/quantum/canonical/coherent_states.jl) cover
both exact and floating-point labels.

**Exit check.** An exact coefficient survives substitution, conjugation,
display and repeated simplification. Ordinary Julia and standalone
Symbolics expressions keep their native behavior. No new scalar type
or additional package dependency is needed.

## 3. Add explicit numerical evaluation

The exported `numerical` has a [scalar method](../../src/core/symbolic/numerical.jl)
and a [canonical overload](../../src/quantum/formalisms/canonical/transformations/numerical.jl).

| Call | Result |
| --- | --- |
| `numerical(cos(Num(2)))` | The machine value of `cos(2.0)` |
| `numerical(1//3)` | A floating-point approximation to one third |
| `numerical(cos(Num(2)) + im * sin(Num(2)))` | A complex floating-point coefficient |
| `numerical(cos(b1.N) * ψ)` | Simplify the declared action first, then approximate its scalar coefficient. Preserve the integer state label. |
| `numerical(cos(b1.N))` | The same formal operator cosine. No matrix or cutoff is implied. |
| `numerical(cos(θ) * ψ)` | Keep the unresolved coefficient. Use `numerical(substitute(expr, θ => 2))` to supply a value. |
| `numerical.(operator_matrix(A, basis))` | Convert entries of a matrix the caller already requested. |

**Free variables.** Approximate a scalar coefficient
only when the entire coefficient is closed after exact simplification.
For example, keep `θ * cos(Num(2))` together and exact when θ is free.
Apply this rule to the combined weight even if it was written as
separate scalar factors in a quantum product. Independent summands can
still have closed weights. Preserve unresolved domain guards.

For supported closed scalar trees, use the installed Symbolics numerical
folding path (`fold=Val(true)`) only after checking the operations and
their domains. Unwrap and convert exact literals explicitly. Folding
alone leaves some rational literals intact and can approximate part of
an open expression. Limit evaluation to supported arithmetic and known
functions. Never execute an arbitrary registered user call to decide if
it is numeric. Report a domain or overflow error for invalid or nonfinite
results. Start with machine precision for ordinary exact inputs. Preserve
existing explicit floating-point precision where supported.

The canonical method accepts the same relations and step budget
as `simplify`. Simplify once, then visit coefficient positions in the
result. A scalar result goes straight to core. Preserve labels, family
arguments, bound indices, spaces, operator order and algebra bindings.
Keep held operator calls, sums and trace objects intact when unresolved.
Use the existing `spectral_function` for finite matrix functions.
Avoid an implicit basis choice, expansion, diagonalization or use of
approximate values to discharge exact mathematical conditions.
Keep the first release to scalar numbers and canonical expressions.
The core `evaluate` API still handles map application. Do not introduce
an implicit conversion for every `Point`, `Map` or other formalism.

## 4. Verify behavior and cost

1. **Core tests.** Cover rational and complex arithmetic, held functions,
   parity, roots, free variables, symbolic substitution, protected
   division, nonfinite results and a registered function that must stay
   inert. Verify core loads independently of quantum mechanics.
2. **Quantum tests.** Compare direct, composite and joint eigenactions,
   both ket examples, typed zeros, bras, matrix elements and expectations.
   Keep `b1` and `b2` distinct. Verify a symbolic label and a bound sum
   retain their original domains. Test a restricted operator and two
   oppositely ordered words. Check that approximating a state never
   changes its labels or grants a normalization or unitarity proof.
3. **Performance.** Record warmed time and allocations before and after
   on [joint measurement](../../benchmark/joint_measurement.jl) and
   [Bell reduction](../../benchmark/bell_reduction.jl). Include a repeated
   weighted ket and a symbolic trigonometric sum. Ordinary numeric
   contractions should bypass Symbolics. Measure computation separately
   from notebook rendering. Investigate any material regression before
   widening the set of scalar rewrites.
4. **Delivery.** Run the focused tests after each stage, then the full
   suite and method ambiguity check. Extend the short
   [operator functions notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/operator_functions.ipynb)
   with exact and numerical results side by side and execute it in a
   fresh kernel. Keep the public guide on its agreed release schedule.

Arbitrary precision controls, custom evaluation registries and general
symbolic calculus remain outside this change.

## Verification results

All 4,209 assertions passed on Julia 1.13.2 with `-O0`. The ambiguity
check returned no method pairs. Both updated notebooks ran in fresh
IJulia kernels. All 55 example notebooks passed format validation.

These are warmed medians on the development machine, excluding display.
The first three rows use eleven calls to `simplify` on prebuilt expressions
with `ψ` a single ket of eigenvalue one and `c, s` as above. The last
two rows use the three samples in each benchmark script.

| Calculation | Before (ms) | After (ms) | Before (bytes) | After (bytes) |
| --- | ---: | ---: | ---: | ---: |
| `2 * ψ + 3 * ψ` | 1.593 | 0.007 | 2,648,784 | 6,208 |
| `c^2 * ψ + s^2 * ψ` | 2.250 | 0.103 | 2,659,168 | 65,568 |
| `cos(N) * ψ` | 0.314 | 0.029 | 455,344 | 15,952 |
| Four joint measurements | 0.749 | 0.829 | 460,752 | 460,880 |
| Bell reduction cell | 2.521 | 2.913 | 1,699,704 | 1,700,248 |

The two larger calculations allocated less than 0.04% more memory.
The short timing samples varied. A further 51 warmed calls on the final
code gave medians of 0.604 ms for joint measurements and 2.527 ms for
Bell reduction. The trigonometric case now also finishes the identity
and returns the original ket.
