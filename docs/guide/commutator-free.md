# Commutator-free propagation

Suppose a control field turns continuously from $X$ toward $Y$.
How accurately can we predict the gate with a budget of 16 matrix
exponentials? We can take 16 short steps, sampling the field once
per step, or eight longer steps, sampling it twice per step.

Both methods use `commutator_free`. Here `order` refers to how the
error scales with the step width. In the [Fer expansion](fer.md),
`order` counts powers of the Hamiltonian.

## Compile one step

Use a rotating field with angular frequency one and $\hbar=1$,

$$
H(t)=g\bigl(\cos(t)X+\sin(t)Y\bigr).
$$

Keep the start time $a$, end time $b$ and strength $g$ free so the
same compiled step works anywhere in the pulse.

```@example guide-cf
using SymbolicQuantumTheory
using Symbolics: @variables
using LinearAlgebra: I, norm

@algebra TurningSpin HilbertSpace(:turning_spin; dimension=2) begin
    @operator X :hermitian
    @operator Y :hermitian
end

@variables t a b g
H = g * (cos(t) * TurningSpin.X + sin(t) * TurningSpin.Y)
U = propagator(H, (a, b); time=t)
midpoint = commutator_free(U; order=2)
fourth = commutator_free(U; order=4)
midpoint
```

Exponential midpoint freezes the Hamiltonian at the center of the
step. With $h=b-a$ and $G(t)=-iH(t)/\hbar$, its gate is
$\exp[hG(a+h/2)]$.

The fourth-order step samples the field on either side of the center.
Let $G_1$ and $G_2$ be the values of $G$ at
$a+h(1/2-\sqrt{3}/6)$ and $a+h(1/2+\sqrt{3}/6)$. The gate is

$$
\begin{aligned}
U_4(b,a)&=e^{h(\alpha G_1+\beta G_2)}
           e^{h(\beta G_1+\alpha G_2)},\\
\alpha&=\frac{3-2\sqrt{3}}{12},\qquad
\beta=\frac{3+2\sqrt{3}}{12}.
\end{aligned}
$$

The right factor acts first and gives more weight to the earlier
sample for a forward step. This product accounts for the changing
direction of the field without constructing commutators or evaluating
nested integrals. Both methods preserve unitarity for Hermitian
inputs up to roundoff.

```@example guide-cf
x = [0 1; 1 0]
y = [0 -im; im 0]
z = [1 0; 0 -1]
operators = Dict(TurningSpin.X => x, TurningSpin.Y => y)

prepare(expr) = SymbolicQuantumTheory.compile(expr, TurningSpin, operators; free_parameters=(a, b, g))
step2 = prepare(midpoint)
step4 = prepare(fourth)
nothing # hide
```

## Keep the drive phase continuous

Use `propagate` to apply the compiled step on a grid. The first two
free parameters must be the start and end of the step. The remaining
arguments, here just `strength`, stay fixed throughout the pulse.
Each call receives absolute times. Passing `(0, h)` repeatedly would
restart the field along $X$ each time.

```@example guide-cf
left, right, strength = 0.25, 3.25, 0.7
forward = propagate(step4, (left, right), strength; steps=8)
backward = propagate(step4, (right, left), strength; steps=8)
@assert backward * forward ≈ I
forward
```

Reversing the interval checks that the step is reversible.
We also need an independent accuracy check. In the rotating frame
defined by $R(t)=e^{-itZ/2}$ with
$\lvert\psi_{\mathrm{lab}}\rangle=R(t)\lvert\psi_{\mathrm{rot}}\rangle$,
the Hamiltonian is constant, $gX-Z/2$. This gives an exact gate in
the original frame.

```@example guide-cf
rotation(s) = exp(-im * (s/2) * z)
rotating_gate = exp(-im * (right-left) * (strength*x - z/2))
target = rotation(right) * rotating_gate * rotation(left)'

gate_error(step, n) = norm(propagate(step, (left, right), strength; steps=n) - target)
for budget in (8, 16, 32)
    e2 = gate_error(step2, budget)
    e4 = gate_error(step4, budget ÷ 2)
    @assert e4 < e2 # hide
    println((; budget, midpoint=round(e2; sigdigits=4), fourth=round(e4; sigdigits=4)))
end
```

## Compare equal work

Each method uses 16 Hamiltonian samples and 16 matrix exponentials
in the middle row. The Frobenius error falls from about $0.00438$ for
midpoint to $0.0000455$ for fourth order. These counts describe the
work in the formula. Wall time also depends on matrix assembly and
the cost of each exponential.

For a smooth drive, halving the step width should eventually reduce
the error by a factor of four for midpoint and sixteen for fourth
order. Check that behavior on the actual pulse.

For repeated calls, pass the compiled plan directly to `propagate`.
That gives the solver access to the matrices inside each step. For
small dense gates it can keep intermediate matrices at a fixed size
throughout the loop. You still get the usual matrix or QuantumToolbox
object at the end. Wrapping the plan in a callback hides that structure.
The [transmon benchmark](../examples/transmon-x-gate.md#Which-pulse-workflow-should-I-reuse?)
compares runtime, memory allocations and gate accuracy on a sweep
of 100 amplitudes.

## Let the grid refine itself

Pass `tol` to compare each full step $V$ with the product of two
half steps $V_2V_1$. The later half multiplies on the left. For a
$d$-dimensional gate, the discrepancy is

$$
\delta=\frac{\lVert V_2V_1-V\rVert_F}{\sqrt{d}}.
$$

Each interval gets a share of the tolerance proportional to its
duration. If the discrepancy fits that share, `propagate` keeps the
two-half-step result. Otherwise it splits the interval, reusing both
computed halves in the next comparison.

```@example guide-cf
result = propagate(step4, (left, right), strength;
                   steps=2, tol=1e-5, diagnostics=true)
stats = result.stats
@assert stats.rejected > 0 # hide
@assert stats.exponentials == 2 * stats.evaluations # hide
@assert norm(result.gate - target) < 1e-5 # hide
println((; stats.accepted, stats.rejected, stats.evaluations))
println((; stats.exponentials, stats.scalar_solves, stats.solver_steps))
println((; stats.max_discrepancy, actual_error=norm(result.gate - target)/sqrt(2)))
```

An accepted interval contributes its refined gate. A rejected interval
adds more trials. The largest discrepancy includes rejected trials.
The actual error
here comes from the exact reference. In a new model you usually
have only the estimate. The commutator-free plan uses no scalar
solver. A compiled [Magnus pulse](representations.md#Reuse-a-smooth-pulse-across-amplitudes)
can also use `propagate`, with its own scalar integration tolerances.

Use `boundaries=(t₁, t₂)` to add known switching times to the initial
grid. No step crosses a switch. `max_steps` caps calls to the step,
including trial evaluations. `min_width` limits refinement. Exceeding
a limit raises an error.

## When two estimates agree and both are wrong

Consider four complete cycles of $H(t)=\cos(8\pi t)X$ on $[0,1]$.
All Hamiltonians commute and the signed pulse area vanishes, so the
exact gate is the identity. Midpoint samples the full interval at
$t=1/2$ and the two halves at $t=1/4$ and $3/4$. Each sample lands on
a maximum. The field appears constant.

```@example guide-cf
carrier = propagator(cos(8π*t) * TurningSpin.X, (a, b); time=t)
sample = SymbolicQuantumTheory.compile(commutator_free(carrier; order=2), TurningSpin,
                 Dict(TurningSpin.X => x); free_parameters=(a, b))
coarse = propagate(sample, (0.0, 1.0); tol=1e-6, diagnostics=true)
resolved = propagate(sample, (0.0, 1.0); steps=16)
@assert coarse.stats.max_discrepancy < 1e-12 # hide
@assert norm(coarse.gate - I) > 1 # hide
@assert resolved ≈ I # hide
(; estimate=coarse.stats.max_discrepancy,
   coarse_error=norm(coarse.gate - I)/sqrt(2),
   resolved_error=norm(resolved - I)/sqrt(2))
```

Start with enough steps to resolve the fastest oscillation. Then
repeat with a finer initial grid, even when the tolerance check
passes.
