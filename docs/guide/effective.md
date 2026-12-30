# Solve for an effective Hamiltonian

Two modes exchange a single excitation. When their energies differ, a weak exchange shifts each level even when the excitation mostly stays on its original mode. A Schrieffer–Wolff transformation finds the change of frame that removes the exchange order by order and leaves those shifts.

## Follow one virtual transition

Let $\hat H=\hat H_0+g\hat V$, where $\hat H_0=E_x\hat N_x+E_y\hat N_y$ and $\hat V=\hat T+\hat T^\dagger$. The operator $\hat T=\hat a_x^\dagger\hat a_y$ moves the excitation from $y$ to $x$. Its gap is $\Delta=E_x-E_y$, so $[\hat H_0,\hat T]=\Delta\hat T$.

In the [frame convention](frames.md) with $U=e^{\hat S}$, a generator $\hat S=g\hat S_1+\cdots$ gives the first-order correction $g(\hat V+[\hat S_1,\hat H_0])$. Choose $\hat S_1=(\hat T-\hat T^\dagger)/\Delta$. Then $[\hat S_1,\hat H_0]=-\hat V$, cancelling the exchange.

At second order the commutator term is $\tfrac12g^2[\hat S_1,\hat V]$. Suppose $E_x>E_y$. On the higher-energy state $|1,0\rangle$, the virtual path $|1,0\rangle\to|0,1\rangle\to|1,0\rangle$ has two matrix elements of magnitude $|g|$ and energy denominator $+\Delta$. The energy shift is $g^2/\Delta$. The reverse path has denominator $-\Delta$ and shifts the other level in the opposite direction.

## Ask the algebraic solver for the frame

Declare the number and ladder operators and the commutators that let the solver find the gaps. With $\Delta$ symbolic, supply evidence that it is nonzero.

```@example guide-effective
using SymbolicQuantumTheory
using Symbolics: @variables

@algebra Mode begin
    @operator N :hermitian
    @operator a create
    @adjoints a => create
    @commutators begin
        [N, a] => -a
        [N, create] => create
        [a, create] => 1
    end
    @products begin
        create * a => N
    end
end

@variables Δ Ey g
x, y = Mode(:x), Mode(:y)
H0 = (Ey + Δ) * x.N + Ey * y.N
T = x.create * y.a
V = T + T'
facts = Relations(; assumptions=(Assumption(Δ, Nonzero()),))
requires_gap = try # hide
    schrieffer_wolff(H0, V; parameter=g) # hide
    false # hide
catch err # hide
    err isa ArgumentError # hide
end # hide
@assert requires_gap # hide
sw = schrieffer_wolff(H0, V; parameter=g, relations=facts)
sw.generator
```

The returned generator starts with $g(\hat T-\hat T^\dagger)/\Delta$. Read the Hamiltonian and the transformed observable from the same result. For example, a population measurement in the original frame is represented by the dressed number operator in the new frame.

```@example guide-effective
@assert sw.discarded_order == 3 # hide
@assert frame_transform(H0, V, sw) == sw.effective_hamiltonian # hide
sw.effective_hamiltonian
```

The `SchriefferWolffResult` stores both series. Read `sw.generator_coefficients[1]` for the coefficient of $g$ in the generator and `sw.hamiltonian_coefficients[3]` for the coefficient of $g^2$ in the Hamiltonian. The Hamiltonian list starts at degree zero. Here `sw.discarded_order` is three, the first degree omitted.

```@example guide-effective
dressed_number = transform(x.N, sw)
dressed_number
```

The dressed number operator contains a swap term already at first order. It comes from $[\hat S_1,\hat N_x]=-(\hat T+\hat T^\dagger)/\Delta$. Removing exchange from the Hamiltonian changes how you represent the original population measurement.

A proven zero gap is retained by the default algebraic split. Without enough facts to decide whether a transition gap is zero, the solver cannot divide by it. Show the solver the relevant nonzero fact if it holds. Even with that fact, the expansion describes weak coupling, so compare $|g|$ with $|\Delta|$.

## Match the calculation to the available data

| Available information | How to solve |
| --- | --- |
| Known commutators and nonzero gaps | Use the algebraic solver. Add `conserve=(N,)` to keep transitions preserving a chosen charge. See [retained exchange](../examples/exchange.md). |
| A finite orthonormal basis in which $\hat H_0$ is diagonal | Supply `basis` and optionally `labels` and `blocks` to specify basis order and retained blocks. See the [dispersive pair](../examples/dispersive.md) for a fourth-order check and an observable comparison. |
| Selected number states of a single oscillator | Supply `occupation=(basis=mode.number, levels=(0, 2))`. Intermediate virtual states can include levels outside the selection. See [the oscillator shift](../examples/kerr.md). |
| A finite harmonic drive and static $\hat H_0$ | Supply `time=t` to the algebraic solver. The divisor for a harmonic $e^{-i\nu t}$ is $\Delta-\hbar\nu$. See [driven exchange](../examples/driven.md). |

Orders one through four are supported, with two as the default. `max_terms` bounds the symbolic expansion in an algebraic solve, matrix entries in a finite calculation, and the virtual stencil in an occupation calculation. When `parameter` is numeric, use `frame_transform(H0, V, sw)` with the unweighted first-order operator `V`. A symbolic solve can also replay the expression `frame_transform(H0 + g*V, sw)`.

**Try changing the detuning.** If the modes swap which one has higher energy, $\Delta$ changes sign. The shift on the mode $x$ then changes sign too. At exact resonance the detuned formula is singular. Keep the degenerate transition in the effective Hamiltonian. The [tunable coupler example](../examples/coupler.md) shows how to keep two degenerate states in one block.

## From an effective Hamiltonian to a gate

For a solved frame `sw`, `dressing(sw, t)` maps effective states back
to the lab at time `t`. Call `propagator(sw, (a, b))` to enter that
frame at `a`, evolve there and return to the lab at `b`. With a static
effective Hamiltonian this gives a product of operator exponentials
ready for `SymbolicQuantumTheory.compile`.

If a retained transition still varies in time, the middle propagator
stays held. Use `magnus(sw, (a, b); order=2)` or
`dyson(sw, (a, b); order=2)` to expand that evolution. The endpoint
factors use the generator from the original SW solve. To inspect just
the Magnus generator in the effective frame, pass `generator=true`.
The two changes of basis belong outside its exponential. For a worked
example, [compare the gate with an exact rotating-frame solution](../examples/driven.md#Predict-the-gate-in-the-lab-frame).

## Follow one dressed state

Use `perturbation(H0, V, ket; parameter=g, order=2, relations=facts)` to follow a single nondegenerate eigenstate. Declare how the operators act on the basis so the solver can find the states reached from `ket`. The commutators above alone do not specify those actions.

For real $g$ with $|g|\ll|\Delta|$, the excitation initially on $x$ acquires a small amplitude on $y$.

$$
|1,0\rangle \longrightarrow
\left(1-\frac{g^2}{2\Delta^2}\right)|1,0\rangle
+\frac{g}{\Delta}|0,1\rangle + O(g^3).
$$

The quadratic term keeps the state normalized through second order. Read `result.state` and `result.energy` for the truncated series. Entry `k+1` of `state_coefficients` and `energy_coefficients` gives the coefficient of $g^k$. Coefficients must be exact, so write rationals or symbols and substitute numbers into the result afterwards. For $\hat H_0+g\hat V+g^2\hat W$, pass `(V, W)` as the second argument.

A symbolic gap is assumed nonzero by default and listed in `result.assumptions`. The result holds only where every listed gap is nonzero. With `gaps=:require` the solve stops unless you assert the gap with `Assumption(Δ, Nonzero())` in `relations`. A stopped solve refuses `state` and `energy` and says why. At resonance, diagonalize the coupled states together. The [Kerr example](../examples/kerr.md) computes a dressed state and checks its shift against the effective Hamiltonian.

## Resolve a resonant pair

What if two orthogonal states start at the same energy? A flip couples them at first order. Following either state alone would require dividing by zero. Instead, the solver adds the partner to the retained block and diagonalizes the interaction there.

```@example guide-effective
@algebra Doublet begin
    @operator H :hermitian
    @operator X :hermitian
    @operator Z :hermitian
    @basis level(n ∈ 0:1) begin
        @eigen H => 5
        @eigen Z => 1 - 2n
        @action X => level(1 - n)
    end
end

pair = perturbation(Doublet.H, Doublet.X, Doublet.level(0); parameter=g, order=2)
@assert pair.bare_states == (Doublet.level(0), Doublet.level(1)) # hide
@assert pair.hamiltonian_coefficients[2] == [0 1; 1 0] # hide
pair.effective_hamiltonian
```

The matrix uses the order of `pair.bare_states`. Supply a tuple of kets as the third argument to choose this order or retain nearby levels together. The symmetric and antisymmetric combinations have energies $5+g$ and $5-g$. The observable `Z` remains diagonal in the retained basis even though it exchanges the two eigenbranches.

```@example guide-effective
@assert transform(Doublet.Z, pair) == [1 0; 0 -1] # hide
@assert length(pair.branches) == 2 # hide
[(branch.energy, branch.state) for branch in pair.branches]
```

Each branch reports `energy_order` and `state_order`. A splitting at degree one can require the degree-three Hamiltonian to determine a second-order ket correction. Here the solve stops at degree two. Use `branch.next_order` to see what to request next. `transform(A, pair)` contracts the observable with the dressed columns through `pair.block_order`.

Check `pair.discovery` before interpreting the spectrum. A finite search can miss a disconnected partner. Inspect `pair.assumptions` for the gaps taken to be nonzero, `pair.conditions` for what stopped a solve and `pair.unresolved` for subspaces with no established individual eigenvectors.
