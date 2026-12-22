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
