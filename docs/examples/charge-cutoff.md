# Why does a finite charge cutoff break a unitary shift?

Imagine a system with two extra units of charge. Add one, then remove one. You expect to end up back at two. Why might a matrix calculation give zero instead?

Write $|n\rangle$ for the state with charge $n$. The shift operator $\hat S$ adds one unit. Its adjoint $\hat S^\dagger$ undoes that step. When every integer charge is available, we can follow the trip by hand.

$$
|2\rangle \xrightarrow{\hat S} |3\rangle
          \xrightarrow{\hat S^\dagger} |2\rangle.
$$

In Julia, `ℤ` means all integers. The `@action` line tells the package how the first arrow works. Since this shift is unitary, its adjoint is its inverse.

```@example cutoff
using SymbolicQuantumTheory
using LinearAlgebra: I, Symmetric, SymTridiagonal, eigen, norm

@algebra Charge begin
    @operator N
    @operator S :unitary
    @basis charge(n ∈ ℤ) begin
        @eigen N => n
        @action S => charge(n + 1)
    end
end;
```

## Move the cutoff inside the product

Now keep just five charges, from $-2$ through $2$. This choice is the **cutoff**. Notice which state in the trip falls outside it.

First, let the system complete the trip before selecting the five rows and columns. Julia writes the adjoint as `Charge.S'`. The operator on the right acts first.

```@example cutoff
labels = -2:2
whole = operator_matrix(Charge.S' * Charge.S, Charge.charge; labels)
```

Next, make a five-state matrix `T` for just the first step. We can then use `T'` to try to come back. In both matrices the last row and column correspond to charge two, so `[end, end]` gives the amplitude to start and finish there.

```@example cutoff
T = operator_matrix(Charge.S, Charge.charge; labels)
@assert (whole[end, end], (T' * T)[end, end]) == (1, 0) # hide
whole[end, end], (T' * T)[end, end]
```

The result is `(1, 0)`. The first entry is one because the trip through charge three succeeds. The second is zero because `T` has no row for charge three. Its last column is all zeros. Once the first step gives the zero vector, applying `T'` still gives zero.

We can express the difference with a projection $\hat P$, which keeps the five chosen states and discards everything else. In the first line below the projection acts only at the ends of the trip. In the second it also acts midway.

$$
\begin{aligned}
\hat P\hat S^\dagger \hat S\hat P &= \hat P,\\
(\hat P\hat S\hat P)^\dagger(\hat P\hat S\hat P)
&= \hat P-|2\rangle\langle 2|.
\end{aligned}
$$

The term $|2\rangle\langle 2|$ picks out precisely the starting state whose return trip failed. Every other retained state has room to move up one step.

**Try a wider cutoff.** If we keep `-3:3`, what happens to the return trip from charge two? Rerun both calculations with the wider range and use `[end-1, end-1]` to follow the same charge. You should get `(1, 1)` because charge three is now available. Using `[end, end]` gives `(1, 0)` again, this time for charge three.


## Build a transmon Hamiltonian

For a transmon at zero offset charge, the charging energy grows with the square of the charge. The Josephson term connects neighboring charges. Write $E_C$ for the charging energy scale and $E_J$ for the Josephson energy.

$$
\hat H=4 E_C\hat N^2-\frac{E_J}{2}(\hat S+\hat S^\dagger).
$$

Choose $E_C=1/4$ and $E_J=2$ in the same energy units. The diagonal entries should be $n^2$, and the two neighboring diagonals should be $-1$.

```@example cutoff
E_C, E_J = 1 // 4, 2 // 1
hamiltonian = 4 * E_C * Charge.N * Charge.N - (E_J / 2) * (Charge.S + Charge.S')
Hcut = operator_matrix(hamiltonian, Charge.charge; labels)
diagonal = [4 * E_C * n^2 for n in labels]
hops = fill(-E_J / 2, length(labels) - 1)
@assert Hcut == SymTridiagonal(diagonal, hops) # hide
Hcut
```

## Check the lowest eigenpair

The matrix entries are exact. Convert them to floating point for the numerical eigensolver. If the pair $(E,v)$ solves the matrix problem, the residual $\|H_{\mathrm{cut}}v-Ev\|$ should be close to zero.

```@example cutoff
Hfloat = Symmetric(Float64.(Hcut))
spectrum = eigen(Hfloat)
energy, vector = first(spectrum.values), spectrum.vectors[:, 1]
residual = norm(Hfloat * vector - energy * vector)
@assert residual < 1e-10 # hide
(; energy, residual)
```

The lowest energy is about $-1.069$ in the chosen units. A small residual tells you that the vector solves this **five-state** problem. To test the cutoff itself, widen the charge range and compare the lowest energies. Those are two different accuracy checks.

For a driven transmon, you can also compare the final gate as you widen the charge range. The [Gaussian X gate example](transmon-x-gate.md) does this twice, first varying the number of charge states and then varying how many energy eigenstates survive after diagonalization.

For the row and column conventions, see [operator matrices](../guide/representations.md). For the algebra behind the two round trips, see [projections and adjoints](../core/adjoints.md).
