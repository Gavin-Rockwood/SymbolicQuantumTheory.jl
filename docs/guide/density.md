# Trace out a system and characterize a mixed state

A pure state of two qubits can give a mixed state when you observe just one qubit. A density operator describes both cases. Its trace is one, while its purity tells you whether the state occupies a single direction.

## Make a density operator

For a normalized ket $|\psi\rangle$, `density(ψ)` forms the outer product $|\psi\rangle\langle\psi|$. Build a pair where the only configurations are both zero and both one. The common amplitude below has squared magnitude $1/2$, so the state is normalized.

```@example guide-density
using SymbolicQuantumTheory
using LinearAlgebra: tr
using Symbolics: @variables

@algebra Qubit HilbertSpace(:qubit; dimension=2) begin
    @operator Z :hermitian
    @operator N :hermitian
    @trace Z = 0
    @basis state(n ∈ 0:1) begin
        @eigen Z => 1 - 2n
        @eigen N => n
    end
end

a, b = Qubit(:a), Qubit(:b)
u = a.state(0) * b.state(0)
v = a.state(1) * b.state(1)
ρ = density(((1 + im) // 2) * (u + v))
normalization = simplify(tr(ρ))
@assert normalization == 1 # hide
normalization
```

`tr` returns a matching `@trace` declaration immediately. Otherwise it writes a symbolic sum of diagonal matrix elements. Here `simplify` can evaluate that sum because the trace of an outer product is the overlap of its bra and ket. For a complete finite basis, `expand` can list the diagonal contributions explicitly. In an infinite space, a formal sum alone gives no guarantee that the trace exists.

## Inspect a held trace

The declaration gives the trace of $\hat Z$ as zero. The trace of the number operator $\hat N$ uses its two diagonal entries, zero and one. Inspect the sum before enumerating its terms.

```@example guide-density
declared_trace = tr(a.Z)
held_trace = tr(a.N)
spectrum = Spec(a.N)
@assert declared_trace == 0 && simplify(expand(held_trace)) == 1 # hide
@assert spectrum.operator == a.N # hide
held_trace
```

`Spec(a.N)` names the spectrum as a symbolic domain. Creating it leaves the eigenvalues unevaluated. When a finite trace is written as a sum over its spectrum, each eigenvalue contributes with its algebraic multiplicity. See [Core traces](../core/traces.md) for the corresponding map-level operation.

## Forget the second qubit

`ptrace(ρ, b)` contracts the bra and ket indices for `b`, leaving an operator on `a`. Predict whether the off-diagonal term $|00\rangle\langle11|$ survives. Its contribution contains the second qubit's overlap $\langle1|0\rangle=0$.

```@example guide-density
ρa = ptrace(ρ, b)
half_mixture = density((1 // 2) * density(a.state(0)) + (1 // 2) * density(a.state(1)))
matrix = operator_matrix(ρa, a.state)
@assert matrix == operator_matrix(half_mixture, a.state) # hide
@assert matrix == [1//2 0; 0 1//2] # hide
matrix
```

The remaining diagonal weights are both one half. `purity` gives $\operatorname{tr}(\hat\rho^2)$. `entropy` gives the von Neumann entropy in bits by default. The equal mixture has purity $1/2$ and one bit of entropy, while the full pure state has purity one and entropy zero.

```@example guide-density
full = (purity(ρ), entropy(ρ))
part = (purity(ρa), entropy(ρa))
@assert full == (1, 0) # hide
@assert part[1] == 1 // 2 && part[2] ≈ 1 # hide
(full, part)
```

If the spectrum cannot be read directly from the state, supply a complete finite basis with `entropy(ρa; basis=a.state)`. The [Bell example](../examples/bell.md) shows how measurements on the two factors reveal their correlations.

## Check symbolic mixture weights

The mixture with weights $p$ and $1-p$ has trace one. To verify that it is a density operator, the weights also need to be nonnegative. Inspect `density_conditions` before and after supplying those facts.

```@example guide-density
@variables p
weighted = p*density(a.state(0)) + (1-p)*density(a.state(1))
facts = Relations(; assumptions=(Assumption(p, Nonnegative()),
                                 Assumption(1-p, Nonnegative())))
pending = density_conditions(weighted)
@assert !isempty(pending) # hide
@assert isempty(density_conditions(weighted; relations=facts)) # hide
pending
```

The unresolved conditions express the interval $0\le p\le1$. At either endpoint one of the weights vanishes, so the state becomes pure.

For a general operator, you may see `Positive()` among the requirements. It means that every state has a nonnegative expectation of that operator. For the diagonal mixture above, testing each basis state gives exactly the two conditions on the weights.

## Apply a function to eigenvalues

For a Hermitian operator in a complete finite orthonormal basis, `spectral_function` constructs the matrix of a function of that operator. The eigenvalues of $\hat Z$ are $1$ and $-1$, so exponentiating them gives diagonal values $e$ and $e^{-1}$.

```@example guide-density
exp_Z = spectral_function(exp, a.Z, a.state)
values = operator_matrix(exp_Z, a.state)
@assert values ≈ [exp(1) 0; 0 exp(-1)] # hide
values
```

This calculation evaluates the function on a finite spectrum. For symbolic operator functions and series, see [operator functions](operator-functions.md).
