# How do two exchanges act on three Fibonacci anyons?

Take three Fibonacci anyons of charge $\tau$ and fix their total charge to $\tau$. The fusion rule $\tau\times\tau=1+\tau$ means that the first two anyons can fuse through either the vacuum channel $1$ or the channel $\tau$. Both intermediate charges can then fuse with the third anyon to give the required total charge. These two paths give the ordered basis $(|1\rangle,|\tau\rangle)$ for this sector. The labels describe the intermediate charge of the pair, and both states have the same total charge. [Trebst et al., §2](https://arxiv.org/pdf/0902.3275)

## Change the pairing before exchanging

Exchanging anyons 1 and 2 acts diagonally because they are the pair fused first. To exchange anyons 2 and 3, first change coordinates to a basis that fuses those two anyons first. Apply the exchange phases there, then return to the original coordinates. With $\phi=(1+\sqrt{5})/2$ and channels in the order $(1,\tau)$, use the following convention. [Trebst et al., §2, Eqs. (2.4), (2.7) and (2.8)](https://arxiv.org/pdf/0902.3275)

$$
F=\begin{pmatrix}
\phi^{-1} & \phi^{-1/2}\\
\phi^{-1/2} & -\phi^{-1}
\end{pmatrix},
\qquad
R=\begin{pmatrix}
e^{4\pi i/5} & 0\\
0 & e^{-3\pi i/5}
\end{pmatrix}.
$$

In this convention $F^2=I$, since $\phi^{-2}+\phi^{-1}=1$. The first exchange is $B_1=R$, and the second is $B_2=FRF^{-1}$. The latter is generally off-diagonal in the original basis because a definite channel for the first pair can be a superposition of channels for the second pair.

## Build the two operators

Use Julia labels `0` and `1` for the vacuum and $\tau$ channels, respectively. The matrix of `X` swaps the two basis states. The matrix of `Z` multiplies them by $+1$ and $-1$. This gives $F=\phi^{-1}Z+\phi^{-1/2}X$. The identity and `Z` are enough to build the diagonal matrix $R$.

```@example fibonacci-braids
using SymbolicQuantumTheory
using LinearAlgebra: Diagonal, I, norm

@algebra FibonacciSector HilbertSpace(:fibonacci_sector; dimension=2) begin
    @operator X Z
    @basis channel(c ∈ 0:1) begin
        @action X => channel(1 - c)
        @eigen Z => 1 - 2c
    end
end

fib = FibonacciSector
unit = operator(identitymap(fib.space))
φ = (1 + sqrt(5)) / 2
r₁, rτ = exp(4π * im / 5), exp(-3π * im / 5)

Fop = inv(φ) * fib.Z + inv(sqrt(φ)) * fib.X
B₁ = ((r₁ + rτ) / 2) * unit + ((r₁ - rτ) / 2) * fib.Z
B₂ = Fop * B₁ * Fop  # The inverse basis change is also Fop.
M₁ = numerical.(operator_matrix(B₁, fib.channel; labels=0:1))
M₂ = numerical.(operator_matrix(B₂, fib.channel; labels=0:1))
round.(M₂; digits=5)
```

## Check the exchange order and the braid relation

Construct reference matrices directly from the entries of $F$ and $R$, without the algebra declarations. Check that each exchange is unitary, then compare the ordered products. The exchanges do not commute, so performing the first exchange and then the second differs from reversing the order. They do satisfy the three-strand braid relation $B_1B_2B_1=B_2B_1B_2$. In operator products the rightmost exchange acts first.

```@example fibonacci-braids
F = [1/φ 1/sqrt(φ); 1/sqrt(φ) -1/φ]
R = Diagonal([r₁, rτ])
reference₂ = F * R * inv(F)
tol = 1e-12

@assert isapprox(M₁, R; atol=tol, rtol=0)
@assert isapprox(M₂, reference₂; atol=tol, rtol=0)
@assert norm(M₁' * M₁ - I) < tol
@assert norm(M₂' * M₂ - I) < tol

commutator_norm = norm(M₁ * M₂ - M₂ * M₁)
braid_error = norm(M₁ * M₂ * M₁ - M₂ * M₁ * M₂)
@assert commutator_norm > tol
@assert braid_error < tol
@assert norm(R * reference₂ - reference₂ * R) > tol # hide
@assert norm(R * reference₂ * R - reference₂ * R * reference₂) < tol # hide

(; commutator_norm, braid_error)
```

The nonzero commutator can also be seen directly. The off-diagonal entry $(B_2)_{12}$ equals $(r_1-r_\tau)\phi^{-3/2}$, so the same entry of $RB_2-B_2R$ is $(r_1-r_\tau)^2\phi^{-3/2}\ne0$. The braid residual in the code is a floating-point check.

The example supplies the channels, change of basis, and exchange phases for one fixed-charge sector. SQT represents the two-dimensional space and evaluates the specified operators. Enumerating fusion paths, choosing bases for other sectors, or deriving new $F$ and $R$ data would require additional input.
