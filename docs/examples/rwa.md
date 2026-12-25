# Which terms survive a rotating-wave approximation?

A two-level transition has angular frequency $101$ and is driven at $100$. The drive changes rapidly in the laboratory frame. In a frame turning at the drive frequency, part of the coupling stands still. Find that part and predict what happens when the drive is exactly on resonance.

## Write the laboratory Hamiltonian

Use units with $\hbar=1$. The energy of $|0\rangle$ is zero and that of $|1\rangle$ is $101$. Write $\hat N=|1\rangle\langle1|$, $\hat T_+=|1\rangle\langle0|$, and $\hat T_-=\hat T_+^\dagger$. The drive alternates the amplitude for transitions between the two levels.

$$
\hat H(t)=101\hat N+2\cos(\omega t)(\hat T_++\hat T_-),\qquad \omega=100.
$$

```@example example-rwa
using SymbolicQuantumTheory
using Symbolics: @variables
using LinearAlgebra: Diagonal

@algebra DrivenTransition HilbertSpace(:driven_transition; dimension=2) begin
    @operator N :hermitian
    @operator raise lower
    @adjoints raise => lower
    @commutators begin
        [N, raise] => raise
        [N, lower] => -lower
    end
    @basis level(n ∈ 0:1) begin
        @eigen N => n
        @action raise => (1 - n) * level(1 - n)
        @action lower => n * level(1 - n)
    end
end

@variables t
ω = 100
lab(gap) = gap * DrivenTransition.N +
           2cos(ω * t) * (DrivenTransition.raise + DrivenTransition.lower)
H = lab(101)
H
```

## Turn with the drive

Use $U=e^{i\omega t\hat N}$. It multiplies $|1\rangle$ by $e^{i\omega t}$ and leaves $|0\rangle$ unchanged. Conjugating $\hat T_+$ therefore supplies $e^{i\omega t}$, and conjugating $\hat T_-$ supplies $e^{-i\omega t}$. Combine these factors with $2\cos(\omega t)=e^{i\omega t}+e^{-i\omega t}$.

$$
\hat H_{\mathrm{rot}}(t)=(101-\omega)\hat N
+\hat T_++\hat T_-
+e^{2i\omega t}\hat T_++e^{-2i\omega t}\hat T_-.
$$

The diagonal subtraction $-\omega\hat N$ comes from the derivative of the frame. The remaining diagonal coefficient is the detuning. The last two terms rotate at twice the drive frequency. All of these terms are present after the exact transformation.

```@example example-rwa
rotated = rotating_frame(H, ω * DrivenTransition.N; time=t)
rotated
```

Now compare the exact result with a direct two-by-two conjugation at a nonzero time. Rows and columns are in the order $|0\rangle,|1\rangle$.

```@example example-rwa
matrix_at(A, time) = operator_matrix(numerical(substitute(A, t => time)), DrivenTransition.level)
sample_time = 0.013
U = Diagonal([1, exp(im * ω * sample_time)])
direct = U * matrix_at(H, sample_time) * U' - Diagonal([0, ω])
@assert isapprox(matrix_at(rotated, sample_time), direct; atol=1e-12) # hide
maximum(abs, matrix_at(rotated, sample_time) - direct)
```

## Drop the fast pair

The coupling amplitude $2$ and detuning $1$ are small compared with $2\omega=200$. Choose a zero cutoff to retain only static terms. This frequency selection is the approximation.

```@example example-rwa
parts = rwa(rotated; time=t, report=true)
kept = operator_matrix(parts.kept, DrivenTransition.level)
@assert kept == [0 1; 1 1] # hide
@assert isapprox(kept + matrix_at(parts.dropped, sample_time), direct; atol=1e-12) # hide
kept
```

The off-diagonal ones describe the surviving transition in both directions. The lower-right one is the detuning of $|1\rangle$. A large ratio between the fast frequency and the retained energy scales motivates dropping the pair, but the cutoff itself provides no error estimate.

**Try resonance.** Change the transition frequency from $101$ to $100$ while keeping the drive fixed. The detuning disappears and both transitions remain.

```@example example-rwa
resonant_frame = rotating_frame(lab(ω), ω * DrivenTransition.N; time=t)
resonant = operator_matrix(rwa(resonant_frame; time=t), DrivenTransition.level)
@assert resonant == [0 1; 1 0] # hide
resonant
```

For the sign of the frame connection, see [change Hamiltonian frames](../guide/frames.md). To inspect the fast pair, vary the cutoff or classify symbolic frequencies, see [the rotating frame guide](../guide/rotating.md).

To test a rotating-frame approximation against a multilevel calculation, try [a Gaussian X gate on a transmon](transmon-x-gate.md).
