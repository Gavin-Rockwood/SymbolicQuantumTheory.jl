# Choose a rotating frame and a frequency cutoff

A drive can produce oscillations at several frequencies. Choose a frame that brings the motion you care about close to zero frequency, then decide which of the remaining harmonics to keep. The frame change and the frequency cutoff are separate operations.

## Shift the frequencies exactly

Use `rotating_frame(H, F; time=t)` for $U(t)=e^{it\hat F}$ and $|\phi\rangle=U(t)|\psi\rangle$. The frame generator $\hat F$ is a time-independent Hermitian operator in angular-frequency units. The exact Hamiltonian is $U\hat H U^\dagger-\hbar\hat F$. The last term follows from the [time-dependent frame convention](frames.md). The default is `hbar=1`.

A harmonic has scalar time dependence $e^{-i\nu t}$. If $[\hat F,\hat T]=q\hat T$, conjugation of $\hat T$ supplies $e^{iqt}$. Multiplying the two factors changes $\nu$ to $\nu-q$. The connection $-\hbar\hat F$ goes into the static harmonic.

Use a two-level system with $\hat N|n\rangle=n|n\rangle$. Raising adds one to $n$, and lowering removes one. With $\hat F=\omega\hat N$, the two commutator eigenvalues are $+\omega$ and $-\omega$.

```@example guide-rotating
using SymbolicQuantumTheory
using Symbolics: @variables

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
H = 101 * DrivenTransition.N +
    2cos(ω * t) * (DrivenTransition.raise + DrivenTransition.lower)
rotated = rotating_frame(H, ω * DrivenTransition.N; time=t)
rotated
```

The lab-frame cosine has frequencies $\pm\omega$. Each ladder operator shifts one of these to zero and the other to $\pm2\omega$. The diagonal coefficient becomes $101-100=1$. This calculation uses a finite sum of harmonics and a known commutator eigenvalue for every operator term. A chirp such as `cos(t^2)` does not supply a finite harmonic expansion of this form. Missing commutator evidence also prevents the exact shift. Use `max_terms` to bound the harmonic expansion work.

## Decide what to retain

The rotating-wave approximation (RWA) keeps frequencies satisfying $|\nu|\leq\text{cutoff}$. The cutoff is in angular-frequency units and defaults to zero. Ask for both parts to check the result and see precisely what was discarded.

```@example guide-rotating
parts = rwa(rotated; time=t, cutoff=0, report=true)
@assert operator_matrix(parts.kept, DrivenTransition.level) == [0 1; 1 1] # hide
parts.kept
```

The retained expression contains the detuning and the constant coupling. Inspect the discarded terms to see the pair at $\pm200$.

```@example guide-rotating
parts.dropped
```

Adding the retained and discarded terms restores the exact rotating Hamiltonian. A cutoff of $200$ includes the pair because the comparison includes equality.

```@example guide-rotating
at_zero(A) = operator_matrix(numerical(substitute(A, t => 0)), DrivenTransition.level)
wide = rwa(rotated; time=t, cutoff=200)
@assert at_zero(parts.kept + parts.dropped) ≈ at_zero(rotated) ≈ [0 2; 2 1] # hide
@assert at_zero(wide) == at_zero(rotated) # hide
@assert at_zero(rwa(rotated; time=t, cutoff=200, report=true).dropped) == zeros(2, 2) # hide
at_zero(wide)
```

## Classify a symbolic frequency

An unresolved cutoff comparison raises an error. A local `Nonzero()` fact about a symbolic frequency is sufficient for a zero cutoff. With a wider cutoff, being nonzero does not establish that the frequency exceeds it. Use `fast_frequencies` to state a classification you already know. One listing covers both signs.

```@example guide-rotating
@variables w
symbolic_H = 101 * DrivenTransition.N +
    2cos(w * t) * (DrivenTransition.raise + DrivenTransition.lower)
symbolic_rotated = rotating_frame(symbolic_H, w * DrivenTransition.N; time=t)
facts = Relations(assumptions=(Assumption(w, Nonzero()),))
static_part = rwa(symbolic_rotated; time=t, relations=facts)
declared_fast = rwa(symbolic_rotated; time=t, fast_frequencies=(2w,))
@assert static_part == declared_fast # hide
static_part
```

A frequency classification determines what the approximation drops. Its accuracy depends on the physical scales and the time interval of interest. The [driven two-level example](../examples/rwa.md) shows how drive strength and detuning inform that choice.
