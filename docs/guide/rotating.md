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

For a drive that repeats exactly, [Floquet–Magnus and micromotion](floquet.md)
shows how to keep the effect of fast terms on gates that end partway
through a cycle.

## Keep a smooth pulse in the interaction picture

Suppose we keep the same qubit and multiply its drive by a Gaussian.
The envelope changes continuously, so averaging over a fixed carrier
period would introduce an additional approximation. Instead, choose a
static part $D$ whose evolution we can evaluate exactly. Write
$H(t)=D+V(t)$ and follow the state with
$R(t)=\exp[iD(t-r)/\hbar]$. The time $r$ sets the origin of the frame.

The interaction Hamiltonian is

$$
H_I(t)=R(t)V(t)R^\dagger(t).
$$

For each fixed operator $B$ satisfying $[D,B]=\Delta B$, the frame
contributes a scalar phase $e^{i\Delta(t-r)/\hbar}$. For the raising
operator above, $D=100\hat N$ gives $\Delta=100$. Its Gaussian amplitude
and original carrier phase remain functions of the original time $t$.
A gap that cannot be established from the algebra needs an explicit
choice of transition operators or a different reference.

```@example guide-rotating
a, b = 0.37, 0.61
D = ω * DrivenTransition.N
gaussian = exp(-((t - 0.49) / 0.08)^2)
shaped = 101 * DrivenTransition.N +
    2 * gaussian * cos(ω * t) * (DrivenTransition.raise + DrivenTransition.lower)
H_I = interaction_picture(shaped, D; time=t, origin=a)
picture = interaction_picture(propagator(shaped, (a, b); time=t), D)
H_I
```

A gate that ends partway through a cycle still has a frame phase. If
the pulse starts at $a$ and ends at $b$, the lab gate is

$$
U_{\rm lab}(b,a)=R^\dagger(b)\,U_I(b,a)\,R(a).
$$

With the default origin $r=a$ the rightmost factor is the identity.
Changing $r$ moves phase between the two endpoint factors and the
interaction Hamiltonian. It should leave the final lab prediction
unchanged. For a pulse containing only the reference drift, the
interaction Hamiltonian vanishes and the endpoint factors alone give
the exact gate.

```@example guide-rotating
drift_pulse = propagator(D, (a, b); time=t)
drift_picture = interaction_picture(drift_pulse, D; origin=0)
n = [0 0; 0 1]
plan = SymbolicQuantumTheory.compile(magnus(drift_picture; order=0), DrivenTransition, Dict(DrivenTransition.N => n))
@assert plan() ≈ exp(-im * (b - a) * ω * n)
```

Use `magnus(picture; order=4)` or `dyson(picture; order=4)` to recover
the lab gate at the chosen expansion order. The order counts powers of
the remaining interaction. With `generator=true`, Magnus returns the
interaction-picture generator alone. Exponentiating it
gives $U_I$, which still needs the two endpoint factors.

### How the fourth-order calculation works

At time $t$, each lower-order Magnus term contains all the history from
$a$ to $t$. The recurrence builds the next term by commuting these
earlier terms with $-iH_I(t)/\hbar$. For example, one part of the
third-order derivative uses the first-order term twice. When several
terms need the same accumulated integral, the scalar solver advances it
once and uses its value in each product.

For a single pulse with fixed operator words and scalar envelopes,
`algorithm=:auto` switches to the recurrence at fourth order.
Use `algorithm=:recurrence` to request this construction or
`algorithm=:ordered` to inspect the time-ordered integrals directly.
Both describe the same series through the requested order. Only the
ordered construction explicitly visits permutations of the integration
times. Control symbolic work with `max_terms`. See
[compiling a smooth pulse](representations.md#Reuse-a-smooth-pulse-across-amplitudes)
for numerical integration and reuse across amplitudes.
