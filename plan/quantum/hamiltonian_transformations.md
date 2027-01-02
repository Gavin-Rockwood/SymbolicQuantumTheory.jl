# Hamiltonian transformations

Use the same change of frame for a Hamiltonian, a drive, and the
observable used to read out a device. The frame convention determines
both the sign of the generator and the sign of the time derivative.

The [commutator closure plan](commutator_closure.md) extends exact frame
changes to symbolic exponentials. It starts with a rotating qubit and
then handles finite operator families without a perturbation cutoff.

## Exact frames

Use $|\phi\rangle=U|\psi\rangle$ and $i\hbar\partial_t|\psi\rangle
=H|\psi\rangle$. The Hamiltonian in the new frame is

$$
\mathcal F_U(H)=UHU^\dagger-i\hbar U\,\partial_t(U^\dagger)
= UHU^\dagger+i\hbar\dot U U^\dagger.
$$

The equality follows from differentiating $UU^\dagger=I$. In the
first form the derivative acts only on $U^\dagger$. The
[algebraic SW plan](algebraic_schrieffer_wolff.md) uses this same
operation for a supplied frame and one solved for order by order.

The existing positional argument is $W=U^\dagger$, so
$|\phi\rangle=W^\dagger|\psi\rangle$.
For an observable $A$, `transform(A, W)` gives $W^\dagger A W$.
For a time-dependent frame, differentiate $|\psi\rangle=W|\phi\rangle$
in the Schrödinger equation to obtain

$$
H_{\rm frame}=W^\dagger H W-i\hbar W^\dagger\dot W.
$$

`frame_transform(H, W; derivative=dW, hbar=ħ)` takes the value of
$\dot W$ at the same time as $W$. Omitting `derivative` chooses a
static frame. A drive transformed separately is an ordinary operator.
Add the derivative term **once** to the total Hamiltonian.

For a sign check, take $W(t)=\exp(-i\omega t Z/2)$.
At $t=0$, the derivative term is $-\hbar\omega Z/2$. A bare
Hamiltonian $\hbar\omega_0 Z/2$ becomes $\hbar(\omega_0-\omega)Z/2$.
The [frame notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/hamiltonian_frames.ipynb) also
uses a nontrivial unitary at the evaluation time to test conjugation.

## Rotating frame and rotating-wave approximation

`rotating_frame(H, F; time=t, hbar=ħ)` uses $U=e^{itF}$, with a
time-independent self-adjoint angular-frequency operator $F$. If
$[F,T]=qT$, conjugation of a harmonic and the connection give

$$
U(e^{-i\nu t}T)U^\dagger=e^{-i(\nu-q)t}T,\qquad
-i\hbar U\partial_t(U^\dagger)=-\hbar F.
$$

Apply the shift to each harmonic and add the connection once. This
requires a known commutator for each operator word. The scalar
coefficients may contain finite sums and products of sinusoids or
complex phases with affine arguments.

For $[N,T]=T$, let $F=\omega_d N$ and
$H/\hbar=\omega_0 N+\Omega\cos(\omega_d t)(T+T^\dagger)$. The
[example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/rotating_frame_rwa.ipynb) computes

$$
H_{\rm rot}/\hbar=(\omega_0-\omega_d)N+
\frac{\Omega}{2}(T+T^\dagger)+
\frac{\Omega}{2}(e^{2i\omega_dt}T+e^{-2i\omega_dt}T^\dagger).
$$

`rwa(Hrot; time=t, cutoff=c, report=true)` separates `kept`
($|\nu|\le c$) and `dropped`. The default $c=0$ keeps the static
part. For symbolic frequencies, establish nonzero facts at zero
cutoff or explicitly identify a fast pair with
`fast_frequencies=(2ωd,)`. Unresolved comparisons raise an error.
In this example, small detuning and drive strength compared with
$2|\omega_d|$ motivate dropping the last pair. The frequency filter
alone supplies no accuracy guarantee.

## Generator convention

With $S^\dagger=-S$, choose $W=\exp(-S)$. This gives the convention
used in the [V1 static example](../../V1/examples/schrieffer_wolff.ipynb).

$$
W^\dagger A W=e^S A e^{-S}
=A+[S,A]+\tfrac12[S,[S,A]]+\cdots.
$$

`lie_transform(A, S; order=n)` keeps at most $n$ nested commutators.
It works directly on ordered expressions. A general generator defines a
similarity transformation. Anti-Hermiticity is what makes it unitary.
The commutator depth counts powers of a small parameter only when $S$
is first order and $A$ is independent of that parameter.

### Time-dependent generators

For $U=e^{S(t)}$, `transform(A; generator=S)` conjugates an observable.
The exact call `frame_transform(H; generator=S, time=t)` also
differentiates the scalar coefficients of $S$ at fixed operators.
With a proved $[S,\dot S]=0$, the result is

$$
e^S H e^{-S}+i\hbar\dot S.
$$

Alternatively, supply `derivative=dS` in place of `time=t`. The
generator and its derivative must both be anti-Hermitian. This formal
calculation makes no additional boundedness claim. If the commutator
cannot be proved zero, use the positional unitary and its derivative
or supply a parameter and order for the series below.

For $S=g S_1(t)+g^2 S_2(t)+\cdots$ the connection is

$$
i\hbar(\partial_t e^S)e^{-S}
= i\hbar\left(g\dot S_1
+g^2\left(\dot S_2+\tfrac12[S_1,\dot S_1]\right)\right)+O(g^3).
$$

The term $[S_1,\dot S_1]$ matters even when $S_2=0$. For example,
take $S_1=i(X+tZ)$ with the Pauli matrices. Then
$[S_1,\dot S_1]=2iY$. The connection contributes
$-\hbar gZ-\hbar g^2Y$ through degree two. Transforming a separate
observable uses only the conjugation series.

## Static Schrieffer–Wolff calculation

Write $H=H_0+\lambda V$ and $S=\lambda S_1+\lambda^2 S_2+\cdots$.
Choose blocks in an eigenbasis of $H_0$. Denote the part within blocks
by $D$ and the part connecting different blocks by $O$. Fix the
freedom to rotate within each block by setting $D(S_n)=0$.

At each order form the coefficient $R_n$ before adding $S_n$.
The contribution from $S_n$ is $[S_n,H_0]$. Cancel the coupling by
solving $[H_0,S_n]=O(R_n)$. For states in different blocks this gives

$$
(S_n)_{ij}=\frac{(R_n)_{ij}}{E_i-E_j}.
$$

The first two coefficients are

$$
R_1=V,\qquad
R_2=[S_1,V]+\tfrac12[S_1,[S_1,H_0]].
$$

The effective Hamiltonian through second order is
$H_0+\lambda D(R_1)+\lambda^2 D(R_2)$. It acts on the original space.
A choice of block for a later projection is a separate operation.
For a parameter-independent observable, keep both second-order terms

$$
A_{\rm eff}=A+\lambda[S_1,A]
+\lambda^2\left([S_2,A]+\tfrac12[S_1,[S_1,A]]\right).
$$

An observable can connect blocks even after the Hamiltonian is block
diagonal. Discarding those entries would change transition amplitudes.

### An independent check for two coupled modes

For the [exchange model](algebraic_schrieffer_wolff.md#first-calculation)
put $B=T+T^\dagger$, $C=N_x-N_y$ and $K=T-T^\dagger$.
The relations $[K,C]=-2B$ and $[K,B]=2C$ turn the transformation
into a rotation. The coefficient of $B$ after conjugation by
$e^{\theta K}$ is $g\cos(2\theta)-(\Delta/2)\sin(2\theta)$.
For nonzero real $\Delta$, choose the branch continuous at $g=0$.

$$
\begin{aligned}
\theta&=\tfrac12\arctan(2g/\Delta)
       =\frac{g}{\Delta}-\frac{4g^3}{3\Delta^3}+O(g^5),\\
H_{\mathrm{eff}}-H_0
&=\frac{\Delta}{2}\left(\sqrt{1+4g^2/\Delta^2}-1\right)C
 =\left(\frac{g^2}{\Delta}-\frac{g^4}{\Delta^3}\right)C+O(g^6).
\end{aligned}
$$

This fixes the sign of the energy shift for either ordering of the
mode energies. The total occupation commutes with the rotation, so
each fixed-occupation sector gives a separate finite check.

### Checks and limits

- For $H_0=\operatorname{diag}(0,\Delta)$ and $V=X$, the shifts are
  $-\lambda^2/\Delta$ and $+\lambda^2/\Delta$. The exact eigenvalues
  for $\Delta>0$ are $(\Delta\pm\sqrt{\Delta^2+4\lambda^2})/2$.
- A nonzero coupling between degenerate states belongs in a retained
  block. Check gaps at every solved order. An indirect coupling can
  first appear at second order.
- A nonzero gap makes division possible. The approximation also needs
  the coupling to be small compared with the relevant gaps. The first
  omitted order is bookkeeping and supplies no numerical error bound.
- Selecting a complete finite basis explicitly allows matrix elements
  to be computed from the bound algebra. A finite list of oscillator
  states cannot certify an identity on the full oscillator.

### Implementation

The [SW solver](../../src/quantum/formalisms/canonical/transformations/schrieffer_wolff.jl)
uses the [same series](../../src/quantum/formalisms/canonical/transformations/series.jl)
as a supplied generator. Each solve selects
[operator transitions](../../src/quantum/formalisms/canonical/transformations/transitions.jl)
or an [explicit finite basis](../../src/quantum/formalisms/canonical/transformations/finite_sw.jl).
Both support static orders one through four.

### Driven SW

With `time=t`, [driven SW](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/driven_sw.ipynb) uses the
same [harmonics](../../src/quantum/formalisms/canonical/transformations/harmonics.jl)
as the exact rotation. For $[H_0,T]=\Delta T$, the generator equation
$[H_0,S_n]-i\hbar\dot S_n=R_{n,\mathrm{off}}$ gives the divisor
$\Delta-\hbar\nu$ for $e^{-i\nu t}T$. The default split keeps exact
resonances. A declared charge that requires eliminating one causes an
error. The recurrence includes generated harmonics at every degree.
Use integer, rational or symbolic inputs for the exact residual checks.

### Selected oscillator levels

For a static single-mode Hamiltonian, pass
`occupation=(basis=mode.number, levels=(0, 2))`. The
[occupation solver](../../src/quantum/formalisms/canonical/transformations/occupation_sw.jl)
follows nonzero actions of $V$ up to the requested degree from each
starting level. The gap of $n\to m$ is $E_m-E_n$.
The [Kerr example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/dispersive_kerr.ipynb) uses
$E_n=\omega n+Kn(n-1)/2$ and $V=a+a^\dagger$. The coefficient of
$g^2$ in the energy of a nondegenerate level is

$$
E_n^{(2)}=\frac{n}{\omega+K(n-1)}-\frac{n+1}{\omega+Kn}.
$$

At $n=0$ omit the first term before division. At $n=2$ the second
term comes from level 3, even when the requested levels stop at 2.
The returned operators and replay use the finite set of visited
levels. Only the requested levels have all paths through the chosen
degree. An eliminated resonance anywhere in this finite calculation
requires an explicit retained block.
