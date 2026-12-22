# Can a tunable coupler switch off exchange?

An excitation in one qubit can reach the other through a direct capacitive link or by virtually exciting a third transmon. Varying the coupler frequency with magnetic flux adjusts the virtual contribution. The signed exchange $J$ measures the net amplitude. At its zero, the paths cancel.

## Add the two virtual paths

Take identical qubits with transition frequency $f_q$ and a coupler with frequency $f_c$. Express energies divided by Planck’s constant in GHz. In the two-level approximation write the charge operator as $\hat N=i n_{01}(\hat a^\dagger-\hat a)$, with $n_{01}=|\langle 0|\hat N|1\rangle|$. The capacitive coefficients $k_{qq}$ and $k_{qc}$ give $g_{qq}=k_{qq}n_{q,01}^2$ and $g_{qc}=k_{qc}n_{q,01}n_{c,01}$.

Use the excitation labels $|q_1q_2c\rangle$. The direct link couples $|100\rangle$ to $|010\rangle$ with amplitude $g_{qq}$. The coupler connects the same states by two routes.

| Virtual state | First step from $\lvert100\rangle$ | Amplitudes on the two links | Initial energy minus virtual energy |
| --- | --- | --- | --- |
| $\lvert001\rangle$ | Transfer the excitation to the coupler | $g_{qc},g_{qc}$ | $f_q-f_c$ |
| $\lvert111\rangle$ | Create excitations in qubit 2 and the coupler | $-g_{qc},-g_{qc}$ | $-(f_q+f_c)$ |

In the second route, qubit 1 and the coupler then lose an excitation together. The amplitudes multiply to $g_{qc}^2$ in both routes. Since the qubit states are degenerate, the second-order Schrieffer–Wolff (SW) element is the sum of these products divided by their energy denominators. Adding the direct link gives

$$
J_{\mathrm{SW}}=g_{qq}
  +g_{qc}^2\left(\frac{1}{f_q-f_c}-\frac{1}{f_q+f_c}\right).
$$

When $f_c>f_q$, both virtual paths oppose the direct link. A [rotating-wave approximation](rwa.md) (RWA) keeps the transfer through $|001\rangle$ and drops the pair creation and annihilation through $|111\rangle$.

## Verify the four-state block

Use the [finite block SW solver](../guide/effective.md) in the order $|100\rangle,|010\rangle,|001\rangle,|111\rangle$. Label the states from 0 through 3. Put the first two states in the same block so their exchange is retained, and place the virtual states outside that block. With $f_q=5$ and $f_c=7$ GHz, the mediated coefficient per unit of $g_{qc}^2$ is exactly $-7/12$ in inverse GHz. Add the direct link separately.

```@example example-coupler
using SymbolicQuantumTheory

@algebra OddExchangeSector begin
    @operator Label :hermitian
    @basis odd(n ∈ 0:3) begin
        @eigen Label => n
    end
end

dyad(i, j) = OddExchangeSector.odd(i) * OddExchangeSector.odd(j)'
hop(i, j) = dyad(i, j) + dyad(j, i)
fq, fc = 5//1, 7//1
energies = (fq, fq, fc, 2fq + fc)
H0 = sum(e * dyad(i, i) for (i, e) in zip(0:3, energies))
V = hop(0, 2) + hop(1, 2) - hop(0, 3) - hop(1, 3)
sw = schrieffer_wolff(H0, V; basis=OddExchangeSector.odd, blocks=(1, 1, 2, 2))
mediated = simplify(OddExchangeSector.odd(1)' * sw.hamiltonian_coefficients[3] *
                    OddExchangeSector.odd(0))
@assert mediated == inv(fq - fc) - inv(fq + fc) == -7//12 # hide
mediated
```

## Find the flux where exchange vanishes

The [quartic approximation](transmon-expansion.md) estimates the transition frequency from the cosine potential. Here, for each isolated transmon, diagonalize the charge Hamiltonian $4E_C\hat N^2-E_J\cos\hat\varphi$ at zero offset charge. Use $(E_C,E_J)=(0.25,14)$ GHz for each qubit. For the coupler use $E_C=0.30$ GHz and

$$
E_J(f)=32\sqrt{\cos^2(\pi f)+0.20^2\sin^2(\pi f)}\ \mathrm{GHz},
\qquad f=\Phi/\Phi_0.
$$

This is the magnitude of the combined hopping amplitude from the two junctions. At fixed flux a rephasing of the charge basis removes its phase while leaving $\hat N$ unchanged. The three-mode Hamiltonian adds $k_{qq}\hat N_1\hat N_2+k_{qc}(\hat N_1+\hat N_2)\hat N_c$, with $k_{qq}=0.0048$ and $k_{qc}=0.075$ GHz.

For **dressed SW** and **dressed RWA**, take $f_q$, $f_c$ and $n_{01}$ from the isolated transmon eigensystems. For the **multilevel reference**, keep four local energy levels per transmon and diagonalize the coupled Hamiltonian in the even and odd qubit-swap sectors separately. Identify one eigenstate per sector by its greatest squared overlap with $(|100\rangle\pm|010\rangle)/\sqrt 2$. Half the even-minus-odd frequency splitting is the signed $J$. The separate sectors preserve the branch labels through the crossing.

![Signed exchange versus normalized flux for the multilevel reference, dressed SW and dressed RWA. The first two curves cross near 0.26 flux quanta, and RWA crosses near 0.29.](assets/coupler-exchange.svg)

The multilevel and dressed SW curves nearly coincide and cross zero near $0.26\,\Phi_0$. The dressed RWA curve crosses near $0.29\,\Phi_0$.

The sweep uses charge labels $-14$ to $14$, and flux steps of $0.005\,\Phi_0$ between zero and $0.34\,\Phi_0$. Raising the charge cutoff to $18$ changes multilevel exchange by less than $0.001$ kHz. Keeping five energy levels per transmon changes it by at most $0.061$ kHz on the grid. The selected states have squared overlaps of at least $0.980$, and $|g_{qc}/(f_q-f_c)|$ stays below $0.102$.

| Model | Zero of $J$ by interpolation ($\Phi/\Phi_0$) | Multilevel $J$ evaluated at that flux (kHz) |
| --- | ---: | ---: |
| Multilevel | 0.25982 | +0.1 |
| Dressed SW | 0.25909 | +14.7 |
| Dressed RWA | 0.29047 | −811.9 |

The multilevel sign change falls between $0.255$ and $0.260\,\Phi_0$. Interpolation accounts for the small residual at its own predicted zero. Omitting the counter-rotating path shifts the result by about $0.031\,\Phi_0$, enough to leave about $-0.81$ MHz of exchange in the multilevel model. Measuring static $ZZ$ also requires the two-excitation energy.

To rerun the sweep, verify the cutoffs and regenerate the SVG, run

```sh
julia docs/examples/assets/coupler_figure.jl
```

from the repository root.

## Further reading

For the two virtual paths, see Appendix B of [Yan et al., *Tunable Coupling Scheme for Implementing High-Fidelity Two-Qubit Gates*](https://doi.org/10.1103/PhysRevApplied.10.054062). The flux-dependent Josephson energy and the change of phase convention are discussed in Section II E of [Koch et al., *Charge-insensitive qubit design derived from the Cooper pair box*](https://arxiv.org/pdf/cond-mat/0703002).
