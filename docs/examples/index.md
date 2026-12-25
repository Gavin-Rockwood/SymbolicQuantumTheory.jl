# Examples

Pick a question and follow the calculation from the first state to the result. Each article stands on its own. Once you have [installed the package](../guide/index.md#install), you can run its Julia blocks in order in a fresh session.

## Spin and measurement

- [How likely is a qubit measurement outcome?](qubit.md) Start with two exact amplitudes and see why the probability is the square of one of them.
- [Where do angular momentum ladders stop?](angular-momentum.md) Use one rule for every allowed spin and see what happens at the edge of a multiplet.

## Oscillators and circuits

- [What happens when a ladder operator reaches the vacuum?](oscillator.md) Compare two ways of raising and lowering an oscillator and read off their commutator.
- [Why does a finite charge cutoff break a unitary shift?](charge-cutoff.md) Follow a single charge past the edge of a matrix, then test a finite transmon calculation.
- [How does displacement change a coherent state?](displacement.md) Apply a displacement to the vacuum and check the phase from composing two displacements.
- [How does a cosine become a quartic oscillator?](transmon-expansion.md) Expand a transmon Hamiltonian and compute the first correction to its transition frequency.

## Composite systems

- [How does a local operator act on two transmons?](two-transmons.md) Build two devices from one declaration and move a unit of charge between them.
- [How can two locally random measurements agree?](bell.md) Compute a correlation, flip one qubit, and trace out its partner.

## Many-body systems and exchange

- [When do two spin components commute?](indexed-spins.md) Declare one rule for an entire family of sites and see how the answer changes when you learn that two indices coincide.
- [How do bosons hop along a lattice?](lattice-hopping.md) Follow one of four bosons to a neighboring site and see what changes when the chain closes into a ring.
- [When should you project onto a particle sector?](occupation-sectors.md) Follow a hop through an intermediate state, then see what goes wrong if you drop that state too early.
- [Which way does the exchange phase turn?](anyon-exchange.md) Build a pair of anyon operators from boson modes and compare the two orders of exchange.
- [How do braid words simplify?](braid-words.md) Cancel inverse crossings, exchange disjoint pairs and check the three-crossing relation with small matrices.
- [Why does the order of two braids matter?](fibonacci-braids.md) Build the two possible fusion states of three Fibonacci anyons and see how exchanging a different pair mixes them.

## Dynamics and effective Hamiltonians

- [Which terms survive a rotating-wave approximation?](rwa.md) Follow a driven qubit into a rotating frame and see which terms a frequency cutoff keeps.
- [How many levels do you need for a transmon X gate?](transmon-x-gate.md) Start with 101 charge states and compare energy truncation, cosine expansions, Duffing models and Floquet–Magnus orders on one Gaussian pulse. Then compare the speed and accuracy of nine workflows across 100 amplitudes.
- [How does virtual exchange shift two qubit frequencies?](dispersive.md) Compare a perturbative block calculation with a direct matrix transformation.
- [Which exchange terms should the transformation keep?](exchange.md) Use a conserved occupation to retain exchange while eliminating pair creation and annihilation.
- [How does a drive change the effective Hamiltonian?](driven.md) Reconstruct a lab gate from an effective Hamiltonian and see which transitions survive at resonance.
- [Where does the Kerr shift come from?](kerr.md) Track virtual transitions through number states outside the requested levels.
- [Can a tunable coupler switch off exchange?](coupler.md) Compare paths through a virtual coupler excitation against a multilevel flux sweep.

For a tour of the operations used here, start with the [Usage Guide](../guide/index.md#Usage-Guide). To see how the package represents spaces and maps, visit [Core](../core/index.md).
