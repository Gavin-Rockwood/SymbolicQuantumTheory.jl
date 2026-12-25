# Home renders separately from the tutorial. The Usage Guide directory
# follows Start on the same page.
const HOME_PAGE = "index.md"
const START_PAGE = "guide/index.md"
const GUIDE_DIRECTORY = "#Usage-Guide"

# The inventory feeds Documenter and the VitePress header and sidebars.
const SECTIONS = [
    (; title="Home", landing=HOME_PAGE, groups=[]),
    (; title="Usage Guide", landing=START_PAGE, groups=[
        "Declare a system" => [
            "Expressions and algebras" => "guide/quantum.md",
            "Bases and eigenfamilies" => "guide/states.md",
            "Combine systems" => "guide/systems.md",
            "Boson and fermion modes" => "guide/many-body.md",
        ],
        "Calculate with states" => [
            "Measurements" => "guide/measurements.md",
            "Matrices and changes of basis" => "guide/representations.md",
            "Sums and free indices" => "guide/sums.md",
            "Density operators" => "guide/density.md",
        ],
        "Transform expressions" => [
            "Rewrite and order operators" => "guide/rewriting.md",
            "Operator functions and Taylor series" => "guide/operator-functions.md",
            "Reusable procedures and YAML" => "guide/procedures.md",
        ],
        "Hamiltonian transformations" => [
            "Change Hamiltonian frames" => "guide/frames.md",
            "Rotating frames and frequency cutoffs" => "guide/rotating.md",
            "The Fer expansion" => "guide/fer.md",
            "Commutator-free propagation" => "guide/commutator-free.md",
            "Floquet–Magnus and micromotion" => "guide/floquet.md",
            "The van Vleck expansion" => "guide/van-vleck.md",
            "Schrieffer–Wolff transformations" => "guide/effective.md",
        ],
    ]),
    (; title="Core", landing="core/index.md", groups=[
        "Spaces and maps" => [
            "Spaces and properties" => "core/spaces.md",
            "Evaluate and compose maps" => "core/maps.md",
            "Relations and domains" => "core/relations.md",
            "Products and pullbacks" => "core/products.md",
        ],
        "Linear structure" => [
            "Linear maps" => "core/linear.md",
            "Algebras and actions" => "core/algebras.md",
            "Inner products and adjoints" => "core/adjoints.md",
            "Tensor products" => "core/tensors.md",
            "Traces and partial traces" => "core/traces.md",
            "Diagrams" => "core/diagrams.md",
        ],
    ]),
    (; title="Examples", landing="examples/index.md", groups=[
        "Spin and measurement" => [
            "A qubit measurement" => "examples/qubit.md",
            "Angular momentum" => "examples/angular-momentum.md",
        ],
        "Oscillators and circuits" => [
            "The harmonic oscillator" => "examples/oscillator.md",
            "A finite charge cutoff" => "examples/charge-cutoff.md",
            "Displacement and coherent states" => "examples/displacement.md",
            "The quartic transmon approximation" => "examples/transmon-expansion.md",
        ],
        "Composite systems" => [
            "Two transmons" => "examples/two-transmons.md",
            "Bell correlations" => "examples/bell.md",
        ],
        "Many-body systems and exchange" => [
            "Local spin commutators" => "examples/indexed-spins.md",
            "Bosons hopping along a lattice" => "examples/lattice-hopping.md",
            "Occupation sectors and cutoffs" => "examples/occupation-sectors.md",
            "Anyon exchange on a chain" => "examples/anyon-exchange.md",
            "Simplifying braid words" => "examples/braid-words.md",
            "Fibonacci braids" => "examples/fibonacci-braids.md",
        ],
        "Dynamics and effective Hamiltonians" => [
            "A driven qubit in a rotating frame" => "examples/rwa.md",
            "A Gaussian X gate on a transmon" => "examples/transmon-x-gate.md",
            "Dispersive shifts in a qubit pair" => "examples/dispersive.md",
            "Retain or eliminate exchange" => "examples/exchange.md",
            "A driven effective Hamiltonian" => "examples/driven.md",
            "Virtual transitions and Kerr shifts" => "examples/kerr.md",
            "Switch off exchange with a tunable coupler" => "examples/coupler.md",
        ],
    ]),
]

const ARCHIVE_PAGE = "V1 archive" => "history.md"

const ALIASES = (
    "guide/core" => "core/",
    "guide/diagrams" => "core/diagrams",
    "notebooks" => "examples/",
)

# Previous raw downloads stay available under reference/ without being
# linked from or used as content for the current guide.
const LEGACY_DOWNLOADS = (
    "examples/algebra_simplification.ipynb",
    "examples/angular_momentum.ipynb",
    "examples/basis_change.ipynb",
    "examples/bounded_maps_and_adjoints.ipynb",
    "examples/charge_cutoff.ipynb",
    "examples/diagram_structure.ipynb",
    "examples/generate_map.ipynb",
    "examples/inner_products.ipynb",
    "examples/joint_measurement.ipynb",
    "examples/local_relations.ipynb",
    "examples/map_diagrams.ipynb",
    "examples/operator_matrices.ipynb",
    "examples/pullbacks.ipynb",
    "examples/restricted_adjoints.ipynb",
    "examples/structure_graphs.ipynb",
    "examples/structure_selection.ipynb",
    "examples/symbolic_measurements.ipynb",
    "examples/symbolic_rules.ipynb",
    "examples/tensor_actions.ipynb",
    "plan/quantum/roadmap.md",
)
