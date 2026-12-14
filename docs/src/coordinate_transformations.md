# Coordinate transformations and oscillator representations

Use `rewrite(expr; transformation=change)` for an explicit, directed change.
Use `rewrite(expr; basis=:quadrature)` for ordinary algebra-declared generator
substitution. Both visit original nodes once and rebuild through constructors.
They do not revisit generated images or run a separate simplification pass.
Supply exactly one selector. `space` is available with `basis` only.

## Generator rewrites and separate families

```julia
using SymbolicQuantumTheory

H = HilbertSpace(:oscillator; algebra=oscillator_algebra())
o = operators(H)
change = GeneratorRewrite(H, (o.a => (o.x + im*o.p)/sqrt(2),))
rewrite(o.a + o.adag; transformation=change)
```

A `GeneratorRewrite` makes only the replacements supplied. Its images have
the same signature as the input generators. Composition of two explicit
changes requires matching intermediate endpoints and has the same semantics
as applying the two stages in order. A forward generator substitution does
not imply an inverse or a Hilbert-space basis change.

`oscillator_algebra()` provides oscillator number and coherent families,
ladder operators and dimensionless quadratures. `boson_algebra()` remains the
labeled-mode ladder algebra. For a formal position and momentum line without
oscillator structure, use
`ContinuousSpace(:line; algebra=configuration_algebra(hbar=1))`. Its momenta
and labels are defined in the supplied canonical convention. For differential
actions in multiple dimensions, start with `differential_operators` on the
coordinate variables, as below. A list of axes does not imply a tensor
factorization or independent oscillator modes.

`canonical_algebra()` and the default `ContinuousSpace` still provide the old
combined dimensionless convention. `position_state`, `momentum_state`,
`fock_state`, and `coherent_state` keep their existing behavior on that
compatibility path.

## Generate differential-operator substitutions from coordinate rules

```julia
using Symbolics: @variables
@variables x y u v τ

rules = (x => u^2, y => v + τ)
transform_coordinates = CoordinateRewrite(rules; coordinates=(u, v), parameters=(τ,))
Dx, Dy = differential_operators((x, y))
X = multiplication_operator((x, y), x)
transformed = rewrite(Dx*X + Dy^2; transformation=transform_coordinates)

ψ_in_new_coordinates = rewrite(x+y; transformation=transform_coordinates)
apply_map(transformed, ψ_in_new_coordinates)
```

The left sides of the rules identify the old coordinates. The right sides
express them in the new coordinates. The rules generate both ordinary
scalar substitution and partial-derivative substitution through the
inverse Jacobian. In the example the new form of `Dx` uses the coefficient
`1/(2u)` multiplying the `u` derivative. That requires $u\ne0$, recorded
as a condition on the new operator. A known singular Jacobian is rejected.

`differential_operators` returns derivatives in the order requested.
Reordering a rule list or coordinate tuple does not change which symbol a
derivative differentiates. A `multiplication_operator` multiplies the
function it acts on and stays in order in a product. For example `Dx*X`
acts by differentiating the product, unlike `X*Dx`. Use a scalar factor
outside the operator only when it is independent of the differentiation
coordinates.

No representation, metric, measure, or adjoint is needed or inferred. An
inverse coordinate formula is not needed for the forward rewrite either.
If you want to call `inv`, supply inverse assignments explicitly. When
their identities depend on a branch, supply a named `ChartWitness`. The
formulas have to be nonsingular where you apply the result. This operation
does not construct a global chart or decide an integration domain.

Supply `coordinates` and any independent `parameters` if the right sides
do not identify the new coordinates unambiguously. If you omit the tuple,
it is inferred only when the distinct non-parameter symbols match the
dimension. Declared parameters are held fixed by these partial derivatives.
The workflow does not transform time derivatives. Use an explicit
coordinate order for matrix calculations.
The Jacobian rows follow the left sides in rule order unless you supply
`original_coordinates`. The columns follow the new coordinate tuple.

Call `metric_pullback(change, metric)` or `density_pullback(change, density)`
only when you want to transform those supplied quantities. The coordinate
rewrite by itself inserts no density or square-root weight. For a complete
Cartesian–spherical example including the volume factor for integration,
see the [hydrogen notebook](../../examples/hydrogen_coordinates.ipynb).

## Existing measured-section API

The measured-section API serves a separate use case where the existing
objects carry an explicit pairing, patch, and density, including
flat-measure changes and formal chart integrals. It is not required for
the coordinate assignment workflow above.

```julia
using SymbolicQuantumTheory, LinearAlgebra
using Symbolics: @variables

@variables x y z r θ φ
base = ContinuousBase(:relative_position; dimension=3)
model = configuration_model(base)
cartesian = SmoothChart(base, :cartesian, (x, y, z);
    domain=ChartDomain(:off_azimuth_cut, p -> !iszero(p[2]) || p[1] > 0))
spherical = SmoothChart(base, :spherical, (r, θ, φ);
    domain=ChartDomain(:open_angles,
        p -> p[1] > 0 && 0 < p[2] < oftype(float(p[2]), π) &&
             abs(p[3]) < oftype(float(p[3]), π)))

coordinate_rules = (
    x => r*sin(θ)*cos(φ),
    y => r*sin(θ)*sin(φ),
    z => r*cos(θ),
)
inverse_rules = (
    r => sqrt(x^2 + y^2 + z^2),
    θ => atan(sqrt(x^2 + y^2), z),
    φ => atan(y, x),
)
F = SmoothTransition(spherical, cartesian, coordinate_rules;
    inverse=inverse_rules,
    witness=ChartWitness(:open_azimuth; orientation=1, determinant=r^2*sin(θ)))

g = Matrix{Int}(I, 3, 3)
cart = chart_sections(model, codomain(F); metric=g, density=1)
sph = chart_sections(model, domain(F);
    metric=metric_pullback(F, g), density=density_pullback(F),
    metric_positive=true, positive=true)
change = ChartRewrite(cart, sph, F) # Cartesian expressions → spherical
ψ = section(cart, (x + im*y)*exp(-(x^2+y^2+z^2)))
ψs = rewrite(ψ; transformation=change)
point_value(ψs, (1.0, π/3, 0.5))
```

Both chart carriers refer to the same physical base and section model.
`SmoothChart` declares a patch and coordinate variables. `SmoothTransition`
takes formulas in both directions. In the forward rules, the key is a
target coordinate and its expression uses source coordinates. In the
inverse the roles are reversed. Assignments can be in any order and must
cover each coordinate exactly once. Positional expressions in the declared
chart order are supported too, but do not mix forms within a list.
Coordinate dimensions, inverse identities and Jacobians are checked where
supported. Unresolved overlap/branch claims require a `ChartWitness` and
remain conditions even if sample points pass the domain predicates. In the
example the polar axis, origin and azimuth cut are excluded. This is not a
global chart on the punctured space. Polynomial `AffineChart` and
`CoordinateMap` are unchanged.

`chart_sections` validates concrete positive-definite metrics and positive
densities. Its positivity flags explicitly declare corresponding conditions
for symbolic components. A `ChartRewrite` checks the target metric against
the pullback, or can carry a named `metric_witness` if the check is
unresolved. A detected contradiction is still an error. Use
`geometry_conditions` to inspect these declarations and the chart conditions.
They are not analytic certificates.
Section carriers also declare a local test domain, either `:smooth_local`
or `:compact_support_inside_patch`. A chart change requires matching
declarations. The user supplies representatives in that domain. For example,
the compact-support declaration does not check the support of an expression.

### Select the action by what you rewrite

- A scalar coefficient $f$ is pulled back to $f\circ F$, with no
  wavefunction factor. Independent parameters such as time are unchanged.
  A free symbol that would be confused with a target coordinate is rejected.
- A local section $U\psi$ uses pullback with the square root of the ratio
  of the pulled-back source density to the target density. With Cartesian
  unit density and weight $r^2\sin\theta$ on the target, this is simply
  $\psi\circ F$. For a target constructed with the same metric but
  `density=1, measure_mode=:flat`, the factor is
  $\sqrt{r^2\sin\theta}$.
- A supported differential operator is re-expressed as $UAU^{-1}$.
  Local multiplication, coordinate differentiation, ordered composition,
  sums, and nonnegative integer powers are supported. Use
  `multiplication_operator` for coordinate-dependent coefficients so a
  derivative acting after one applies the product rule. A central scale is
  coordinate-independent. `apply_map(A, ψ)` evaluates the expression on
  smooth local representatives. Opaque maps, generic adjoints and operator
  inverses do not acquire a local action automatically.
- A `chart_integral(cart, f)` is a formal integral of a scalar over the
  declared Cartesian patch and measure. Rewriting transports the bound
  variables, patch, body and density together, with fresh variables and one
  absolute Jacobian. It does not apply a wavefunction weight to the
  integrand. `chart_integral_parts` exposes the result for inspection.
  The chart action does not convert generic `bound_integral` or integrate
  arbitrary subsets. A multipatch or lower-dimensional integration domain
  needs its own measure and transformation contract.

For example, obtain a Laplace–Beltrami operator from a chart with the
positive volume density of its metric. An arbitrary weighting is not the
Riemannian volume, and the flat-measure transformed operator is obtained by
transporting the weighted one rather than reusing its differential formula.

```julia
Δx = laplace_beltrami(cart)
Δs_via_transport = rewrite(Δx; transformation=change)
apply_map(Δs_via_transport, ψs)
moment_integral = chart_integral(cart, x^2)
chart_integral_parts(rewrite(moment_integral; transformation=change))
```

Use `inv(change)` for the inverse chart representation change and
`compose(second, first)` for matching carriers. A geometric pullback is
contravariant, not a Hilbert adjoint. The section norm-density identity is
local to the declared overlap. It does not construct a global atlas, prove
Hilbert completion, or define self-adjoint domains of unbounded operators.

## Explicit one-mode oscillator bridge

The oscillator and configuration representations do not identify by default.
To represent a chosen oscillator mode on one flat Cartesian chart with
identity metric, supply a named unit convention and concrete positive
values for mass, angular frequency and reduced Planck constant.

```julia
using Symbolics: @variables
@variables x₁
line = SmoothChart(ContinuousBase(:physical_line; dimension=1, domain=:real),
    :cartesian, (x₁,))
physical = chart_sections(configuration_model(line.base), line;
    metric=reshape([1],1,1), density=1)
bridge = OscillatorBridge(H, physical; mass=1, frequency=2, hbar=1, units=:consistent)
a_on_line = rewrite(o.a; transformation=bridge)
apply_map(a_on_line, section(physical, exp(-x₁^2)))
```

The bridge uses
$a=\sqrt{m\omega/(2\hbar)}\,x+i\,p/\sqrt{2m\hbar\omega}$, with the
opposite sign for $a^\dagger$. It does not infer a mode, convert numerical
units, or identify Hilbert spaces or states. The inverse bridge acts only on
the supported operator vocabulary generated by coordinate multiplication and
the coordinate derivative. General weighted or curvilinear momentum
operators are not assumed to be $-i\hbar\partial_j$.

The [hydrogen example](../../examples/hydrogen_coordinates.ipynb) transports a
specified spinless Coulomb Hamiltonian and checks the kinetic action,
orbital spherical harmonics, and the change from $R(r)$ with measure
$r^2dr$ to $u(r)=rR(r)$ with measure $dr$. Physical radial boundary
conditions and spectral or self-adjointness proofs remain separate. No
classical-to-quantum construction is performed here.
