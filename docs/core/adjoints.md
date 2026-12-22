# Understand inner products and adjoint domains

What sign appears when you move $i$ out of an inner product? And when can a map be reversed by taking its adjoint? Both answers depend on the pairing and, for an adjoint, on where it can be applied.

## Find the conjugated slot

Use the standard inner product on the complex scalar field. The first slot is conjugate-linear and the second is linear.

```@example core-adjoints
using SymbolicQuantumTheory

C = ComplexField()
pair = inner_product(C)
@assert pair(im, 2) == -2im && pair(2, im) == 2im # hide
pair(im, 2), pair(2, im)
```

The results differ by a sign. In the first slot, $\overline{i}\,2=-2i$. In the second, $2\,i=2i$. Completeness in the metric induced by an inner product is the additional condition for a Hilbert space.

## Reverse a bounded map

For a bounded map $\hat A:H\to K$ on Hilbert spaces, its adjoint has endpoints $K\to H$. With the selected pairings, it satisfies $\langle \hat A x,y\rangle_K=\langle x,\hat A^\dagger y\rangle_H$.

```@example core-adjoints
H = InnerProductSpace(VectorSpace(:H, C), :standard; complete=true)
K = InnerProductSpace(VectorSpace(:K, C), :standard; complete=true)
A = Map(:A, BoundedHom(H, K))
Aadj = adjoint(A)
@assert domain(Aadj) == K && codomain(Aadj) == H # hide
domain(Aadj), codomain(Aadj)
```

Here `complete=true` supplies the completeness needed for `satisfies(H, Hilbert())`. If you are recording that fact separately, `Complete(induced_metric(H))` specifies which metric is complete.

For two compatible bounded maps, the adjoint of their composition applies the individual adjoints in reverse order. Use `isbounded(A)` to check boundedness. A declaration such as `Bounded(2)` also supplies a numerical upper bound. For two successive maps with bounds 2 and 3, `bound` gives the product 6 as an upper bound on the composite.

### Why the arrow reverses

Fix $y$ in $K$. The expression $x\mapsto\langle y,\hat A x\rangle$ is a continuous linear functional on $H$. The adjoint finds the vector in $H$ representing that functional. You can see the three steps in `expand_adjoint(Aadj)`.

1. `riesz(K)` turns $y$ into the functional $z\mapsto\langle y,z\rangle$.
2. `precomposition(A)` puts $\hat A$ into its input slot.
3. `inverse_riesz(H)` recovers the representing vector $\hat A^\dagger y$. This step uses completeness for the chosen inner product.

The distinction between `algebraic_dual` and `continuous_dual` matters here. The first contains all linear functionals. The second requires boundedness in the selected norm. The norm and distance maps from that same pairing are available through `induced_norm` and `induced_metric`.

## Which products cancel?

An isometry preserves lengths, so applying its adjoint after it gives the identity. For the reverse trip, a vector outside its range need not come back unchanged. A unitary covers the whole target space. Predict which of the four products below will stay symbolic.

```@example core-adjoints
U = Map(:U, End(H); properties=(Unitary(),))
S = Map(:S, End(H); properties=(Isometry(),))

unitary_left = simplify_operator(adjoint(U) ∘ U)
unitary_right = simplify_operator(U ∘ adjoint(U))
isometry_left = simplify_operator(adjoint(S) ∘ S)
isometry_right = simplify_operator(S ∘ adjoint(S))

@assert unitary_left == unitary_right == isometry_left == identitymap(H) # hide
@assert isometry_right == S ∘ adjoint(S) # hide

(; unitary_left, unitary_right, isometry_left, isometry_right)
```

Only $\hat S\hat S^\dagger$ stays unevaluated. It projects onto the range of $\hat S$. A `Coisometry()` guarantees the reverse cancellation, and `Unitary()` guarantees both. An orthogonal projection combines `SelfAdjoint()` and `Idempotent()`. The [finite charge example](../examples/charge-cutoff.md) shows how inserting a projection changes a round trip.

## Check a restricted adjoint before applying it

A map given only on a dense domain can have an adjoint with its own proper domain. Here `dense_domain` supplies the property `DenseIn(H)` on the input space. A point of `K` has an additional membership requirement before the adjoint may act.

```@example core-adjoints
D = dense_domain(H, VectorSpace(:core, C))
restricted = Map(:R, Hom(D, K))
Radj = adjoint(restricted)
y = Point(K, :y)
pending = Radj(y)
@assert codomain(Radj) == H && domain(Radj) != K # hide
domain_conditions(pending)
```

**Predict what changes with evidence.** Supply `Assumption(y, Membership(domain(Radj)))` in a local `Relations` scope if you can prove it. The domain requirement is then discharged for that calculation. See [domain requirements](relations.md) for the same pattern on an ordinary map.
