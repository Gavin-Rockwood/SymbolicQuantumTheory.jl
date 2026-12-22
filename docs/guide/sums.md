# Free indices and resolutions of identity

A sum over an orthonormal basis can insert the identity between two operators. The label range determines whether the sum is a finite identity, a finite projection, or an infinite formal expression.

## Sum over a finite basis

The sum of the two outer products $|0\rangle\langle0|$ and $|1\rangle\langle1|$ is the identity on a two-state system. Use `sum(body, index, labels)` to write that sum with a symbolic index. Use `expand` to enumerate the finite range, or `resolution` to obtain the basis resolution directly.

```@example guide-sums
using SymbolicQuantumTheory
using Symbolics: @variables

@algebra Qubit HilbertSpace(:qubit; dimension=2) begin
    @basis z(n ∈ 0:1) begin end
end

@variables i j
dyads = sum(Qubit.z(i) * Qubit.z(i)', i, 0:1)
resolved = resolution(Qubit.z; trace=true)
@assert resolved.kind === :identity # hide
@assert expand(dyads) == resolved.expression # hide
expand(dyads)
```

The index `i` is bound by the sum and can be renamed without changing its meaning. In the next sum, `j` is free. The sum of overlaps equals one when `j` belongs to `0:1`. Supply that membership as a scoped fact.

```@example guide-sums
overlaps = sum(Qubit.z(i)' * Qubit.z(j), i, 0:1)
facts = Relations(assumptions=(Assumption(j, IndexMembership(0:1)),))
@assert isequal(only(free_indices(overlaps)), j) # hide
answer = simplify(overlaps, facts)
@assert answer == 1 # hide
answer
```

## Contract and rename an index

In the declared basis the overlap $\langle i|j\rangle$ is $\delta_{ij}$, which is one for matching labels and zero otherwise. The finite sum $\sum_{i=0}^1\delta_{ij}$ is one if $j$ lies in that range. Without membership evidence, the sum still depends on the free label.

```@example guide-sums
selection = sum(delta(i, j), i, 0:1)
renamed = rename_index(selection, :i => :k)
unresolved = simplify(renamed)
resolved_selection = simplify(renamed, facts)
@assert isequal(only(free_indices(renamed)), j) # hide
@assert unresolved != 1 && resolved_selection == 1 # hide
unresolved, resolved_selection
```

Renaming changes the dummy index and leaves the free label `j` unchanged. Try replacing `j` with two before simplifying. Every delta is then zero because two is outside the range.

## Select part of an infinite basis

An integer charge basis has infinitely many labels. Its resolution stays formal. Selecting three labels gives a projector onto exactly those basis states. Predict what it does to charge two, which is outside that selection.

```@example guide-sums
@algebra Charge begin
    @basis charge(n ∈ ℤ) begin end
end

formal = resolution(Charge.charge; trace=true)
cutoff = resolution(Charge.charge; labels=-1:1, trace=true)
@assert formal.kind === :formal # hide
@assert expand(formal.expression) === formal.expression # hide
@assert cutoff.kind === :projector # hide

outside = simplify(Charge.charge(2)' * cutoff.expression * Charge.charge(2))
@assert outside == 0 # hide
outside
```

Changing the label in the final overlap to one gives one. The complete formal sum represents all charges and the finite sum keeps only the chosen range. Related examples show [finite operator matrices](representations.md) and [what an intermediate cutoff changes](../examples/charge-cutoff.md).

For sums that infer their domains from indexed mode operators, see [Bind the site indices](many-body.md#Bind-the-site-indices).
