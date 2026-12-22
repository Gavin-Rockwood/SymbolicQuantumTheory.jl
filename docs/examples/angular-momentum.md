# Where do angular momentum ladders stop?

A spin-½ system has two possible projections along the $z$ axis. A spin-3/2 system has four. We can describe both with the same pair of labels and the same raising rule.

## Let the first label determine the range of the second

In the ket $|j,m\rangle$, the first label fixes the total angular momentum. The second gives the projection in units of $\hbar$. For a chosen $j$, the allowed values of $m$ run from $-j$ to $j$ in steps of one.

The raising operator keeps $j$ fixed. The coefficient tells us the size of the step.

$$
\hat J_+|j,m\rangle =
\hbar\sqrt{(j-m)(j+m+1)}\,|j,m+1\rangle.
$$

Read the `@basis` line below from left to right. `HalfIntegers(0)` allows $0,1/2,1,3/2,\ldots$. The range `-j:1:j` uses that first choice. The `@eigen` lines describe measurements that leave the ket in the same direction. The `@action` lines describe the two steps along the ladder.

```@example angular
using SymbolicQuantumTheory

using Symbolics: @variables

@variables ℏ

@algebra AngularMomentum begin
    @operator J² Jz J₊ J₋
    @commutators begin
        [Jz, J₊] => ℏ * J₊
        [Jz, J₋] => -ℏ * J₋
        [J₊, J₋] => 2ℏ * Jz
    end
    @basis jm(j ∈ HalfIntegers(0), m ∈ -j:1:j) begin
        @eigen J² => ℏ^2 * j * (j + 1)
        @eigen Jz => ℏ * m
        @action J₊ => ℏ * sqrt((j - m) * (j + m + 1)) * jm(j, m + 1)
        @action J₋ => ℏ * sqrt((j + m) * (j - m + 1)) * jm(j, m - 1)
    end
end;
```

## Cross the middle of the ladder

For $j=3/2$ start at $m=-1/2$. Raising once takes us to $m=1/2$. Each factor under the square root is two, so the amplitude should be $2\hbar$. Putting the target bra on the left picks out exactly this amplitude.

```@example angular
let

    transition = simplify(AngularMomentum.jm(3 // 2, 1 // 2)' * AngularMomentum.J₊ * AngularMomentum.jm(3 // 2, -1 // 2))
    @assert isequal(transition, 2ℏ) # hide

    transition
end
```

## Try the endpoints

For spin ½ the same step from $-1/2$ to $1/2$ has amplitude $\hbar$. What happens if we try to raise once more?

At $m=j$, the factor $j-m$ vanishes. Lowering from $m=-j$ gives a zero factor too. We can check both endpoints without picking a value of $j$.

```@example angular
let

    @variables j
    upper_zero = simplify(AngularMomentum.J₊ * AngularMomentum.jm(j, j))
    lower_zero = simplify(AngularMomentum.J₋ * AngularMomentum.jm(j, -j))
    @assert ket_vector(upper_zero) == ket_vector(lower_zero) == zero(AngularMomentum.space) # hide

    upper_zero
end
```

The result is the zero ket in the original space. There is no extra level above the top or below the bottom.

Compare this with the [oscillator ladder](oscillator.md), where the lower endpoint remains but the upper endpoint disappears. For more about dependent labels, see [states and bases](../guide/states.md).
