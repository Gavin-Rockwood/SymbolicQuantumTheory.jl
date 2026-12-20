# Inner product spaces

Start with a [vector space](vector_spaces.md) $V$ over $\mathbb F=\mathbb R$
or $\mathbb C$. Its inner product structure adds a distinguished map

$$
\begin{array}{ccc}
V\times V & \xrightarrow{\quad b\quad} & \mathbb F \\
(v,w) & \mapsto & \langle v,w\rangle
\end{array}
$$

The [structure](../structures.md#constructing-operation-maps-on-demand)
retains the data specifying the pairing, such as a Gram matrix in a
chosen basis. Requesting the pairing constructs $b$ on $V\times V$.
The two arguments use the existing [product evaluation](../constructions/products.md)
rule. The structure supplies the laws below even when the pairing has
no coordinate formula.

## Laws

Use the physics convention, linear in the second argument. For all
$u,v,w\in V$ and $a,c\in\mathbb F$, require

$$
\begin{aligned}
b(u,av+cw)&=a\,b(u,v)+c\,b(u,w),\\
b(v,u)&=\overline{b(u,v)},\\
b(v,v)&\in\mathbb R_{\ge 0},\\
b(v,v)=0&\iff v=0.
\end{aligned}
$$

Conjugate symmetry and second-argument linearity give the first-argument rule

$$
b(av+cw,u)=\overline a\,b(v,u)+\overline c\,b(w,u).
$$

Together these rules are called sesquilinearity. Over the reals conjugation
is the identity and the pairing is bilinear.

## Which map is linear?

For fixed $v$, define $j_v(w)=(v,w)$. The two paths agree by definition.

$$
\begin{CD}
V @>{j_v}>> V\times V \\
@V{\mathrm{id}_V}VV @VV{b}V \\
V @>>{\ell_v}> \mathbb F
\end{CD}
$$

Thus $\ell_v(w)=b(v,w)$ is a linear functional. Fixing the second
argument instead gives a conjugate-linear functional. The pairing itself
belongs to $\mathrm{Maps}(V\times V,\mathbb F)$. For nonzero $v$,

$$
b(2v,2v)=4b(v,v)\ne 2b(v,v).
$$

## Linearity follows the signature

The [signature](../maps/maps.md) of $b$ groups the inputs as $(V,V)$.
Over $\mathbb C$, the signature marks slot 1 conjugate-linear
and slot 2 linear. These marks encode the inner product laws above.
Neither law implies linearity of the whole map.

Suppose $V=X\times Y$ has componentwise vector operations. The domain
has four factors, but each slot contains one whole vector.

$$
\begin{array}{ccc}
X\times Y\times X\times Y & \xrightarrow{\quad b\quad} & \mathbb C \\
(x_1,y_1,x_2,y_2) & \mapsto & \langle (x_1,y_1),(x_2,y_2)\rangle
\end{array}
$$

Linearity in slot 2 gives

$$
b((x_1,y_1),(a x_2,a y_2))=a\,b((x_1,y_1),(x_2,y_2)).
$$

Scaling just $x_2$ does not generally extract $a$. The rule acts on
the entire block of factors 3 and 4, regardless of call syntax.

## Induced norm and metric

The pairing determines two further maps with nonnegative real values.

$$
\begin{aligned}
\|v\|_b &= \sqrt{b(v,v)},\\
d_b(v,w)&=\|v-w\|_b.
\end{aligned}
$$

For example, the two argument rules give
$b(av,av)=\overline a a\,b(v,v)$, hence $\|av\|_b=|a|\|v\|_b$.
Keep the choice of $b$ visible when several pairings are available.
The [Hilbert space check](hilbert_spaces.md) asks for completeness in
this particular metric.

## First quantum check

For complex $V$, changing $v$ to $iv$ gives

$$
\ell_{iv}(w)=b(iv,w)=-i\,b(v,w),\qquad b(iv,iv)=b(v,v).
$$

The corresponding bra acquires the conjugate phase and the norm stays
fixed. Both results follow from the pairing laws alone. Identifying
every continuous linear functional with a unique vector is a later
[Hilbert space result](../../quantum/hilbert_space_roadmap.md).

[Back to the overview](../../00_overview.md)
