# A phase curve with more space between expensive mistakes

[Risk theorem](risk.md) · [Physical implementation](noisy_encoder.md) · [Grid checks](../verification/README.md)

An error between adjacent points on a phase curve costs little. A jump between two parts drawn close together but visited at widely separated phases can dominate the risk. This construction makes the physical spacing depend on how far the decoder might jump.

Keep the [theorem notation](risk.md#statement). In this part $`d\ge2`$, $`\delta=R^{-1/2}`$, $`1\le X\le R^{1/8}`$ and $`B=\sqrt{1+\log X}`$. Choose a large fixed number $`A`$ and let

```math
a=A\delta X^2,\qquad m=\lceil X^2/B\rceil .
```

Then $`a/m`$ lies between $`A\delta B/2`$ and $`A\delta B`$, and $`a`$ tends to zero uniformly in the indicated range. The constants in the geometric bounds below depend only on dimension and the fixed phase interval. In particular the size of the box containing the curve can be bounded independently of $`A`$.

## Geometric guarantee

We construct a bounded curve $`F`$ on $`I`$ in $`d`$-dimensional Euclidean space with constant speed $`L`$ and Lipschitz first derivative. The estimates are

```math
L\asymp(m/a)^{d-1},\qquad
\mathrm{Lip}(F')\le C L^2/a .
```

Consider a vector estimate $`Z`$ with

```math
\begin{aligned}
\|\mathbb E Z-F(\theta)\|&\le C_0\delta,\\
\Pr\{\|Z-\mathbb E Z\|\gt t\}
&\le C_1 e^{-c_1 t^2/\delta^2}.
\end{aligned}
```

Use Euclidean distances throughout. For $`A`$ sufficiently large compared with the tail parameters, any nearest point estimate on the curve has mean-square phase error $`O(\delta^2/L^2)`$, uniformly on $`I`$. Take the smallest minimizing phase for a deterministic tie rule. The noise and dimension constants are fixed before choosing $`A`$. The [sensor realization](noisy_encoder.md) explains this ordering.

## 1. A long smooth path inside a single edge

We first give a building block for a unit segment in any fixed dimension $`d\ge2`$. Replace a short middle portion by a curve with the following properties.

- Its endpoints and their tangents still agree with the original directed segment. Straight portions remain at both ends.
- Its length is $`\Theta_d(m^{d-1})`$ and its curvature is bounded by a constant depending only on $`d`$.
- If the distance between two points is at most $`c_d/m`$, their intervening arclength is at most $`C_d`$ times that distance.

The last statement gives a local inverse without any prior information about which turn contains the unknown phase. In the proof it suffices to construct a curve inside a fixed box with straight ends on a common axis. Each end includes a unit segment lying beyond the rest of the curve in the outward axial direction. A fixed rescaling inserts this curve in a ball of radius $`1/16`$ about the original midpoint. Straight extensions along the axis complete the unit segment. The axial separation of the ends preserves the local inverse under extension.

We use a simple observation repeatedly. Along a unit-speed curve with tangent Lipschitz constant $`K`$, the chord of any subarc of length $`s`$ is at least $`s-Ks^2/2`$, by integrating the projection on the initial tangent. It is therefore enough, for a small chord, to force the intervening arclength below a fixed sufficiently small number.

### The planar path

Draw the two arms

```math
\begin{aligned}
u_\pm(t)&=\pm r(t)(\cos t,\sin t),\\
r(t)&=1+(t-\sin t)/m,\qquad 0\le t\le2\pi m .
\end{aligned}
```

Traverse the positive arm inward and the negative arm outward. Join $`(1,0)`$ to the origin by the lower semicircle centered at $`(1/2,0)`$, then continue to $`(-1,0)`$ along the upper semicircle centered at $`(-1/2,0)`$. At both arm joins the directed tangent is downward. At the origin the two semicircles have the same upward tangent.

The outer endpoints are at $`(\pm(1+2\pi),0)`$ because $`m`$ is an integer. Turn the positive arm's outward tangent from vertical to horizontal with a unit quarter circle centered at $`(2+2\pi,0)`$. Use the centrally reflected turn at the other end. Return each transverse offset to zero while moving outward over a fixed axial distance using the smooth step $`3u^2-2u^3`$ for $`0\le u\le1`$. Finish with a straight unit segment. All joins have continuous tangent. The arm speeds are bounded above and below since $`1\le r\le1+2\pi`$ and $`0\le r'\le2/m`$. The accelerations are bounded, so the arclength curvature is bounded, and the total length is of order $`m`$.

To prove the local inverse, two points with distance at most $`c/m`$ must have radial difference at most $`c/m`$. For points on one arm, the strict increase of $`t-\sin t`$ forces their arguments close, uniformly in $`m`$. Indeed its minimum increment over a fixed argument gap $`s\in(0,\pi]`$ is $`s-2\sin(s/2)\gt0`$. On opposite arms the argument gap would have to be at least $`\pi-O(c/m)`$ for the directions to nearly agree. This gives a radial gap of at least $`(\pi-2-O(c/m))/m`$, impossible for small $`c`$.

The inner semicircles stay in the closed unit disk. The outer extensions start at the maximum radius and stay outside that disk of maximum radius. A near coincidence across a join forces the winding point arbitrarily close in arclength to the relevant endpoint, by the same radial increment bound. The fixed connecting arcs meet the corresponding circle only at their endpoints. Compactness on these simple fixed arcs then forces proximity along the same join. The short-chord observation completes the proof.

### Lifting the path by one dimension

Suppose the unit-speed path in dimension $`p`$ is $`(x(u),z(u))`$. Choose a transverse coordinate for $`x`$, so the axis of the two ends is among the coordinates of $`z`$. Choose a fixed $`C`$ with $`C+x\ge1`$. Replace the path by

```math
\big((C+x(u))\cos(mu),\ (C+x(u))\sin(mu),\ z(u)\big).
```

The speed is of order $`m`$, and the acceleration is $`O(m^2)`$ almost everywhere, with continuous tangent. This multiplies length by order $`m`$ and keeps curvature bounded. Taking the first two coordinates' radius and subtracting $`C`$ is nonexpansive. By the previous inverse estimate, distance $`t\le c'/m`$ forces $`|u-v|\le C_p t`$ between the old parameters. For small enough $`c'`$ the angle gap is then below $`\pi/2`$. The planar chord bound between points of radii at least one gives $`m|u-v|\le C' t`$. The new arclength between them is at most a constant times $`t`$.

It remains to restore straight ends for the next lift. On each terminal unit segment the lifted path is a helix of radius $`C`$, with outward axial speed $`w=(1+C^2m^2)^{-1/2}`$ per unit arclength. Continue at this radius, reducing the tangent angle $`\alpha`$ with the outward axis linearly from $`\arccos w`$ to zero over unit arclength. The axial derivative is $`\cos\alpha`$ and the azimuth derivative is $`\pm\sin(\alpha)/C`$ with the incoming sign. Move straight outward, bring the transverse coordinates to zero using the preceding smooth step over a fixed axial length, and add a straight unit end. The extension has bounded curvature and outward axial speed at least $`c/m`$ throughout. The extension at the other end is defined in its own outward direction.

A point on an extension can only approach the old path within $`c'/m`$ along the last helix segment, by the original unit axial separation. The intervening arclength there is at most $`C m`$ times the chord by the axial speed bound. This makes the arclength arbitrarily small for small $`c'`$. The short-chord observation gives the uniform inverse. It applies in the same way within either extension. This completes the induction.

## 2. A grid with gaps at several scales

Let $`H`$ be the largest power of two at most $`1/a`$, taking $`R`$ sufficiently large. Use $`H`$ coordinate values in each direction, indexed from zero. Place adjacent values $`i-1,i`$ at separation

```math
g_i=a+A\delta\sqrt{v_2(i)},\qquad 1\le i\lt H,
```

where $`v_2(i)`$ is the largest exponent of two in the factorization of $`i`$. For instance the first four exponents are $`0,1,0,2`$. The sum of gaps is $`O(Ha)`$ since at most $`H/2^j`$ indices have valuation at least $`j`$, and $`A\delta\le a`$. The grid fits a fixed box.

Visit all vertices once, moving across elementary axis edges and keeping each aligned dyadic block contiguous in time. A block of level $`h`$ has $`2^h`$ indices along each direction and starts at multiples of $`2^h`$. This is the nesting property of a Hilbert traversal. Here are explicit instructions to fix the traversal and its proof.

### A recursive order

Within a block prescribe entry and exit corners differing in one coordinate. By relabeling and reflecting axes, normalize their corner bits to $`0`$ and $`e_1`$. A singleton is trivial. Visit the $`2^d`$ children in binary reflected Gray order, i.e. the binary words for $`j`$ xor $`\lfloor j/2\rfloor`$ with $`j`$ beginning at zero, most significant bit first. Number the children from one. The bit $`c_i`$ changed on leaving child $`i`$ is bit $`d`$ for odd $`i`$ and a different bit for even $`i`$.

The first local entry corner is zero. Within each child toggle one bit between its local entry and exit corners as follows.

| Child | Bit to toggle |
|---|---|
| First and last | $`d`$ |
| Other even $`i`$ | $`c_i`$ |
| Other odd $`i`$ | $`c_{i-1}`$ |

Across a child boundary toggle the crossing bit in the local corner to obtain the next local entry. Indeed the first crossing gives the second child its index xor $`e_d`$ as local entry. If this holds for an even child, its exit toggles the crossing bit so the corner faces the new child. Crossing toggles that bit back in local coordinates. The next odd child then enters at its index xor $`e_d`$ xor $`e_{c_{i-1}}`$, exits at its index xor $`e_d`$ and can cross bit $`d`$. This restores the even-child invariant. The final exit has the last child's own index $`e_1`$. Consecutive children therefore join by a single elementary edge, and recursion in each child proves contiguity and adjacency.

### How far apart two edges must be

Replace the middle subsegment of length $`a/4`$ of each traversed edge by the rescaled path of Section 1. Round every right angle with a tangent quarter circle of radius $`a/32`$. Straight continuations require no rounding. The total length is of order $`a^{-d}a m^{d-1}`$. Indeed, the insertions give the lower bound. For the upper bound the total undressed grid length is $`O(H^{d-1})`$ by summing all gaps on all grid lines. Every insertion and rounded join has curvature $`O(1/a)`$. Constant-speed parametrization on $`I`$ gives the stated speed and Lipschitz bounds.

Assign points on a rounded join to the two adjacent edges by splitting the join in half. Each point is within $`a/8`$ of its assigned elementary edge. Let $`t`$ be the Euclidean distance between two points and $`s`$ their intervening arclength.

**Same edge or incident edges.** The straight portions give at most a constant times $`t+a`$ in path length since a grid turn is either straight or orthogonal. Adding insertions gives

```math
s\le C(t+a m^{d-1}).
```

For $`t\le c a/m`$ we have $`s\le C t`$. Within a single insertion this follows from Section 1, including its straight extensions. Each rounded join and its neighboring straight pieces has the same short-chord bound by projection on the bisector. Distinct insertions and joins are separated by a fixed fraction of $`a`$, so these cases exhaust such close pairs.

**Nonincident edges.** Choose endpoints of the two elementary edges realizing their minimum distance $`t_0`$. Such endpoints exist because an elementary grid interval has no grid value in its interior. Here $`t_0\ge a`$ and $`t\ge t_0-a/4\ge3t_0/4`$. Let $`h\ge1`$ be the smallest level at which the chosen endpoints share a dyadic block. In some coordinate they cross its child split, hence

```math
t\ge c\big(a+A\delta\sqrt{h-1}\big).
```

We also need to control the two partial traversals from the actual points to these endpoints. For perpendicular edges, project each point to its own elementary edge. Along each moving coordinate the other edge has a fixed coordinate outside or at the end of that interval. The distance back to the nearest endpoint in that coordinate is bounded by the projected separation. The same argument covers parallel edges with disjoint or touching projected intervals.

For parallel edges with identical projected intervals, their common interval could itself be a large gap $`g_i`$. Put $`j=v_2(i)`$. They must belong to distinct transverse blocks of side $`2^j`$ indices in at least one transverse direction. Otherwise they both cross between the very same two level-$`j`$ blocks. Contiguity forbids crossing between that pair twice. A transverse separation crossing a multiple of $`2^j`$ has size at least $`g_i`$. Hence even here the distance to the chosen ends is $`O(t)`$. Adding the rounded and inserted pieces costs at most $`O(a m^{d-1})`$ per partial traversal.

All vertices between the chosen endpoints lie in their common level-$`h`$ block, which contains $`2^{dh}`$ vertices. Its internal gaps have valuation at most $`h-1`$. Including the partial traversals yields

```math
s\le C\left[t+2^{dh}
\left(a m^{d-1}+A\delta\sqrt h\right)\right].
```

This last estimate works even if the path to the chosen endpoints retraces pieces of the actual intervening arc, by the triangle inequality for arclength.

## 3. Decoding under statistical noise

Let the two points now be the true and fitted points. Nearest-point fitting gives $`t\le2\|Z-F(\theta)\|`$. By the two bounds on $`Z`$ this implies

```math
\Pr\{t\gt u\}\le C_2 e^{-c_2 u^2/\delta^2}.
```

One can choose $`c_2`$ depending only on $`c_1`$ by increasing the prefactor for $`u\le4C_0\delta`$. In particular $`\mathbb E t^2=O(\delta^2)`$. The contribution to $`\mathbb E s^2`$ from the large-error term on incident or identical edges is bounded up to constants by

```math
(a m^{d-1})^2
\exp\left(-c\,\frac{a^2}{m^2\delta^2}\right).
```

After division by $`\delta^2`$ the prefactor grows at most as $`C A^2 X^{4d}`$, and the exponential is at most $`\exp(-c' A^2(1+\log X))`$. Choose $`A`$ large enough to dominate the power. For nonincident pairs the corresponding bound is

```math
C\sum_{h\ge1}2^{2dh}
(a m^{d-1}+A\delta\sqrt h)^2
e^{-c A^2(X^4+h-1)} .
```

The level is determined by the fitted and true locations. At each level its probability is bounded by the tail of $`t`$ alone. No count over all possible fitted points is required. A sufficiently large fixed $`A`$ makes the sum geometric up to a linear factor in $`h`$, and $`e^{-c A^2X^4}`$ absorbs every fixed power of $`X`$. The bound is $`O_A(\delta^2)`$. Thus $`\mathbb E s^2=O_A(\delta^2)`$. Constant speed gives the phase error by dividing arclength by $`L`$, proving the guarantee.

Continue to the [implementation with noisy phase calls](noisy_encoder.md) or return to the [risk theorem](risk.md).
