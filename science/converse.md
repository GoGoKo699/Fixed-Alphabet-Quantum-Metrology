# Converse: likelihood excursions and packing

[Model and theorem](model.md)

We prove the logarithmic repetition requirement for the complete class of fixed-output circuits in the model. The proof has two different statistical scales. Ordinary packing uses constant-error discrimination at phase spacing of order $`1/(n\sqrt R)`$. The stronger argument combines the query bandwidth with high-confidence discrimination between intervals separated by order $`1/n`$.

Throughout, all unspecified positive constants may depend on the fixed interval $`I`$, fixed alphabet $`K`$ and target risk constant $`D`$, but not on $`n,R`$ or the chosen shot circuit.

## 1. Query bandwidth of square-root likelihoods

Purify the initial state and the parameter-independent operations of the shot, including its random choices, intermediate measurements and feed-forward. This can be done by retaining inaccessible environments and coherent records. A branch that terminates early can route a fresh $`|0\rangle`$ through the remaining phase-query slots; its query budget does not exceed the worst-case cap. Hence, for the proof, an at-most-$`n`$-query shot may be represented by a fixed product of $`n`$ oracle gates interleaved with parameter-independent isometries, followed by a POVM with the advertised labels. Deferment of adaptive actions applies **within a shot**, not across the independent shots.

Let $`|\psi_\varphi\rangle`$ be this normalized purified state before the final POVM. Each oracle $`U_\varphi`$ has operator norm one, and its first and second phase derivatives have norm one. Differentiating the product gives $`n`$ single-derivative terms, and $`n+n(n-1)=n^2`$ second-derivative terms, each bounded in norm by one. Thus

```math
\|\partial_\varphi\psi_\varphi\|\le n,\qquad
\|\partial_\varphi^2\psi_\varphi\|\le n^2.
```

Equivalently, the state is a vector-valued polynomial of degree at most $`n`$ in $`e^{i\varphi}`$. Parameter-dependent intermediate measurements or an uncounted parameter-dependent state source would not admit this representation.

For the final effects $`E_y`$, set

```math
g_y(\varphi)=\sqrt{E_y}|\psi_\varphi\rangle,\qquad
q_y(\varphi)=\|g_y(\varphi)\|^2,\qquad h_y(\varphi)=\sqrt{q_y(\varphi)}=\|g_y(\varphi)\|.
```

The square-root likelihood vector $`h(\varphi)=(h_1,\ldots,h_K)`$ belongs to the positive orthant of the unit sphere in $`\mathbb R^K`$. Because $`\sqrt{E_y}`$ is a contraction, $`\|g_y'\|\le n`$ and $`\|g_y''\|\le n^2`$. In particular, each $`h_y`$ is Lipschitz and absolutely continuous. At every differentiability point with $`g_y\ne0`$,

```math
h_y'=\operatorname{Re}\langle g_y/\|g_y\|,g_y'\rangle.
```

At a differentiability point where $`g_y=0`$, the derivative of $`h_y`$ is zero because it is a local minimum. No derivative at an actual cusp is needed below.

The following one-sided excursion observation is important. Suppose at some differentiability point $`t\in I`$ we have $`|h_y'(t)|\ge\lambda n`$ for a fixed $`\lambda>0`$. Then $`g_y(t)\ne0`$. Let $`u=g_y(t)/\|g_y(t)\|`$, and take the step $`s=\operatorname{sgn}(h_y'(t))\,\beta/n`$, for $`0<\beta\le\lambda`$, with the segment kept in $`I`$. Taylor's theorem with the second-derivative bound yields

```math
\begin{aligned}
h_y(t+s)&\ge\operatorname{Re}\langle u,g_y(t+s)\rangle\\
&\ge h_y(t)+|h_y'(t)|\,\beta/n-\tfrac12 n^2(\beta/n)^2\\
&\ge h_y(t)+\lambda\beta/2.
\end{aligned}
```

Consequently a derivative of order $`n`$ forces a constant displacement within a phase distance of order $`1/n`$. This argument uses norms of amplitudes directly and never divides by a small outcome probability.

## 2. Testing determines the square-root likelihood distance

For two single-shot categorical laws $`q(\varphi),q(\varphi')`$, let

```math
A(\varphi,\varphi')=\sum_y\sqrt{q_y(\varphi)q_y(\varphi')}=\langle h(\varphi),h(\varphi')\rangle.
```

Here $`A`$ is the classical affinity. Then $`\|h(\varphi)-h(\varphi')\|^2=2(1-A)`$. Affinity multiplies under independent repeated measurements, so the affinity of two full $`R`$-shot records is $`A^R`$.

If two such record laws $`P,Q`$ can be distinguished by a test with each error at most $`e`$, use its decision event and apply Cauchy–Schwarz separately on the two event sets. This gives

```math
\sum_z\sqrt{P(z)Q(z)}\le 2\sqrt e,
\qquad A^R\le2\sqrt e.
```

A randomized test can be included by adjoining its independent random seed; this does not change affinity. The argument also works for continuous record spaces with integrals.

Suppose an estimator has maximum risk at most $`D/(n^2R)`$ on $`I`$. For any phase pair with distance $`\Delta=|\varphi-\varphi'|>0`$, compare the estimate with the midpoint of the pair. A wrong decision requires squared error at least $`\Delta^2/4`$, so each testing error obeys

```math
e\le\frac{4D}{n^2R\Delta^2}.
```

Set $`B=\max(8\sqrt D,1)`$. For $`\Delta\ge B/(n\sqrt R)`$ the error is at most $`1/16`$, and $`A^R\le1/2`$. Since $`1-e^{-x}\ge x/2`$ for $`0\le x\le1`$,

```math
\|h(\varphi)-h(\varphi')\|\ge\frac{\sqrt{\log 2}}{\sqrt R}
\quad\left(\Delta\ge\frac{B}{n\sqrt R}\right).
```

This first distance bound holds for any fixed categorical experiment; it does not yet use the quantum query structure.

## 3. Ordinary categorical packing

Write $`d=K-1`$. The sphere $`S^{K-1}`$ has dimension $`d`$. For any chord radius $`0<\epsilon\le1`$, each chord ball on the sphere has surface measure at least $`c_d\epsilon^d`$ (use the spherical cap with angular radius $`2\arcsin(\epsilon/2)`$). Balls of suitably small radius centered at mutually separated points are disjoint. Packing the entire sphere, rather than only its positive orthant, is valid at every boundary point.

Take a phase grid with spacing $`B/(n\sqrt R)`$ on $`I`$. It has order $`n\sqrt R`$ points for large $`n`$, and their square-root likelihoods have mutual distances of order at least $`R^{-1/2}`$ by Section 2. Sphere packing implies

```math
n\sqrt R\le C_{I,K,D} R^{(K-1)/2},\qquad
n\le C_{I,K,D} R^{(K-2)/2}.
```

For fixed $`K\ge3`$, this already makes $`R`$ grow at least as a positive power of $`n`$. For binary readout it prevents attaining the target block-enhanced rate at large $`n`$ regardless of repetition count.

This argument encodes the same dimensional obstruction as the classical multinomial-channel capacity, which grows as $`(K-1)\log R/2+O_K(1)`$ for unrestricted probability-vector inputs. It does not establish a logarithmic repetition penalty. The next step uses a feature absent from that capacity comparison: the continuous, query-limited likelihood curve and its *uniform* phase-estimation risk.

## 4. Constant excursions in many separated cells

Assume $`K\ge3`$ fixed and consider $`n`$ sufficiently large; Section 3 guarantees that $`R`$ is then large. Let

```math
\lambda=\frac{\sqrt{\log 2}}{2B\sqrt K},\qquad
\beta=\min(\lambda,1/4).
```

Place disjoint closed intervals of length $`4\beta/n`$ inside $`I`$, leaving gaps of $`2\beta/n`$ between successive intervals. For large $`n`$, there are at least $`c_I n/\beta`$ such cells. Let $`t_j`$ denote their centers.

Inside the center of cell $`j`$, put two points at $`t_j\pm B/(2n\sqrt R)`$. They lie within half a $`\beta/n`$ of the center for sufficiently large $`R`$. Section 2 gives their $`h`$-distance at least $`\sqrt{\log 2/R}`$. Some coordinate therefore changes in magnitude by at least $`\sqrt{\log 2/(KR)}`$ across that segment of length $`B/(n\sqrt R)`$.

The coordinate $`h_y`$ is absolutely continuous, so its change is the integral of its derivative. The preceding lower bound forces at least one differentiability point $`t`$ in the segment where

```math
|h_y'(t)|\ge\lambda n.
```

Indeed the average absolute derivative is at least $`2\lambda n`$, hence this derivative cannot be smaller than $`\lambda n`$ almost everywhere. The point is within the cell center segment, with enough room for the one-sided step of Section 1. That step proves that the image of **every** cell contains two points a fixed positive distance

```math
D_0=\lambda\beta/2
```

apart. This is the essential bandwidth argument: merely having a large derivative of a probability distribution is not assumed; the desired risk itself supplies distinguishability at the fine phase scale, and the query bound upgrades that to a macroscopic excursion.

## 5. Between-cell tests force a thicker packing

For any two phases in distinct cells, their separation is at least $`2\beta/n`$. The midpoint error bound now gives the much smaller error $`e\le D/(\beta^2R)`$. Therefore

```math
A^R\le\frac{2\sqrt D}{\beta\sqrt R}.
```

For all sufficiently large $`R`$, the right-hand side is at most $`R^{-1/4}`$, giving $`A\le e^{-\log R/(4R)}`$. As before, this implies

```math
\|h(\varphi)-h(\varphi')\|\ge\tfrac12\sqrt{\frac{\log R}{R}}
```

for every pair in different cells. Thus each cell's entire likelihood image stays separated from every other cell's image at the thicker confidence scale. There is no need for an injectivity or derivative assumption in the spaces between cells.

Put $`\epsilon_R=\tfrac18\sqrt{\log R/R}`$. By continuity, inside the path joining the two displaced points of each cell, choose image points at successive distances $`0,3\epsilon_R,6\epsilon_R,\ldots`$ from the first of those points, stopping before $`D_0`$. Their pairwise distances are at least $`3\epsilon_R`$ by the reverse triangle inequality. For sufficiently large $`R`$, there are at least $`c/\epsilon_R`$ such points per cell. Across cells, their distances are at least $`4\epsilon_R`$ by the preceding test bound.

Hence the sphere contains at least order $`n/\epsilon_R`$ mutually separated centers of disjoint chord balls of radius $`\epsilon_R`$. Its total surface area bounds the sum of these ball areas:

```math
c\,\frac{n}{\epsilon_R}\epsilon_R^{K-1}\le |S^{K-1}|,
\qquad n\epsilon_R^{K-2}\le C.
```

Substituting the confidence scale gives the stronger law

```math
\frac{R}{\log R}\ge c_{I,K,D}\,n^{2/(K-2)}.
```

The preliminary packing bound ensures $`\log R\ge c_K\log n`$ when $`n`$ is large. Consequently

```math
\boxed{R\ge c'_{I,K,D}\,n^{2/(K-2)}\log n.}
```

The argument does not assume that local CFI is large, that outcomes have a probability floor, that the likelihood curve is differentiable at every point or that an estimator is unbiased. A probability-zero coordinate causes no difficulty because the nonzero derivative needed for the excursion is selected at a differentiability point where its amplitude is nonzero. All internal randomness or adaptation was absorbed into the parameter-independent within-shot isometries, thereby retaining the full allowed circuit class.

## 6. Stronger binary result

Now suppose the alphabet is binary and the worst-case risk is bounded by $`r>0`$, with no target form imposed. If $`r`$ is a fixed large fraction of $`L^2`$, the bound $`r\ge c_I/R`$ is immediate. Otherwise take a phase grid with spacing $`8\sqrt r`$. There are order $`1/\sqrt r`$ points on the interval, and midpoint tests using the risk bound have error at most $`1/16`$. As in Section 2, the square-root likelihoods are mutually separated by $`\sqrt{\log 2/R}`$. On the one-dimensional sphere this allows at most order $`\sqrt R`$ points. Thus $`r\ge c_I/R`$, independently of $`n`$. Taking the infimum gives the lower bound for the optimal risk. The zero-risk case would imply the same packing contradiction for every positive upper bound $`r`$ tending to zero.

For the upper bound, prepare $`|+\rangle`$, apply one $`U_\varphi`$ and measure in the $`X`$ basis. The plus probability is $`p(\varphi)=(1+\cos\varphi)/2`$, strictly monotone with derivative bounded away from zero on the chosen compact interval. Clip the empirical plus frequency to $`p(I)`$ and apply the inverse function; its Lipschitz constant depends only on $`I`$. The variance of the empirical frequency is at most $`1/(4R)`$, so the mean-square phase error is at most $`C_I/R`$. The other permitted query slots are unnecessary (or may be used on $`|0\rangle`$).

## 7. The unrestricted-output benchmark

The query derivative also gives a simpler fundamental lower bound with any measurement. For any phases $`\varphi,\varphi'`$, the single-shot purified input-output vectors have distance at most $`n|\varphi-\varphi'|`$. A measurement cannot enlarge this square-root-likelihood distance: for positive effects, apply the reverse triangle inequality to each pair of vectors $`\sqrt{E_y}\psi_\varphi,\sqrt{E_y}\psi_{\varphi'}`$ and sum their squared norm differences using $`\sum_y E_y=I`$ (or the corresponding integral). Thus the classical square-root-likelihood distance is at most $`n|\varphi-\varphi'|`$, irrespective of the output alphabet.

Choose two phases inside the fixed interval separated by $`\Delta=c_I/(n\sqrt R)`$, where $`0<c_I\le\min(L/2,1/4)`$. Their single-shot affinity is at least $`1-n^2\Delta^2/2`$, and the product affinity is at least $`1-Rn^2\Delta^2/2\ge1-c_I^2/2`$ by Bernoulli's inequality. For any two probability laws with affinity $`A_R`$, total variation is at most $`\sqrt{1-A_R^2}`$ by Cauchy–Schwarz. Their equal-prior binary testing error is therefore bounded below by a positive numerical constant. Applying the midpoint test to any estimator proves a minimax lower bound of order $`1/(n^2R)`$.

For completeness, an unrestricted-alphabet construction attains that rate for all $`n,R`$. This is an established phase-estimation ingredient rather than the fixed-alphabet advance. Define an orthonormal set $`|k\rangle`$ of $`n`$-qubit computational basis states of Hamming weight $`k=0,\ldots,n`$ (one basis state per weight), and prepare

```math
|\Psi_\varphi\rangle=\sum_{k=0}^n a_k e^{ik\varphi}|k\rangle,\qquad
a_k=\sqrt{\frac{2}{n+2}}\sin\frac{(k+1)\pi}{n+2}.
```

The amplitudes are normalized, and the phase follows from a single oracle call per qubit. Set $`m=n+2`$, $`\vartheta_j=2\pi j/m`$ for $`0\le j<m`$, and use the discrete phase POVM on this subspace with effects $`|\eta_j\rangle\langle\eta_j|/m`$, where $`|\eta_j\rangle=\sum_{k=0}^n e^{ik\vartheta_j}|k\rangle`$. They sum to the identity on the probe subspace by discrete Fourier orthogonality. The orthogonal complement can be assigned to any existing outcome since it has zero probe probability.

For the outcome $`J`$, the complex readout $`W=e^{i\vartheta_J}`$ satisfies

```math
\mathbb E_\varphi W=e^{i\varphi}\sum_{k=0}^{n-1}a_ka_{k+1}
=\gamma_n e^{i\varphi},\qquad \gamma_n=\cos\frac{\pi}{n+2}.
```

The Fourier sum gives the first identity because every integer $`1-k+l`$ appearing in that sum has magnitude strictly smaller than $`m`$; only the zero frequency survives. The second follows from the sine recurrence $`a_{k-1}+a_{k+1}=2\gamma_n a_k`$ and the zero endpoint values. Since $`|W|=1`$, the sample complex mean $`\overline W`$ has variance

```math
\mathbb E_\varphi|\overline W-\gamma_n e^{i\varphi}|^2
=\frac{1-\gamma_n^2}{R}=O\!\left(\frac1{n^2R}\right).
```

Project the sample mean to the nearest point on $`\{\gamma_n e^{it}:t\in I\}`$ and return its phase. For both true and estimated phase in $`I`$, the chord distance is bounded below by a fixed multiple of their absolute difference, using $`\gamma_n\ge1/2`$ and $`L<\pi`$. The nearest-point distance to the true curve point is at most twice the sample-mean error, proving the desired uniform risk upper bound. Unlike the fixed-$`K`$ theorem, this readout uses $`n+2`$ distinct labels, whose number grows with the probe block size.

## Attribution and interpretation

The ordinary dimension of multinomial counts and standard sine-state phase estimation are established ingredients. The distinctive lower bound here combines finite-alphabet packing with a *query-limited excursion* argument and the high-confidence requirement forced by the global squared loss. The logarithmic factor is not a consequence of the number of histogram bins alone, nor a result of any particular GHZ readout or phase-unwrapping algorithm.

The result applies to the stated fixed identical detector interface. Predetermined sequences of different known settings, adaptive per-shot phase choices, growing alphabets, coherent access across shots or a parameter prior whose support shrinks with the query budget are different resource regimes. The proof should not be read as a limitation on those conventional strategies for globally unambiguous phase estimation.
