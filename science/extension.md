# The price of learning the detector

Even perfect knowledge of a signal histogram can leave phase uncertainty. An error shared by all detector columns can imitate a phase change.

## Two budgets

Use the [noisy phase model](noisy_readout.md) on a fixed nondegenerate interval $`I\subset(0,\pi)`$ with at most $`n`$ forward calls per shot and independent Gaussian phase errors of known standard deviation $`0\le\sigma\le1`$. Fix $`r\ge2`$ intended and visible labels. The unknown column-stochastic detector matrix $`W`$ stays fixed. Its known class has entries at least $`\eta\gt0`$, least singular value at least $`\lambda\gt0`$, and contains a relative open ball around $`W_0`$ in the affine space of matrices with unit column sums.

Each of $`C\ge1`$ calibration shots sends a known intended label directly to the detector. The $`R\ge1`$ independently reset signal shots have an identical circuit **fixed before data collection**, independent of $`W`$. Fresh hidden randomness is allowed. There is no shared random design or retained setting. Detector draws are conditionally independent. The estimator sees the visible signals and calibration record. Even the choice of calibration inputs may depend on earlier data.

Set

```math
\begin{aligned}
T&=\min(C,R),\quad d=r-1,\quad M=\min(n,\sqrt n/\sigma),\\
S&=T^{d/2},\quad D=\min(n,M\sqrt{\log(eT)}),\\
X&=\max(1,S/D),\qquad B^2=1+\log X.
\end{aligned}
```

At zero noise use $`M=n`$. The optimal worst-case mean squared phase error over $`I`$ and the detector class satisfies

```math
\boxed{\displaystyle
\mathcal R(n,R,C)\asymp
\max\left\{\frac{1}{M^2 T},\frac{B^{2(d-1)}}{T^d}\right\}.}
```

Constants depend only on the interval, alphabet and fixed detector class. This includes binary readout with risk of order $`1/T`$.

## Two identical signal distributions

For a fixed circuit let $`p(\theta)`$ be its intended distribution and $`q(\theta)=W_0p(\theta)`$. Put $`v=q(\theta)-q(\theta')`$. When $`\|v\|_2\le a`$ for sufficiently small fixed $`a\gt0`$, the matrix

```math
W'=W_0+v\mathbf 1^\top
```

belongs to the class. Its column sums remain one, and its Frobenius displacement is $`\sqrt r\|v\|_2`$. Crucially, $`W'p(\theta')=q(\theta)`$ exactly.

Compare the experiment at $`(\theta,W_0)`$ with one at $`(\theta',W')`$. Every signal contributes zero relative entropy. For any calibration label the contribution is at most $`\|v\|_2^2/\eta`$ by $`D_{\rm KL}(u\|w)\le\sum_i(u_i-w_i)^2/w_i`$. The chain rule applies since a given history invokes the same input-selection rule. Alternatively compare both phases at $`W_0`$, paying only for the signals. Choosing the cheaper comparison gives relative entropy at most $`T\|v\|_2^2/\eta`$. The second experiment can depend on the pair since the risk promise is uniform.

Suppose the risk is at most $`E\gt0`$. For phase gaps at least $`8k\sqrt E`$ with $`k\ge1`$, the midpoint test has each error at most $`u=1/(16k^2)`$. Relative entropy after this decision is at least $`(1-2u)\log((1-u)/u)`$ by minimizing binary relative entropy over the allowed probability ranges. Hence by data processing

```math
\|q(\theta)-q(\theta')\|_2
\ \ge\ c\min\{1,\sqrt{\log(ek)/T}\}.
```

The constant alternative covers $`\|v\|_2\gt a`$. The [derivative bound](noisy_readout.md#two-derivative-bounds-at-one-scale) gives $`\|q'\|_2\le2M`$ by differentiating squared outcome norms. A gap of $`8\sqrt E`$ thus gives $`E\gtrsim1/(M^2T)`$, also true by adjusting constants when this gap exceeds the interval.

## Why the logarithmic penalty survives

Use the [fixed-detector packing proof](risk.md) on the single curve $`q`$ at $`W_0`$. Let $`J=\lfloor |I|/(8\sqrt E)\rfloor`$ and split the interval into $`J`$ equal steps. Bounded $`J`$ gives the claim directly. Write $`\delta=T^{-1/2}`$. The $`d`$-dimensional simplex has packing number $`O(\epsilon^{-d})`$ at Euclidean separation $`\epsilon`$ by disjoint ball volumes in its affine hull. Hence $`J\lesssim S`$, enough for $`d=1`$, bounded $`T`$ or bounded $`X`$. For large $`T`$ the square-root term applies to all $`k\le J`$.

When $`D\lt S`$, a proxy within $`o(\delta)`$ of $`q`$ is coordinatewise monotone on a common partition into $`O(D)`$ pieces. For $`D=n`$ use the degree-$`n`$ likelihood directly. Otherwise averaging the common Gaussian offset bounds each Fourier coefficient at frequency $`j`$ by $`e^{-j^2/(2M^2)}`$, as in [the frequency truncation proof](risk.md#only-finitely-many-turns-matter). Truncation at $`\lceil A D\rceil`$ costs at most $`O(M(eT)^{-A^2/4})`$, sufficient for large fixed $`A`$ since $`M\le S`$. Each nonconstant coordinate has at most twice its degree many critical points.

If $`J\le\sqrt{SD}`$, then $`JB^{d-1}\lesssim S`$. Otherwise for large $`X`$ retain alternate full blocks of $`b=\lfloor\sqrt{J/D}\rfloor`$ steps, dropping blocks containing an interior turn. At least order $`J/b`$ survive because $`Db/J\le\sqrt{D/J}`$ is small. Proxy steps have length at least order $`\delta`$ and their sum-norm lengths add within each block. True endpoint distances are thus at least order $`b\delta`$. Different retained blocks are separated throughout by order $`\delta\sqrt{\log(eb)}`$. At this scale continuity supplies order $`b/\sqrt{\log(eb)}`$ separated points per block by taking successive radii from its start. Packing gives

```math
J(\log(eb))^{(d-1)/2}\lesssim S .
```

Since $`J/D\gt\sqrt X`$, this implies $`JB^{d-1}\lesssim S`$, proving the second term.

## A uniform decoder

Balance calibration inputs across all columns and form the empirical matrix $`\widehat W`$. Let $`f`$ be the empirical signal frequencies. If the smallest singular value of $`\widehat W`$ is at least $`\lambda/2`$, project $`\widehat W^{-1}f`$ onto the probability simplex in Euclidean norm. Otherwise return its center. For $`C\lt2r`$ use the center directly. Call the estimate $`\widehat p`$.

On successful inversion, projection is nonexpansive and

```math
\|\widehat p-p\|_2\le(2/\lambda)
\big(\|f-Wp\|_2+\|\widehat W-W\|_{\rm op}\big).
```

Rejection requires a matrix error of at least $`\lambda/2`$ when $`C\ge2r`$. Coordinatewise Hoeffding bounds, fixed dimension and bounded simplex diameter give $`\Pr(\|\widehat p-p\|_2\gt t)\le A_1 e^{-a_1Tt^2}`$ for every $`t\ge0`$, with enlarged constants covering small budgets.

Use [achievability](risk.md#achievability) at repetition count $`T`$ with all $`r`$ intended labels. Its bounded affine encoding uses no detector entries. Replace empirical intended frequencies by $`\widehat p`$. The nested-curve regime uses only the tail and its integrated second moment. The [separated-curve decoder](separated_curve.md) needs a tail around its target, obtained by adding the deterministic $`O(\delta)`$ encoding approximation to the transformed error. Neither step requires an unbiased inverse. Choose curve spacing with the uniform tail constants above. For binary or bounded-frequency cases encode the one-call X outcome on two labels and invert its clipped cosine probability, whose slope is bounded away from zero on $`I`$. These operations attain the displayed bound.

## Scope and check

The testing perspective is shared with [Meyer et al.](https://arxiv.org/abs/2307.06370). The extra obstruction uses nuisance directions that move every column in tandem. A known symmetry, vanishing uncertainty radius, singular detector or circuit redesigned from calibration changes the argument.

Run `python3 verification/check_extension.py` with NumPy. It checks cancellation and relative entropy costs for asymmetric detectors, then verifies that moving a single column leaves a visible discrepancy.

[Overview](../README.md) · [Learning route](../learning/README.md) · [Check the examples](../verification/check_extension.py)
