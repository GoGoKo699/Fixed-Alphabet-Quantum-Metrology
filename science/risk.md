# The minimax error for every query and repetition budget

[Shot model](model.md) · [Noise and detector rank](noisy_readout.md) · [Geometric encoding](separated_curve.md) · [Noisy implementation](noisy_encoder.md)

Keeping one label from each of $`R`$ identical shots puts a ceiling on the precision obtainable by increasing the number $`n`$ of phase calls per shot. A rank-three detector illustrates two distinct transitions. With ideal calls, one can use the full coherent gain up to order $`\sqrt{R/\log R}`$ calls. Reaching the best possible error order of $`R^{-2}`$ takes order $`R`$ calls. The interval between these two scales is the subject of the theorem.

## Statement

Take the fixed nondegenerate compact phase interval $`I\subset(0,\pi)`$. The loss is ordinary squared error on it. Each independently reset shot uses at most $`n`$ forward phase calls and one fixed, known column-stochastic detector $`W`$. The unknown phase is the same throughout. On each call an independent hidden Gaussian error of known standard deviation $`0\le\sigma\le1`$ is added. A shot may use arbitrary parameter-independent controls, ancillas, private randomness and internal feedforward. Only one visible label leaves it. The entire shot design may depend on the known budgets and calibration and is the same for all repetitions.

Write $`\mathrm{Risk}`$ for the infimum, over such designs and estimators, of the supremum mean-square error over $`I`$. For rank $`r\ge3`$ use the following notation, local to this proof.

```math
\begin{aligned}
d&=r-1,\qquad \delta=R^{-1/2},\qquad S=R^{d/2},\\
M&=\min(n,\sqrt n/\sigma),\\
D&=\min(n,M\sqrt{\log(eR)}),\\
X&=\max(1,S/D),\qquad B=\sqrt{1+\log X}.
\end{aligned}
```

Take $`M=n`$ at zero noise. Logs are natural. The quantity $`\delta`$ is the statistical resolution of the repeated measurement in square-root coordinates. The scale $`S`$ counts how many separated points can fit in dimension $`d`$ at that resolution. The two bandwidths enter at different steps. The scale $`M`$ controls local sensitivity. The second scale $`D`$ controls how many changes of direction in a likelihood can remain visible after repetition.

**Theorem.** Uniformly for positive integers $`n,R`$ and the stated range of noise,

```math
\boxed{\displaystyle
\mathrm{Risk}\asymp
\max\left\{\frac{1}{M^2R},\frac{B^{2(d-1)}}{R^d}\right\}.}
```

All comparison constants may depend on the fixed interval and detector, including its conditioning. Rank two gives order $`1/R`$ and rank one gives exactly the squared interval length divided by four, as in the [rank analysis](noisy_readout.md).

The first term is the unrestricted-output risk. The second measures the additional cost of resolving distant phases from the label counts. In particular,

- If $`D\le S/R^\eta`$ for any fixed $`\eta\gt0`$, the second term has order $`(\log(eR))^{d-1}/R^d`$ with constants allowed to depend on $`\eta`$.
- For $`D=S/(\log R)^q`$ with fixed $`q\gt0`$, the penalty above $`R^{-d}`$ has order $`(\log\log R)^{d-1}`$ as $`R`$ grows.
- The best count-limited order $`R^{-d}`$ is attainable exactly for $`D=\Omega(S)`$. Necessity follows from bounded $`B`$. Conversely $`M\ge D/\sqrt{\log(eR)}`$ makes the first term small enough. This requires $`n=\Omega(R^{d/2})`$ for ideal calls and $`n=\Omega(R^d/\log(eR))`$ for fixed positive noise.

The result allows biased estimators and zero-probability outcomes. The [repetition threshold](noisy_readout.md) concerns matching the first term. It remains valid with a simpler receiver in its precision regime.

## How the lower bound uses the number of turns

The [unrestricted-output converse](noisy_readout.md#two-derivative-bounds-at-one-scale) gives the first term. Let $`q(\theta)`$ be the visible probability vector of an arbitrary admissible shot and $`h(\theta)=\sqrt{q(\theta)}`$ entrywise. For every $`0\lt\epsilon\le1`$, there are at most $`C_W\epsilon^{-d}`$ mutually $`\epsilon`$-separated points in its image. This is the [rank packing bound](noisy_readout.md#why-rank-is-the-relevant-dimension), obtained by writing each visible law as a mixture of at most $`r`$ detector columns and using contraction of square-root distance.

Let $`E`$ be a positive upper bound on worst-case risk. Divide $`I`$ into

```math
J=\left\lfloor\frac{\mathrm{length}(I)}{8\sqrt E}\right\rfloor
```

equal steps. Bounded $`J`$ already gives the required lower bound by adjusting constants. Two parameters at least $`k`$ steps apart, including points between grid vertices, admit a midpoint test with each error at most $`1/(16k^2)`$ for $`k\ge1`$. The [affinity argument](converse.md#2-testing-determines-the-square-root-likelihood-distance) yields

```math
\begin{aligned}
\langle h(\theta),h(\theta')\rangle^R&\le1/(2k),\\
\|h(\theta)-h(\theta')\|_2
&\ge c\min\{1,\delta\sqrt{\log(ek)}\}.
\end{aligned}
```

First take $`k=1`$. Packing all vertices gives $`J\le C S`$. We only need to strengthen this estimate for $`D\lt S`$. We may take $`R`$ sufficiently large, so the second line uses the square-root term for every $`k\le J`$. For bounded $`R`$ the ordinary packing estimate suffices.

### Only finitely many turns matter

Each visible probability is a trigonometric polynomial of degree at most $`n`$. Indeed, for fixed call errors, the deferred shot amplitudes use powers from zero to $`n`$, so their squared norms have frequencies between $`-n`$ and $`n`$. Averaging preserves this property. A randomized or adaptive shot can pad unused slots with a call on an eigenstate whose amplitude is unchanged.

For $`D\lt n`$ we can do better. Decompose the vector of $`n`$ Gaussian errors into its common sample mean plus residuals. They are independent and the mean has variance $`\sigma^2/n`$. Averaging over residuals first gives a periodic function of the commonly shifted phase with values in $`[0,1]`$, even with adaptive internal controls. Convolution with the mean offset then gives

```math
|\widehat q_y(k)|\le e^{-k^2/(2M^2)}.
```

Here $`D\lt n`$ ensures $`M=\sqrt n/\sigma`$. Truncating at degree $`\lceil C_d D\rceil`$ costs at most $`C M e^{-C_d^2\log(eR)/4}`$ in sup norm, by factoring out half the exponent and summing the remaining Gaussian. Since $`M\le S`$ this is $`o(1/R)`$ for sufficiently large fixed $`C_d`$.

Clip each truncated probability to $`[0,1]`$ and take its square root. For $`D=n`$ use the exact functions. In either case we have a continuous proxy for $`h`$ within $`o(\delta)`$, using $`|\sqrt x-\sqrt y|\le\sqrt{|x-y|}`$ for nonnegative arguments. Every nonconstant trigonometric polynomial of degree $`p`$ has at most $`2p`$ critical points in a period, by the polynomial zero count for its derivative. Clipping and the square root preserve monotonicity on each piece. All proxy coordinates are therefore simultaneously monotone, each in its own direction, on a common partition with $`O_W(D)`$ pieces. Only the true curve will be packed.

### Long monotone pieces cost more than individual points

Suppose $`J/D`$ exceeds a sufficiently large constant. Group successive grid steps into full blocks of $`b=\lfloor\sqrt{J/D}\rfloor`$ steps. Retain alternate blocks and discard those with a proxy turn in their interior. This leaves $`\Omega(J/b)`$ blocks because $`D/(J/b)\le\sqrt{D/J}`$.

On any retained block the proxy moves by at least $`c'\delta`$ between consecutive grid vertices. Its endpoint displacement in the sum norm equals the sum of all these displacements in that norm, by monotonicity in each coordinate. Equivalence of norms in the fixed visible dimension and the proxy error show that the true endpoint chord has length at least $`c'' b\delta`$.

Use packing scale $`\epsilon=c_0\delta\sqrt{\log(eb)}`$ for small fixed $`c_0`$. The skipped blocks separate different retained images by this much, by the midpoint test. Within each image take successive levels of the distance from its starting point in increments of $`\epsilon`$. Continuity and the reverse triangle inequality give at least order $`b/\sqrt{\log(eb)}`$ separated points. Thus

```math
\frac{J}{\sqrt{\log(eb)}}\lesssim
\frac{S}{(\log(eb))^{d/2}}.
```

If $`J\le\sqrt{SD}`$, then $`J B^{d-1}\lesssim S`$ directly, since powers of $`\log X`$ grow more slowly than $`\sqrt X`$. Otherwise $`J/D\gt\sqrt X`$, so when $`X`$ is large the block argument applies and $`\log(eb)\gtrsim B^2`$. For bounded $`X`$ ordinary packing suffices. In all cases $`J B^{d-1}\lesssim S`$, proving the second lower bound.

## Achievability

The construction uses two regimes. The exponent $`1/8`$ below is a convenient choice in the proof. Changing this cutoff within the proof does not introduce a physical transition.

### When the gap to the count limit is polynomial

For $`X\gt R^{1/8}`$, take

```math
P=\min\left\{M,\ c\left(\frac{R}{\log(eR)}\right)^{(d-1)/2}\right\}.
```

Use the [nested curve](construction.md) and [bounded harmonic experiment](noisy_readout.md#emitting-one-label) with frequency base $`b=\lfloor(P/(16d))^{1/(d-1)}\rfloor`$. The experimental call budget still uses $`n`$ and every required harmonic is at most $`M/16`$. For sufficiently large $`P`$ the established inverse and concentration estimates yield

```math
\mathrm{Risk}\le \frac{C}{RP^2}+C e^{-c'R/b^2}.
```

Choose $`c`$ small enough for the second term to be $`O(R^{-d})`$. Since $`B^2\asymp\log(eR)`$ here, this gives the required order. Bounded $`P`$ is handled by the one-call binary estimator through two distinct columns, with constants enlarged for bounded $`R`$.

### Near the count limit

For $`X\le R^{1/8}`$ the sensor needs a different geometry. Separate nearby parts of a curve by a small amount when mistaking them costs little. Spend more space on parts whose confusion would produce a large phase error.

1. The [separated curve construction](separated_curve.md) gives a bounded path $`F`$ on $`I`$ in $`d`$-dimensional Euclidean space of speed $`L\asymp(\delta B)^{1-d}`$. Its curvature is bounded by $`C/a`$ with $`a=A\delta X^2`$ for large fixed $`A`$. A nearest-point decoder under sub-Gaussian coordinate noise of scale $`\delta`$ and bias $`O(\delta)`$ has risk $`O(\delta^2/L^2)`$. Indeed the construction suppresses distant errors separately at each spatial scale.
2. The [phase measurement and bounded inversion](noisy_encoder.md) produce a private bounded vector with mean within $`O(\delta)`$ of $`F(\theta)`$ from at most $`n`$ calls. In the ideal case an ordinary sine-state phase measurement suffices. For dephasing the proof controls the Fourier coefficients of a joint spin and charge measurement.
3. Convert that vector $`V`$ to one intended label. Select $`d+1=r`$ independent columns of $`W`$, forming a matrix $`Q`$. Use probabilities $`1/r+\lambda V_i`$ on the first $`d`$ selected labels and $`1/r-\lambda\sum_i V_i`$ on the last. A fixed sufficiently small $`\lambda\gt0`$ keeps each at least $`1/(2r)`$. Other intended labels have probability zero. Apply a fixed left inverse of $`Q`$ to the empirical visible frequencies, subtract the baseline on the first $`d`$ entries and divide by $`\lambda`$. This estimate has mean $`\mathbb E V`$. Coordinatewise Hoeffding bounds and the fixed linear map give the required sub-Gaussian tail. No private measurement outcome or random seed is retained.

Since $`\delta^2/L^2\asymp B^{2(d-1)}/S^2`$, this completes the upper bound. Each run uses at most $`nR`$ calls. The estimator requires the supplied calibration, the curve and the visible frequencies. Preparing the sensor, implementing the phase POVM and classical likelihood fitting have separate costs. No claim of computational efficiency or optimal leading constants is needed for this query and repetition law.

[Physical interpretation](interpretation.md) · [Related work](../references/RELATED_WORK.md) · [Finite checks](../verification/README.md)
