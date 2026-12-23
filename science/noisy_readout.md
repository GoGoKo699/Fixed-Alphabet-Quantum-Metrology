# What survives phase noise and detector confusion?

A sensor can lose precision twice. Random phase errors weaken its fringes. A detector can then erase distinctions between intended labels. The first effect sets the precision available inside one shot. The second fixes how many independent probabilities the experimenter can estimate across shots.

## Model and theorem

Keep the [interval, minimax loss and shot rules](model.md). Write the unknown phase as $`\theta`$. Each of at most $`n`$ calls now applies $`U_{\theta+\xi}`$, where the hidden errors are independent $`N(0,\sigma^2)`$ variables, fresh across calls and shots. The known standard deviation $`0\le\sigma\le1`$ may depend on the budgets. Averaging a single call multiplies the ideal off-diagonal coherence by $`e^{-\sigma^2/2}`$. The equivalent memoryless dephasing channel gives identical statistics.

A fixed quantum instrument produces one of $`K`$ intended labels. A known **fixed** column-stochastic matrix $`W`$ of size $`s\times K`$ independently converts that label to one of $`s`$ visible symbols. Only the visible symbol leaves the shot. The estimator has the $`R`$ independent reports. No statistic, setting or random seed used internally is released. Both alphabet sizes are fixed.

Define

```math
M=\min\{n,\sqrt n/\sigma\},\qquad r=\mathrm{rank}(W),
```

with $`M=n`$ at zero noise. The full-output benchmark replaces the final label and detector by unrestricted classical readout, with the same independent identical shots. Its minimax risk is $`\Theta_I(1/(M^2R))`$ for all positive budgets. For the prescribed readout the conclusions are as follows.

| Detector rank | Global guarantee |
|---|---|
| $`r=1`$ | Exact risk $`L^2/4`$ for interval length $`L`$. |
| $`r=2`$ | Risk $`\Theta_{I,W}(1/R)`$ for all positive budgets. |
| $`r\ge3`$ | The repetition threshold to attain the full-output order is $`M^{2/(r-2)}\log M`$. |

Precisely, for $`r\ge3`$ and every fixed $`D\gt0`$, worst-case risk at most $`D/(M^2R)`$ requires

```math
R\ge c_{I,W,D}\,M^{2/(r-2)}\log M.
```

For $`R\ge C_{I,W}M^{2/(r-2)}\log M`$ an explicit shot and decoder attain risk at most $`D_{I,W}/(M^2R)`$. Both statements hold for all sufficiently large $`n`$, uniformly in the stated noise range. Constants can depend on the fixed detector, including the conditioning of readout inversion. For smaller repetition budgets the [full risk theorem](risk.md) quantifies the remaining error and gives a second scale for the number of calls that exhausts the useful precision of the label counts.

At rank three, fixed positive phase noise changes the required repetition order from $`n^2\log n`$ to $`n\log n`$. The less demanding benchmark explains the reduction. The attainable risk at a given large repetition count has worsened from order $`1/(n^2R)`$ to order $`1/(nR)`$.

## Two derivative bounds at one scale

The [ideal converse](converse.md) uses a vector of amplitudes whose outcome norms are square-root probabilities. It needs a bound on the **second** derivative as well as the first. This prevents an informative fringe from shrinking to an arbitrarily narrow sliver.

One purification stores the noise samples with fixed, phase-independent weights and uses the shifted gates on each branch. Pad to $`n`$ slots with calls on $`|0\rangle`$. The product rule gives norm bounds $`n`$ and $`n^2`$ on the first and second derivatives, including for deferred adaptive steps.

For $`\sigma\gt0`$ condition instead on the actual angles $`x=(x_1,\ldots,x_n)`$ at the gate slots. The conditional probability $`P_y(x)`$ of any visible output is independent of $`\theta`$. Let $`g_\theta`$ be the square root of the product Gaussian density of $`x`$ with mean $`\theta`$ per slot. The functions $`g_\theta\sqrt{P_y}`$ have the required outcome norms in $`L^2`$. For an arbitrary record space use the joint measure $`dx\,P(dy\mid x)`$. Set $`Z=\sum_i(x_i-\theta)/(\sigma\sqrt n)`$. Differentiation in $`L^2`$ gives

```math
g_\theta'=\frac{\sqrt n}{2\sigma}Zg_\theta,\qquad
g_\theta''=\frac{n}{4\sigma^2}(Z^2-2)g_\theta .
```

Gaussian decay dominates both derivatives locally in the mean. Under $`g_\theta^2`$, $`Z`$ is standard normal, so the derivative norms are $`\sqrt n/(2\sigma)`$ and $`\sqrt3\,n/(4\sigma^2)`$. The conditional probabilities sum to one and leave the joint norms unchanged. Choose the first representation for $`n\sigma^2\le1`$ and the second otherwise. This gives bounds $`M`$ and $`M^2`$ simultaneously, including for the vector belonging to any one visible outcome. Conditioning here serves the proof only. The estimator never learns the noise.

By the [two-point argument](converse.md#7-the-unrestricted-output-benchmark), phases spaced by a sufficiently small constant times $`1/(M\sqrt R)`$ have record affinity bounded away from zero even with unrestricted output. This proves the benchmark lower bound.

## Why rank is the relevant dimension

All visible probability vectors lie in the convex hull of the columns of $`W`$. Its affine dimension is $`r-1`$, since every column sums to one. By Carathéodory's theorem each point is a mixture of at most $`r`$ columns. Fix one such representation for each point. Split any separated set by the finite list of possible supports.

Within one support the square-root distance of visible probabilities is at most that of the mixing weights. Indeed, Cauchy–Schwarz in each row and summation show that stochastic maps increase affinity. Thus the corresponding weight vectors, after taking square roots, are at least as separated on a sphere of dimension at most $`r-1`$. A packing at distance $`\epsilon\le1`$ has size at most $`C_K\,\epsilon^{-(r-1)}`$. This is the simplex-cover argument of [Tang and Polyanskiy](../references/RELATED_WORK.md#noise-and-readout-rank) applied to Hellinger distance. It works at zeros. The split takes place after packing, so one likelihood arc may cross many supports.

For rank one every report law is constant. Averaging the losses at the endpoints gives the lower bound achieved by the midpoint. For rank two the [binary packing proof](converse.md#6-stronger-binary-result) applies regardless of the number of visible symbols. Send the results of a one-call X measurement through two distinct columns. A row where they differ has a probability affine in $`e^{-\sigma^2/2}\cos\theta`$ with nonzero fixed slope. Clipped inversion of its empirical frequency has risk $`O_{I,W}(1/R)`$ since visibility is bounded below and $`\sin\theta`$ stays positive on the interval.

For higher rank the [excursion proof](converse.md#4-constant-excursions-in-many-separated-cells) applies with $`M`$ in place of the call count, and $`s`$ in the coordinate pigeonhole step. The fine grid first gives

```math
M\sqrt R\lesssim R^{(r-1)/2}.
```

Hence $`R`$ grows at least polynomially in $`M`$. In each of order $`M`$ intervals of width proportional to $`1/M`$, the fine test forces a coordinate speed of order $`M`$ somewhere in its interior. The two derivative bounds force a continuous excursion of constant diameter. Distinct intervals have gaps of order $`1/M`$, so a midpoint decision errs with probability at most a constant times $`1/R`$. Multiplying affinities forces separation at scale $`\epsilon\asymp\sqrt{\log R/R}`$ between these arcs. Each arc supplies order $`1/\epsilon`$ separated points. Consequently

```math
M/\epsilon\lesssim\epsilon^{-(r-1)},\qquad
M\lesssim (R/\log R)^{(r-2)/2}.
```

This proves necessity. The substitution uses bounds on amplitudes. Even a very weak fringe can still have exact frequency $`n`$.

## Synthesizing one harmonic despite dephasing

The constructive task is to return a private, bounded complex statistic with mean $`e^{ik\theta}`$ for any integer $`0\le k\le M/16`$. Directly accumulating the phase $`k`$ times would suppress the visibility by $`e^{-k\sigma^2/2}`$. Undoing that suppression without a bound on the statistic could invalidate the final probabilities.

Put $`u=\min(n,\sigma^{-2})`$, taking $`u=n`$ at zero noise, and $`m=\lfloor u\rfloor`$. Then $`M^2=nu`$ and $`m\ge u/2`$. Write $`k=qm+h`$ with $`0\le h\lt m`$.

A probe starts in the equal superposition, uses $`a`$ calls and receives a known additional phase $`\beta`$. Choose X or Y uniformly and record the signed result as $`Z=\pm1`$ or $`Z=\pm i`$ respectively. Its mean is

```math
\mathbb E Z=\tfrac12 e^{-a\sigma^2/2}e^{i(a\theta+\beta)}.
```

Use an independent $`h`$-call probe with zero offset and multiply its result by $`2e^{h\sigma^2/2}`$ for the remainder. Use the constant one if $`h=0`$.

For $`q\ge1`$, use $`B=64q^2`$ independent $`m`$-call probes conditional on a **common private offset** $`\beta`$, uniform on $`H=B+q+1`$ equally spaced angles around the circle, starting at zero. Put $`v=e^{-m\sigma^2/2}\ge e^{-1/2}`$. With $`S`$ their sample mean, set $`D(z)=z/|z|`$ for nonzero $`z`$ and $`D(0)=1`$. Form

```math
T=e^{-iq\beta}D(S)^q.
```

Conditional on $`t=m\theta+\beta`$, each result probability is affine in $`\cos t,\sin t`$. Hence the expectation $`f(t)`$ of $`D(S)^q`$ is a trigonometric polynomial of degree at most $`B`$. The grid average annihilates all frequencies except $`q`$ after derotation, since $`H\gt B+q`$. Thus

```math
\mathbb E_\theta T=c_q e^{iqm\theta},\qquad
c_q=H^{-1}\sum_\beta e^{-iq\beta} f(\beta).
```

Compute the normalizer before collecting data by summing the four-outcome multinomial probabilities over all count vectors at each grid point. It cannot be small. For $`\mu=ve^{it}/2`$, normalization changes the direction by a chord at most $`2|S-\mu|/|\mu|`$, including the tie. Taking the power multiplies the chord by at most $`q`$. Since $`\mathbb E|S-\mu|^2\le1/B`$ conditionally,

```math
\mathbb E|T-e^{iqm\theta}|^2
\le\frac{16q^2}{Bv^2}\le\frac e4 .
```

Both terms of the difference have unit modulus. This gives $`\mathrm{Re}\,c_q\ge1-e/8\gt1/2`$. Multiply $`T/c_q`$ by the remainder statistic, omitting this first factor when $`q=0`$. Independence gives exactly the desired mean and the product has magnitude at most $`4\sqrt e`$. Conjugation handles negative frequencies. The total cost fits the shot since

```math
64q^2m+h\le128k^2/u+k\le9n/16.
```

## Emitting one label

Select $`r`$ linearly independent columns of $`W`$ and call their matrix $`A`$. Use the [nested curve](construction.md) with $`d=r-1`$ and

```math
b=\left\lfloor (M/(16d))^{1/(d-1)}\right\rfloor .
```

For sufficiently large $`n`$ this is at least two. Every coordinate of $`F_d`$ has frequencies bounded by $`\sum_{j=1}^d b^{j-1}\le M/16`$. The sum of absolute Fourier coefficients of each coordinate is at most $`B_d=2^d-1`$ by the radius recursion, since a sine or cosine has coefficient sum one. Also $`b^{d-1}=\Theta_r(M)`$.

Choose a coordinate $`i`$ uniformly among the $`d`$ coordinates. For its Fourier coefficients $`a_k`$ let $`L_i=\sum_k|a_k|`$. Sample one frequency with probability $`|a_k|/L_i`$. Multiply its harmonic statistic by $`dL_i a_k/|a_k|`$ and put the real part in position $`i`$ of an otherwise zero vector $`V`$. A zero coordinate can simply return zero. Then

```math
\mathbb E V=F_d,\qquad \|V\|_1\le4\sqrt e\,d B_d .
```

Use the first $`d`$ intended probabilities $`1/r+\lambda V_i`$ and the last $`1/r-\lambda\sum_i V_i`$, with $`\lambda=1/(16rdB_d)`$. They sum to one and are all at least $`1/(2r)`$ even before averaging. Send this single sampled label through $`A`$. Only one harmonic experiment has run. Every branch reports a visible symbol.

Apply a fixed left inverse of $`A`$ to the empirical visible frequencies. Subtract the baseline from the first $`d`$ coordinates and divide by $`\lambda`$. The resulting estimate of $`F_d`$ has mean-square error $`O_W(1/R)`$ and tail at distance $`z`$ at most $`2s\exp(-c_W Rz^2)`$, by the bounded linear map and coordinatewise Hoeffding. Negative inverted entries cause no difficulty because the decoder fits a curve in Euclidean space. The [global inverse and closest-point decoder](construction.md) now give risk at most

```math
\frac{C_{I,W}}{M^2R}+C_I\exp(-c_{I,W}R/b^2).
```

At the stated repetition order the second term is absorbed by the first, by the same large-deviation estimate as in the ideal construction.

A serial implementation needs one resettable probe, at most $`n`$ phase calls and $`O(n)`$ internal measurements and known rotations per shot. The running sums and grid index need $`O(\log(n+1))`$ bits apart from numerical precision. The exact model permits known real controls and probabilities. Direct classical evaluation of one normalizer by enumeration uses $`O((B+1)^4)`$ terms, with the resulting constants reused across shots. Fixed $`K`$ bounds the number of Fourier terms independently of $`n`$. The time for preprocessing, resets and gate synthesis is separate from the charged phase calls.

## Why the full-output benchmark is attainable

A separate unrestricted receiver gives the benchmark even with too few repetitions for the fixed detector. Use the [multiscale phase-unwrapping idea](../references/RELATED_WORK.md) with all quadrature results retained.

Choose a sufficiently large fixed integer $`a`$ and $`C=8a`$. For $`n\ge C`$ let $`m=2^J`$ be the largest dyadic integer at most $`\min(n/C,\sigma^{-2})`$, again omitting the noise cap at zero. Set $`t=\lfloor n/(Cm)\rfloor`$. At each frequency $`2^j`$, $`0\le j\le J`$, use $`at(J-j+1)`$ probes **per quadrature** in each shot. The cost in calls is at most $`8atm\le n`$ since $`\sum_{\ell\ge0}(\ell+1)2^{-\ell}=4`$. Each contrast is at least $`e^{-1/2}`$.

Pool the $`R`$ shots at each frequency and take the argument of the complex pair of X and Y means, fixing a tie at zero. The probability that its circular error exceeds $`\pi/6`$ is at most

```math
4\exp[-c aRt(J-j+1)]
```

for a numerical $`c\gt0`$ by Hoeffding and the same chord bound. At frequency one take the principal lift. At each next frequency divide the measured angle by $`2^j`$ and choose the lift modulo $`2\pi/2^j`$ nearest the preceding estimate. Until the first failure the correct lift is selected modulo a whole turn, because the previous and current tolerances sum to $`\pi/(2\cdot2^j)`$, below the half-spacing. At a first failure at $`j`$ the final circular error is still $`O(2^{-j})`$, since all subsequent updates, including that step, are bounded by the geometric series of half-spacings. At $`j=0`$ the trivial circular bound suffices.

The failure contribution is therefore bounded by

```math
C' m^{-2}\sum_{\ell=0}^J4^\ell e^{-caRt(\ell+1)}
=O(1/(m^2Rt))
```

on choosing $`a`$ so $`4e^{-ca}\lt1/2`$. On success the final squared circular error is the finest angular error squared divided by $`m^2`$. Its contribution has the same bound by the unconditional variance of the final means and the chord inequality. Project the final angle to the nearest point of $`I`$ in circular distance. The distance to the truth at most doubles and equals ordinary distance within $`I`$. Since $`m^2t=\Theta(M^2)`$, the claimed uniform order follows. For $`n\lt C`$ one X measurement per shot suffices up to a fixed constant. This construction uses a larger record and serves only to establish the benchmark.
