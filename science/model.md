# Ideal model and principal theorem

The [noisy model and theorem](noisy_readout.md) keep the same shot and estimation rules while allowing independent phase errors and calibrated label confusion.

## A detector with a fixed output alphabet

A phase $`\varphi`$ is unknown on a fixed nondegenerate compact interval

```math
I=[a,b]\subset(0,\pi),\qquad L=b-a>0.
```

For example, $`I=[\pi/6,\pi/3]`$ works throughout. The loss is the ordinary squared error within this interval, not a circular loss and not a local unbiasedness condition.

A **shot** is a parameter-independent quantum circuit using at most $`n`$ calls to the ideal phase gate

```math
U_\varphi=|0\rangle\langle0|+e^{i\varphi}|1\rangle\langle1|.
```

The query budget includes every probe, including low-frequency probes used for disambiguation. Phase-independent preparation, control, ancillary states, intermediate measurements and within-shot feedback are allowed. All of them produce one externally accessible label $`Y\in\{1,\ldots,K\}`$. There is no postselection, access to the raw constituent readouts, or free side record. A run that would otherwise fail must still output a label; a retained failure flag or measurement setting is part of the counted alphabet.

The complete shot circuit is chosen before the experiment. It may depend on the supplied integers $`n,R,K`$ and the known interval, but not on the unknown phase or on previous outcomes. Its hidden random choices may differ independently between executions, but their values are not released unless counted in the alphabet. Each shot is independently initialized, with no classical or quantum memory influencing subsequent shots. The estimator sees $`R`$ independent labels from the **same** distribution

```math
q(\varphi)=(q_1(\varphi),\ldots,q_K(\varphi)),\quad
q_y(\varphi)\ge0,\quad \sum_yq_y(\varphi)=1.
```

Thus the experiment has a finite external readout interface; introducing a known shot-dependent schedule, a released random seed or a coherent intershot memory changes the model. In particular, a nonadaptive experiment with *different* known settings is not necessarily an identical-detector experiment.

## Risk and resource accounting

Define the optimal global minimax risk at the given budgets by

```math
\mathrm{Risk}_K(n,R;I)
=\inf_{\mathcal A,\widehat\varphi}
\sup_{\varphi\in I}\mathbb E_\varphi[(\widehat\varphi(Y_1,\ldots,Y_R)-\varphi)^2],
```

where $`\mathcal A`$ ranges over the fixed shot circuits above, and the estimator can be arbitrary (including biased or randomized estimators). Projection onto $`I`$ cannot increase the squared loss. The ordered record may be used; under this identical IID contract the categorical count vector is sufficient.

The total number of phase gate calls is at most $`nR`$. The benchmark considered here is the best block-enhanced risk $`1/(n^2R)`$: the phase sensitivity of one coherent $`n`$-query block can be quadratic, and independent blocks add information. It is not the Heisenberg law $`1/(nR)^2`$ for a single coherent experiment across *all* $`nR`$ calls.

## Main findings

**Theorem 1 (unrestricted-output benchmark).** Allowing the number of labels per shot to grow with the block size, the optimal minimax risk is

```math
\Theta_I\!\left(\frac1{n^2R}\right).
```

This rate holds for all positive integers $`n,R`$. A standard sine-state probe and discrete phase measurement with $`n+2`$ labels achieve it. The converse permits any output alphabet, including a continuous one, and any within-shot control described above.

**Theorem 2 (binary readout).** With only two external outcomes per identical shot,

```math
\mathrm{Risk}_2(n,R;I)=\Theta_I\!\left(\frac1R\right)
```

uniformly over all $`n,R\ge1`$. No increase in coherent block size can improve the uniform global rate of this binary interface. One ordinary single-qubit phase measurement attains the order.

**Theorem 3 (fixed alphabet of at least three outcomes).** Fix an integer $`K\ge3`$ independently of $`n`$. For any fixed constant $`D>0`$, every family of admissible experiments satisfying

```math
\sup_{\varphi\in I}\mathbb E_\varphi[(\widehat\varphi-\varphi)^2]
\le\frac{D}{n^2R}
```

must, for sufficiently large $`n`$, obey

```math
R\ge c_{I,K,D}\,n^{2/(K-2)}\log n.
```

Conversely, constants depending only on the fixed interval and alphabet exist such that, for sufficiently large $`n`$ and

```math
R\ge C_{I,K}\,n^{2/(K-2)}\log n,
```

an explicit fixed $`K`$-outcome circuit and estimator achieve

```math
\sup_{\varphi\in I}\mathbb E_\varphi[(\widehat\varphi-\varphi)^2]
\le\frac{D_{I,K}}{n^2R}.
```

The necessary and sufficient repetition **order** for attaining block-enhanced global precision is therefore $`n^{2/(K-2)}\log n`$ for each fixed $`K\ge3`$. For three outcomes the order is $`n^2\log n`$; for four, it is $`n\log n`$; for five, it is $`n^{2/3}\log n`$. The constants are not asserted uniform as $`K`$ grows. The construction also retains a constant fraction of quadratic local phase information throughout the interval, but the converse requires **no** local Fisher-information, probability-floor, or local identifiability assumption.

## Mechanism and boundaries

The weaker condition $`n^2\lesssim_K R^{K-2}`$ comes from ordinary packing of distinguishable categorical distributions. The new logarithmic factor follows from the quantum query budget: obtaining the desired local increments of distinguishability forces a constant excursion of the square-root likelihood inside each of order $`n`$ separated phase intervals. The high-confidence discrimination of those intervals requires disjoint neighborhoods thicker by a factor $`\sqrt{\log R}`$ than the ordinary statistical-resolution scale. The [converse](converse.md) proves this without assuming the curve is regular at outcomes of zero probability.

A multiscale GHZ construction attains the threshold with only the final $`K`$-valued record. It is a fixed detector, not a protocol that silently attaches a new random setting or multiple independent readouts to every label.

The [full minimax curve](risk.md) gives the error for every pair of budgets. In that theorem set $`W`$ to the identity and $`\sigma=0`$ to recover the ideal case here. The letter $`D`$ there denotes an effective bandwidth, while Theorem 3 above uses it for a fixed risk constant. The constants can depend on the chosen interval and alphabet. Correlated noise, GHZ-preparation errors and growing alphabets require separate models. The fixed interval inside $`(0,\pi)`$ supplies a calibrated monotone cosine coordinate. Query optimality alone provides no guarantee about wall-clock time or connectivity.

## Learning a phase with two uncalibrated binary settings

Two fixed binary settings with unknown common offset and contrast achieve minimax squared phase error of order 1/min(n,ln(eR))² for n ideal calls per shot and R repetitions per setting. See the [derivation and assumptions](two-settings.md).
