# From quantum interferometry to a fixed sensing alphabet

## The selected educational source

R. Demkowicz-Dobrzański, M. Jarzyna and J. Kołodyński, *Quantum limits in optical interferometry*, Progress in Optics 60, 345–435 (2015), [DOI](https://doi.org/10.1016/bs.po.2015.02.003). Use the freely accessible [arXiv:1405.7703v3](https://arxiv.org/pdf/1405.7703v3) (16 August 2018). Page numbers and equation numbers here refer to that version.

The review's focus is optical interferometry, but the fixed-frequency two-state phase encoding, quantum measurement and estimation theory apply directly to the ideal qubit phase experiment. The review also makes clear why the best local Fisher information and global phase inference are not the same question. Its measurement model does not impose the fixed-alphabet repeated-block constraint of the present work.

## Focused reading

| Source location | What to read and carry into this project |
|---|---|
| §II.D, pp. 7–8 | Particle description of interferometer arms as two-level alternatives. The path labels are the basis states of a phase qubit. |
| §IV.A.1, p. 14, Eqs. (51)–(54) | The mean-square error at a chosen parameter value, the Cramér–Rao inequality and the Fisher information. Independent product experiments contribute additive Fisher information. |
| §IV.A.2, pp. 15–16, Eq. (60) | Bayesian error averages over a prior. Our criterion instead takes the largest mean-square error over a fixed phase band. |
| §IV.B and §IV.B.1, pp. 17–19 | The Born probability of a measurement effect, positivity and completeness of a POVM, and the local quantum bound. After the measurement, only an ordinary outcome distribution remains. |
| §V.A, p. 20, Eqs. (95)–(99) | Number-state amplitudes and the $`N^2`$ Fisher information of the extreme coherent superposition. Translate it to an $`N`$-call phase register. |
| §V.B, pp. 21–22, especially the paragraph following Eq. (107) | A globally unknown phase invalidates direct use of the high-frequency NOON fringe: a shift by $`2\pi/N`$ produces the same encoded state. The Bayesian criteria discussed there are not the fixed-alphabet minimax criterion here. |
| §V.E, p. 25 | A phase element can be traversed repeatedly to amplify phase; multipass resource accounting is charged in uses of the phase element. This supplies the sequential interpretation of our frequency registers. |
| §§VI.A.3 and VI.B.1, pp. 28–29, Eqs. (134)–(136) | Independent local dephasing attenuates a single coherence by visibility $`\eta`$. The review relates this parameter to a Fisher bound and introduces classical simulation. |

In the ideal model the phase is varphi. In the construction and noise proofs the same unknown angle is theta, while phi denotes a known offset. The noise extension uses the review’s local dephasing model, with independent errors for each call. A shared random phase throughout a shot would lead to different correlations.

## Translate the notation

| Review notation or concept | Present setting |
|---|---|
| Phase parameter $`\varphi`$ | The same unknown phase; a known fixed interval avoids wrapping indistinguishable endpoints. |
| Two-mode number states and relative arm phases | The two eigenstates of a qubit undergoing $`U_\varphi=\mathrm{diag}(1,e^{i\varphi})`$. |
| A fixed $`N`$-photon phase resource or a paid multipass protocol | The maximum $`n`$ phase calls per block; unused calls, if needed, may act on an eigenstate without supplying information. |
| POVM outcome and probability | A label y and its Born probability $`q_y(\varphi)`$. No extra setting or selection record is provided. |
| Repeated independent measurements | $`R`$ independently prepared copies of the identical block, producing $`R`$ labels. The repetition count is separate from the calls within a block. |
| Pointwise MSE, local Fisher information or prior-averaged cost | Worst-case MSE over the fixed band, for the complete estimator of all $`R`$ labels. |

## Reconstruct the distinction

Prepare a qubit in the equal superposition of its basis states. After $`a`$ calls its relative phase is $`a\varphi`$. In the two Pauli readout quadratures, the expectations are

```math
\langle X\rangle=\cos(a\varphi),\qquad
\langle Y\rangle=\sin(a\varphi).
```

A regular quadrature measurement has local Fisher information of order $`a^2`$. With $`R`$ repetitions the familiar local MSE scale is $`1/(a^2R)`$. The same fringe, however, returns to its original values after a phase shift of $`2\pi/a`$. If the interval contains both phases and no other information distinguishes them, more repeats of that fringe cannot resolve them.

There are many ways to escape this ambiguity, for example changing the amount of phase amplification from one block to the next. This project fixes a different measurement interface. All repetitions use the same experiment; the complete record of each repetition is just one of $`K`$ outcomes. With a growing alphabet, the usual sine-state/discrete phase-measurement benchmark can attain this uniform scale; see [converse §7](../science/converse.md#7-the-unrestricted-output-benchmark). The task now is to preserve the global precision scale $`1/(n^2R)`$ with this interface.

## The missing steps from the review to the theorem

The following arguments are supplied by the project, not by the educational source.

1. **The query budget constrains the shape of the likelihood.** Every outcome probability of an $`n`$-call block is a nonnegative trigonometric polynomial of degree at most $`n`$. Purify the shot and apply the square root of an outcome effect to obtain an amplitude vector. Its norm is the square-root probability; the vector’s first and second derivatives are bounded by the query count and its square. This direct argument remains valid for general within-block controls, even where a probability vanishes.

2. **Worst-case estimation imposes a geometry on the record.** Convert the probabilities to the unit vector of square roots. A global accuracy target requires nearby phases to have enough local statistical separation, forcing a constant excursion in each interval of width comparable to $`1/n`$. Phases in separated intervals must be distinguishable with very small repeated-experiment error. Multiplicativity of probability affinity then forces a separation of order $`\sqrt{\log R/R}`$ in the one-block geometry.

3. **A fixed alphabet limits how much curve can fit with that separation.** The square-root vector lives on a sphere of intrinsic dimension $`K-1`$. Each of order $`n`$ cell excursions consumes a chain of packed points. Comparing that count with the sphere's packing capacity imposes the repetition threshold. The full lower proof is in the [converse](../science/converse.md).

4. **A matching geometry is physically realizable.** Use a monotone coarse coordinate, recursively replace one coordinate by a radius and amplified angle, and retain the remaining coordinates. Bounded Hermitian coordinate operators give a valid fixed POVM after a sufficiently small affine rescaling into the probability simplex. The complete phase-call budget is the sum of the chosen register frequencies. Stable inversion followed by sampling concentration gives the precision target, including errors from wrong angular branches. See the [construction](../science/construction.md).

In the ideal model, for fixed $`K\ge3`$, the necessary and sufficient repetition scale is

```math
R\asymp n^{2/(K-2)}\log n.
```

Here the equality of orders refers to the threshold for attaining uniform MSE of order $`1/(n^2R)`$, not the risk at every smaller number of repetitions. The binary alphabet instead has global minimax MSE of order $`1/R`$. The theorem concerns a fixed nonzero-width phase band, identical independently repeated block experiments, and ordinary squared error on that band. It is not a restriction on protocols with adaptive or different disclosed measurements between blocks, or on collective quantum readout across blocks.

## From local dephasing to noisy reports

For our Gaussian error, $`\eta=e^{-\sigma^2/2}`$. After $`a`$ independent calls the complex X and Y expectation is $`\eta^a e^{ia\theta}`$. Equation (136) points to a precision crossover as $`n\sigma^2`$ grows. To connect that local bound to precision everywhere, [the noisy proof](../science/noisy_readout.md) controls the second derivative of a square-root Gaussian density and constructs a global receiver that uses every scale. The usable scale becomes $`M=\min(n,\sqrt n/\sigma)`$ for positive noise.

Detector confusion has a separate effect. A fixed matrix of rank $`r`$ confines visible laws to mixtures of at most $`r`$ columns at a time. The packing proof then uses dimension $`r-1`$. In the opposite direction a randomized experiment on short probes synthesizes a single harmonic, and inversion of independent columns recovers the coordinates from counts. These steps explain why both the scale and rank enter the repetition threshold.

## What repetition can reveal about a weak harmonic

The dephasing discussion in the review motivates a useful distinction. A fast fringe may have too little contrast to contribute much local information. Even so, resolving a small difference between two turns of an otherwise useful curve only requires that difference to stand out against fluctuations of order $`1/\sqrt R`$. Thus the range of harmonics that helps with global disambiguation can depend on the number of repetitions.

For the [full risk theorem](../science/risk.md), first identify the two scales $`M`$ and $`D`$. The former limits coherent gain. The latter comes from asking how far up the Fourier spectrum the repeated detector can see. Read the [geometric construction](../science/separated_curve.md) as a design for the spacing of observable probability vectors. The [encoder](../science/noisy_encoder.md) then returns to the review's measurement framework. A collective phase measurement is internal to one shot and its result is converted to just one intended symbol. The statistic used for this conversion stays bounded, which is what permits physical probabilities even after compensating for dephasing.

For the smallest nonbinary case, continue to the [worked example](WORKED_EXAMPLE.md).
