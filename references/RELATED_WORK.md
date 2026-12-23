# Related work and attribution

This note separates the inherited ingredients from the contribution established in the accompanying proofs. It compares the closest identified results under their actual resource models, rather than claiming that finite-alphabet measurement, phase unwrapping, or finite-sample quantum metrology is new. The literature comparison is not a certification of worldwide priority.

## 1. Scope of the claim

The same unknown phase in a fixed compact interval is interrogated in each of $`R`$ statistically independent shots. A shot is reset, identical on every repetition, uses at most $`n`$ elementary forward phase calls, and gives exactly one retained symbol among at most $`K`$ labels. The estimator has only that sequence of labels (equivalently its counts). Within-shot controls, ancillas, measurements, and feedforward are allowed; changes of settings across shots and shared unrecorded randomness are not. Phase reference, the query convention, and the parameter interval are stated in the [model](../science/model.md).

In the ideal case, for fixed $`K\ge 3`$, the sharp repetition threshold for uniform squared-error risk of order $`1/(n^2R)`$ is $`R`$ of order at least $`n^{2/(K-2)}\log n`$ (constants may depend on the fixed model and target risk constant). For $`K=2`$, the best uniform risk is of order $`1/R`$, even on the proper interval where an injective binary likelihood is available. These statements are *not* limits on arbitrary adaptive or coherent phase estimation, nor do they assert optimality against the coherent total-query benchmark $`1/(nR)^2`$.

Two ingredients establish the repetition threshold.

- A uniform minimax **reliability** converse: finite-bandwidth phase-query likelihoods form curves in the square-root simplex of dimension $`K-1`$. The target risk forces many disjoint parameter regions to have appreciable image diameter. Regions separated in parameter must also be distinguishable with sufficiently small error, leading to a Hellinger separation margin of order $`\sqrt{\log R/R}`$. Packing those extended images gives the sharp logarithmic cost instead of mere packing of separated representative points.
- A matching **fixed-alphabet realization**: a nested cylindrical phase map encoded in expectation values of a finite product of multiscale logical phase probes, read out by one fixed positive $`K`$-outcome POVM; all phase calls are charged. Global decoding of its count vector controls both fine-scale estimation and branch errors.

For arbitrary repetition budgets the [full risk theorem](../science/risk.md) tracks how the confidence penalty decreases as more likelihood turns become available. At detector rank $`r\ge3`$ its best count-limited error is of order $`R^{-(r-1)}`$. The theorem prices the number of phase calls needed to reach this order and the remaining error at smaller budgets.

For the ideal threshold see the [converse](../science/converse.md) and [construction](../science/construction.md) for the actual statements, quantifiers, and proofs. The lower bound does not require a strictly positive likelihood or a locally unbiased estimator.

## 2. Closest published and preprint works

### Global and finite-sample estimation

- **Meyer, Khatri, Stilck França, Eisert, Faist (2025)**, [*Quantum Metrology in the Finite-Sample Regime*](https://doi.org/10.1103/qbn1-p6bq), PRX Quantum **6**, 030336; [arXiv:2307.06370](https://arxiv.org/abs/2307.06370). Their operational probably-approximately-correct formulation and multi-hypothesis-testing connection address the gap between local Cramér–Rao promises and global finite-sample estimation. In particular, see their finite-sample framework and treatment of fixed measurements, discrimination, and channel phase sensing. This project inherits that distinction and the relevance of testing. But their general optimization over measurements, including joint measurements on samples, is not a fixed identical per-shot $`K`$-label detector with a separate elementary query budget $`n`$.
- **Rodríguez-García, Pérez Castillo, Barberis-Blostein (2021)**, [*Efficient qubit phase estimation using adaptive measurements*](https://doi.org/10.22331/q-2021-06-04-467), Quantum **5**, 467, [Section 3.1 of the primary paper](https://quantum-journal.org/papers/q-2021-06-04-467/pdf/). The work identifies nonidentifiability of a locally optimal two-outcome likelihood and discusses identifiable POVMs with more outcomes, covariant measurements, and adaptive approaches. The binary obstruction here is distinct from merely having indistinguishable phases on a full period: even an injective fixed binary likelihood on a proper compact phase interval cannot provide uniform $`n^2`$ enhancement in repeated-shot MSE.
- **Demkowicz-Dobrzański, Jarzyna, Kołodyński (2015)**, [*Quantum limits in optical interferometry*](https://doi.org/10.1016/bs.po.2015.02.003), Progress in Optics **60**, 345–435; [arXiv:1405.7703](https://arxiv.org/abs/1405.7703). This is background for phase-query sensitivity, interferometric limits, and distinctions between local and global estimation. Its broader resource models do not impose this project's identical sealed finite-output shot.

### Information and finite alphabet

- **Lu, Górecki, Macchiavello, Maccone (2024)**, [*Number of bits returned by a quantum estimation*](https://doi.org/10.1103/PhysRevA.110.032405), Physical Review A **110**, 032405; [primary full text](https://arxiv.org/html/2403.17345v2). Theorem 1 and Theorem 2 (in particular Eq. (16)) bound estimation mutual information using Fourier and Fisher quantities. The Fourier/square-root-probability perspective is therefore not a new ingredient here. Information bounds alone need not describe the global reliability of separating extended pieces of a specific bandlimited likelihood curve.
- **Xie and Barron (1997)**, [*Minimax redundancy for the class of memoryless sources*](https://doi.org/10.1109/18.556120), IEEE Transactions on Information Theory **43**, 646–657. This classical redundancy–capacity result establishes the fixed-alphabet multinomial channel asymptotic. **Baniasadi, Favano, Barletta, Dytso (2026)**, [*Sharper Capacity Bounds for the Multinomial Channel: Extended version*](https://arxiv.org/abs/2612.21294v1), arXiv preprint, develops explicit finite-size bounds and records the fixed-alphabet asymptotic in Eq. (5).

Here the count vector of $`R`$ iid categorical samples is exactly such a channel output. Its ordinary capacity is

```math
C(R,K)=\frac{K-1}{2}\log R+O_K(1)
```

in nats for fixed $`K`$, so the basic dimensional information obstruction is inherited. It is not the sharp repetition threshold of the present theorem.

To see the distinction, give the phase a uniform prior on its fixed interval. If an estimator has mean-squared error $`D`$, the entropy bound gives
```math
I(\theta;\widehat\theta)\ge h(\theta)-\tfrac12\log(2\pi eD).
```
The data-processing inequality, multinomial capacity, and $`D=O(1/(n^2 R))`$ yield
```math
\log n+\tfrac12\log R-O(1)
\le \tfrac{K-1}{2}\log R+O_K(1).
```
This recovers $`R=\Omega(n^{2/(K-2)})`$ for $`K\ge3`$, and rules out the uniform $`n^2`$ improvement when $`K=2`$. It does **not** yield the extra multiplicative $`\log n`$ in the repetition bound. The count-channel capacity ranges over all priors on an unrestricted simplex; its leading dimension term does not use the geometry and reliability constraints of our one-dimensional finite-query curve.

### Multiscale quantum phase estimation

- **Higgins, Berry, Bartlett, Mitchell, Wiseman, Pryde (2009)**, [*Demonstrating Heisenberg-limited unambiguous phase estimation without adaptive measurements*](https://doi.org/10.1088/1367-2630/11/7/073023), New Journal of Physics **11**, 073023; [arXiv:0809.3308](https://arxiv.org/abs/0809.3308). The experimentally demonstrated nonadaptive protocol handles ambiguity by a predetermined sequence with different phase powers and measurement settings. Its full measurement sequence, not a single symbol from a fixed alphabet for an entire identical shot, informs the estimator.
- **Berry, Higgins, Bartlett, Mitchell, Pryde, Wiseman (2009)**, [*How to perform the most accurate possible phase measurements*](https://doi.org/10.1103/PhysRevA.80.052114), Physical Review A **80**, 052114. This is a closely related analysis of multiscale phase measurement and ambiguity resolution by changing settings and powers; it does not impose the per-shot alphabet constraint.
- **Direkci, Finkelstein, Endres, Gefen (2026)**, [*Heisenberg-limited Bayesian phase estimation with low-depth digital quantum circuits*](https://doi.org/10.1038/s41534-025-01177-9), npj Quantum Information **12**, 31; [arXiv:2407.06006](https://arxiv.org/abs/2407.06006). Multiscale products of GHZ probes and low-depth readout are inherited physical ingredients. Their protocols use richer per-block measurement records and known schedules or adaptation, not a single fixed $`K`$-outcome likelihood repeated identically. Our construction encodes nested geometry in only $`K-1`$ real expectation coordinates and realizes them simultaneously with one POVM; independent multi-frequency measurements with their full outcomes do not by themselves demonstrate this.

### Noise and readout rank

The [noisy theorem](../science/noisy_readout.md) keeps the same identical-shot global task and allows independent phase errors and a fixed classical detector channel.

- Kołodyński and Demkowicz-Dobrzański, [*Efficient tools for quantum metrology with uncorrelated noise*](https://arxiv.org/abs/1303.7271v2), Eq. (28), Table 1 and Fig. 3(a), analyze the finite-resource crossover for local precision under dephasing. Macieszczak, [*Upper bounds on the quantum Fisher Information in the presence of general dephasing*](https://arxiv.org/abs/1403.0955), uses Gaussian random phases, including correlated ones, to bound Fisher information. The crossover and random-phase representation are established ingredients. Here a second derivative estimate on the square-root density controls the extent of likelihood excursions even for adaptive operations inside the shot.
- Hayashi, Liu and Yuan, [*Global Heisenberg scaling in noisy and practical phase estimation*](https://doi.org/10.1088/2058-9565/ac5d7e), [Theorem 1](https://arxiv.org/pdf/2110.01844), give the order $`1/n`$ damping threshold for global Heisenberg scaling in average error and limiting distribution. For our dephasing strength $`1-e^{-\sigma^2/2}`$, this is the same crossover. Our repetition question fixes the output interface and requires uniform mean-square risk throughout the interval, including at larger damping. The dyadic unwrapping benchmark adapts the multiscale methods above. The finite detector instead uses bounded statistics of privately shifted short probes to realize a single harmonic and then one intended label.
- Tang and Polyanskiy, [*Capacity of Noisy Permutation Channels*](https://arxiv.org/abs/2111.00559v4), Proposition 2 and Appendix B.B, cover the image of a stochastic matrix by simplices and transfer a divergence cover by data processing. The rank geometry used here is inherited from that argument. Their Theorem 1 gives normalized capacity $`(r-1)/2`$ for strictly positive channels with codeword inputs and shuffled outputs. The capacity formula can fail at zeros. Here the intended symbols are independent draws from one phase-dependent law. Hellinger contraction on each simplex works even at zeros, and the global accuracy requirement adds a confidence cost for whole arcs of the likelihood.

The combination determines which repetition order recovers the available global precision after both sources of noise. The constants depend on a fixed calibrated detector. The theorem gives no uniform guarantee as the detector approaches rank loss.

### Analog coding and the cost of a wrong turn

**Taherzadeh and Khandani (2008)**, [*Robust Joint Source-Channel Coding for Delay-Limited Applications*](https://arxiv.org/pdf/0805.4023), Theorems 1–2 and 8, give an important classical comparison. Write $`z`$ for the standard deviation of additive white Gaussian noise in their channel. In dimension $`d`$ their shift maps exhibit the distortion scale $`z^{2d}(-\log z)^{d-1}`$ at small $`z`$. A different family reaches order $`z^{2d}`$. Setting $`z=R^{-1/2}`$ gives the same two statistical scales that appear in our result. The principle of giving more protection to errors that would move the estimate farther is already present in such codes.

In the coding problem the sender knows the scalar to be transmitted and can directly choose a signal vector. Here the apparatus must generate its coordinates from an unknown phase. All probabilities come from a bounded number of quantum calls. The observed data are independent categories drawn from those probabilities. Even a code assigning well-separated points to a phase grid would still need a physically allowed interpolation for every phase between grid points. The [turn-count converse](../science/risk.md#only-finitely-many-turns-matter) quantifies this restriction. The [separated curve](../science/separated_curve.md) combines classical ingredients including Gray order, a Hilbert traversal and spiral modulation with level-dependent spacing and control of curvature. These bounds make the interpolation implementable in the specified query model.

### Mixed spins and phase reconstruction

**D'Ariano, Macchiavello and Perinotti (2005)**, [*Optimal phase estimation for qubit mixed states*](https://arxiv.org/pdf/quant-ph/0411133), Section II, treat phase estimation on identical mixed qubits using the angular-momentum decomposition and covariant measurements. Hayashi, Liu and Yuan also use a spin decomposition in their [global noisy phase analysis](https://arxiv.org/pdf/2110.01844). These are foundations of the [noisy encoder](../science/noisy_encoder.md). The encoder pairs a spin sector with a register of consecutive lower charges. It needs control of many diagonal sums simultaneously because the shot must reproduce a chosen curve in expectation from one reported label.

A phase measurement optimized for its own average loss does not by itself guarantee bounded probabilities after compensation for blur. We bound the spin harmonics, include the carry between the two charge registers and invert their joint response on a smooth trigonometric approximation. Jackson smoothing and Fourier convolution estimates are classical tools. The resulting sup norm bound ensures that the final categorical readout remains physical at the bandwidth used in the risk theorem.

## 3. Closely related project sources (pinned)

The following links identify the exact versions compared. They document overlapping ingredients and different statements, not a claim that an external publication has endorsed the present result.

| Source | Inherited/overlapping idea | Difference |
|---|---|---|
| [Anytime-Quantum-Estimation, README](https://github.com/GoGoKo699/Anytime-Quantum-Estimation/blob/f78a5a295ee8737ef24a9f774108a327a6d83f8f/README.md), [probability-polynomials](https://github.com/GoGoKo699/Anytime-Quantum-Estimation/blob/f78a5a295ee8737ef24a9f774108a327a6d83f8f/science/probability-polynomials.md) | Bounded forward-query counts imply trigonometric-polynomial transcript probabilities, including adaptive instruments. | Anytime committed confidence and coherent adaptive memory, not identical iid shots with a capped retained alphabet. |
| [Noisy-Readout-Depth, README](https://github.com/GoGoKo699/Noisy-Readout-Depth/blob/f974e71bcb8bcf57be93df7ae29b5a8b3cf39ca1/README.md), [global-phase-risk](https://github.com/GoGoKo699/Noisy-Readout-Depth/blob/f974e71bcb8bcf57be93df7ae29b5a8b3cf39ca1/science/global-phase-risk.md) | Global phase unwrapping via multiscale GHZ fringes. | Full record with many terminal bits and known settings; loss and readout-depth tradeoff rather than a fixed single-symbol alphabet. |
| [Universal-Entanglement-Readout, README](https://github.com/GoGoKo699/Universal-Entanglement-Readout/blob/ca3bef037a20054319e2760a3a9be1f887a9589f/README.md), [model](https://github.com/GoGoKo699/Universal-Entanglement-Readout/blob/ca3bef037a20054319e2760a3a9be1f887a9589f/science/model.md) | Fixed identical finite-output instruments and polynomial likelihoods. | Exact universal entanglement classification and determinant rigidity, not a bandlimited continuous phase risk or an $`(n,R)`$ threshold. |
| [Quantum-Reference-Free-Readout, README](https://github.com/GoGoKo699/Quantum-Reference-Free-Readout/blob/6d7bd9f439fe85684842804c8b3d58107158acdd/README.md), [model](https://github.com/GoGoKo699/Quantum-Reference-Free-Readout/blob/6d7bd9f439fe85684842804c8b3d58107158acdd/science/model.md) | Detector/readout restrictions and phase-related estimation. | Unknown gain, adaptive block settings and a source-copy budget; not one fixed iid categorical experiment. |
| [Quantum-Readout-Rank-Threshold, README](https://github.com/GoGoKo699/Quantum-Readout-Rank-Threshold/blob/6e620aadee453168c43dd0a1ad901f8753d01a4f/README.md), [model](https://github.com/GoGoKo699/Quantum-Readout-Rank-Threshold/blob/6e620aadee453168c43dd0a1ad901f8753d01a4f/science/model.md) | Readout restrictions and uniform Fisher-information objectives. | Local matrix-Fisher fraction and arbitrary complete outcome record, not finite-sample global risk and a capped alphabet. |
| [Kerr-Phase-Query-Thresholds, README](https://github.com/GoGoKo699/Kerr-Phase-Query-Thresholds/blob/7ce356380876cad5fc34028478680ec799166fd7/README.md) | Global phase ambiguity and restricted query-induced frequencies. | Nonlinear Kerr query arithmetic with a photon budget and unrestricted final POVM, not elementary linear phase queries and a fixed output dimension. |

## 4. Claim hygiene

The probability-polynomial restriction, Hellinger testing inequalities, classical multinomial dimension, local Heisenberg sensitivity, multiscale logical phase probes, and conventional phase-unwrapping principle are established ingredients. The joint risk law uses reliable packing of nearly monotone arcs, together with the nested readout and an unequally spaced encoding for the regime close to the count limit. It should not be advertised as a general limit on detectors with changing settings, continuous outputs, quantum memory across shots, or an arbitrary prior. Other resource models and growing-$`K`$ behavior require separate analysis.

Machine-readable bibliographic entries are in [references.bib](references.bib).
