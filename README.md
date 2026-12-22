# Fixed-Alphabet Quantum Metrology

**How many repetitions recover the precision of a quantum phase sensor when each shot can report only one label?**

A high-frequency fringe distinguishes nearby phases but repeats at distant ones. A successful readout has to identify the right turn of the fringe as well as the position along it. The number of repetitions needed for both tasks depends on **how many independent labels survive the detector** and **how much coherence survives the phase calls**.

## The repetition threshold

The unknown phase lies in a fixed compact interval inside $`(0,\pi)`$. Each of $`R`$ independently reset, identical shots uses at most $`n`$ elementary phase calls. The estimator receives one symbol per shot. Every trial counts, with no access to internal settings or measurement records.

With ideal calls and $`K\ge3`$ fixed labels, the necessary and sufficient repetition order for worst-case mean-square error $`O(1/(n^2R))`$ is

```math
R_{\mathrm{threshold}}\asymp n^{2/(K-2)}\log n .
```

The [noisy theorem](science/noisy_readout.md) allows an independent hidden Gaussian phase error of known standard deviation $`0\le\sigma\le1`$ on every call. A fixed calibrated confusion matrix $`W`$ maps intended labels to visible reports. Put $`r=\mathrm{rank}(W)`$ and $`M=\min(n,\sqrt n/\sigma)`$, with $`M=n`$ at zero noise. The best risk with unrestricted output is now $`\Theta(1/(M^2R))`$. For $`r\ge3`$, the threshold to match it is

```math
\boxed{R_{\mathrm{threshold}}\asymp M^{2/(r-2)}\log M.}
```

| Readout rank | Ideal phase calls | Fixed positive phase noise |
|---|---|---|
| 1 | No information | No information |
| 2 | Best risk of order $`1/R`$ | Best risk of order $`1/R`$ |
| 3 | $`n^2\log n`$ repetitions | $`n\log n`$ repetitions |
| 4 | $`n\log n`$ repetitions | $`\sqrt n\log n`$ repetitions |
| 5 | $`n^{2/3}\log n`$ repetitions | $`n^{1/3}\log n`$ repetitions |

The noisy column requires fewer repeats because the benchmark itself has worsened. Even a detector with many visible symbols can have rank two. Conversely, a fixed invertible confusion matrix preserves the threshold order, though inversion can make the constants large.

## Why the logarithm appears

Uniform precision forces the square roots of the visible probabilities to trace a curve with many substantial excursions. Confusing two distant excursions is much more costly than making a small error on one of them. The confidence needed to control those mistakes gives the logarithm. The converse allows adaptive controls inside each shot and zero-probability outcomes.

The matching measurement encodes slower fringes in the radii of faster ones. With phase noise, it uses shorter probes and a private random phase shift to reproduce a chosen harmonic with bounded fluctuations. One sampled label carries the result of that shot. The decoder uses visible frequencies to undo the calibrated mixing and fit the curve.

## Reading routes

- Start with the [ideal model](science/model.md), [converse](science/converse.md) and [construction](science/construction.md).
- For noisy calls and detectors, read the [rank theorem and proof](science/noisy_readout.md), then the [interpretation and limits](science/interpretation.md).
- For a concrete sensor, see the [three-label example](learning/WORKED_EXAMPLE.md), [learning route](learning/README.md) and [30 milestones](learning/MILESTONES.md).
- For attribution and comparisons, see [related work](references/RELATED_WORK.md) and the [bibliography](references/references.bib).

## Reproduce

Run both [finite checks](verification/README.md) from the repository root with Python 3.10 or later and its standard library.

```bash
python3 verification/check_construction.py
python3 verification/check_noise.py
```

The total budget is at most $`nR`$ phase calls. The theorem concerns independent blocks. A single coherent experiment across the total budget, known changing settings, drifting calibration, correlated errors or a growing alphabet require separate analysis. The result gives the threshold order for matching the benchmark and leaves the full risk curve below threshold open.

## Purpose

This repository serves as a record of the work and a guide for the author’s self-directed learning. For discussion or potential collaboration, please contact Ruge Lin at [gogoko699@gmail.com](mailto:gogoko699@gmail.com).
