# Fixed-Alphabet Quantum Metrology

**How many independent repetitions does a quantum phase sensor need if its detector can retain only a fixed number of labels?**

A coherent block of $`n`$ elementary phase queries can generate local Fisher information of order $`n^2`$. But that does not ensure global phase identification: distant phases may have nearly indistinguishable output distributions. We quantify the extra repetitions required by a fixed readout alphabet.

## Result

Consider an unknown phase on a fixed compact interval inside $`(0,\pi)`$. Each independently reset shot uses at most $`n`$ elementary phase queries and returns only one of $`K`$ labels. The same shot experiment is repeated $`R`$ times. All trials count, and no unreported settings or intermediate records are supplied to the estimator.

For fixed $`K\ge 3`$, the necessary and sufficient repetition order for achieving worst-case squared phase error of order $`1/(n^2R)`$ is

```math
\boxed{R_{\mathrm{threshold}}\asymp n^{2/(K-2)}\log n.}
```

| Retained labels $`K`$ | Repetitions required for block-enhanced global precision |
| --- | --- |
| 2 | Impossible asymptotically; minimax risk is $`\Theta(1/R)`$ |
| 3 | Order $`n^2\log n`$ |
| 4 | Order $`n\log n`$ |
| 5 | Order $`n^{2/3}\log n`$ |
| Fixed $`K\ge3`$ | Order $`n^{2/(K-2)}\log n`$ |

The converse allows arbitrary phase-independent within-shot controls, ancillas, adaptive instruments and zero-probability outcomes. It assumes neither a uniform local Fisher-information bound nor a lower bound on outcome probabilities. The constructive matching upper bound uses a multiscale phase-probe measurement with exactly the stated number of retained labels.

The logarithm is not merely the ordinary finite-alphabet counting constraint: the query-limited square-root likelihood curve must make a constant excursion in each of order $`n`$ separated phase cells. Global risk requires the resulting excursions to remain distinguishable at a confidence scale exceeding ordinary statistical resolution. Packing their separated neighborhoods gives the logarithmic overhead.

## Explore the result

- [Model and theorem](science/model.md): operational restrictions, minimax statement and resource accounting.
- [Converse](science/converse.md): binary obstruction, query-bandwidth control and sharp likelihood-curve packing.
- [Construction](science/construction.md): nested multiscale encoding, quantum measurement and global estimator.
- [Interpretation and boundaries](science/interpretation.md): why local Fisher information is insufficient and what changes if side records are allowed.
- [Verification](verification/README.md): finite-instance checks of the construction and estimator geometry.
- [Learning route](learning/README.md) and [30 milestones](learning/MILESTONES.md): targeted educational anchor, worked example and conceptual route.
- [Related work](references/RELATED_WORK.md) and [bibliography](references/references.bib): closest methods, inherited ingredients and the distinction of this result.

## Reproduce

From the repository root, with Python 3.10 or later (standard library only):

```bash
python3 verification/check_construction.py
```

The script checks exact finite POVM identities, explicit GHZ likelihoods, query budgets, sampled global inverse inequalities and seeded decoder examples. The asymptotic theorem rests on the analytic proofs.

## Scope

The result concerns independent **identical** shots, fixed $`K`$, a nonwrapping interval and ideal noiseless elementary phase gates. The total query budget is $`nR`$; the benchmark $`1/(n^2R)`$ is block-enhanced precision, not the coherent total-budget benchmark $`1/(nR)^2`$. Allowing adaptive or externally scheduled settings, increasing the alphabet, retaining additional records or carrying quantum memory between shots changes the problem. We do not claim the full intermediate-budget risk curve or noise robustness.

## Purpose

This repository serves as a record of the work and a guide for the author’s self-directed learning. For discussion or potential collaboration, please contact Ruge Lin at [gogoko699@gmail.com](mailto:gogoko699@gmail.com).
