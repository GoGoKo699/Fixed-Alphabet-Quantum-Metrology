# Fixed-Alphabet Quantum Metrology

**How accurately can we measure a phase if each shot reports only one of a few labels?**

Consider three ideal labels. With $`R`$ independent repetitions and $`n`$ phase calls in each shot, the best worst-case mean-square error on a fixed band is

```math
\mathrm{Risk}_3\asymp
\max\left\{\frac{1}{n^2R},\frac{1+\log_+(R/n)}{R^2}\right\},
```

where $`\log_+ x=\max(0,\log x)`$. This gives two different scales for the number of calls per shot. **The full coherent gain lasts up to order $`\sqrt{R/\log R}`$ calls. Reaching the best precision possible with three labels takes order $`R`$ calls.** Between them extra calls still help, through the logarithm.

A high-frequency fringe distinguishes nearby phases but repeats at distant ones. When the decoder confuses two parts of a fringe, the cost depends on how far apart the phases are. The optimal construction uses larger gaps between parts of the measurement curve whose confusion would be most expensive.

## How much detector calibration is enough?

If the same circuit must be fixed before calibration, infinitely many signal shots can still leave substantial phase uncertainty. For a uniformly invertible, positive detector with full-dimensional uncertainty, the entire risk formula uses the **smaller** of the signal and calibration budgets. A common shift of every detector column can make two phase signals identical.

[Proof and assumptions](science/extension.md) · [Numerical check](verification/check_extension.py)

## The complete risk curve

The unknown phase lies in a fixed nondegenerate compact interval inside $`(0,\pi)`$. Each independently reset shot uses the same experiment with at most $`n`$ elementary forward phase calls. A known, fixed confusion matrix $`W`$ converts one intended label into one visible report. Every shot counts. Only the $`R`$ reports reach the estimator.

Each phase call has an independent hidden Gaussian error with known standard deviation $`0\le\sigma\le1`$. For fixed detector rank $`r\ge3`$ set

```math
\begin{aligned}
d&=r-1,\qquad M=\min(n,\sqrt n/\sigma),\\
D&=\min(n,M\sqrt{\log(eR)}).
\end{aligned}
```

At zero noise use $`M=D=n`$. The [minimax theorem](science/risk.md) gives

```math
\begin{aligned}
P&=1+\log_+(R^{d/2}/D),\\
\mathrm{Risk}&\asymp\max\left\{\frac1{M^2R},\frac{P^{d-1}}{R^d}\right\}.
\end{aligned}
```

The first term is the full-output precision. The second quantifies the cost of reporting only one label. Rank two gives order $`1/R`$ for every query budget. Rank one gives no information. An ideal detector with $`K`$ labels has rank $`K`$. Even with many visible lights a detector can have rank two.

| Question for rank at least three | Answer up to fixed factors |
|---|---|
| How many repetitions recover the full-output precision? | $`M^{2/(r-2)}\log M`$ for large $`M`$ |
| What error remains with arbitrarily many calls per shot? | $`R^{-(r-1)}`$ |
| How many calls per shot reach that error with ideal calls? | $`R^{(r-1)/2}`$ |
| How many at fixed positive phase noise? | $`R^{r-1}/\log(eR)`$ |

## How one label can carry a phase

The [lower bound](science/risk.md#how-the-lower-bound-uses-the-number-of-turns) compares tests between phases at many distances. It limits how often a physically accessible likelihood can turn while keeping those tests reliable.

A [nested fringe measurement](science/construction.md) suffices to reach the full-output benchmark when enough repetitions are available. Near the best precision allowed by the label counts, use a [curve with unequal spacing](science/separated_curve.md). A [phase measurement inside the shot](science/noisy_encoder.md) produces bounded coordinates in expectation, compensating for dephasing when needed. Sample one label from probabilities linear in those coordinates. The decoder inverts the calibrated detector on independent columns and fits the curve to the resulting frequencies.

The total cost is at most $`nR`$ calls. The design assumes ideal auxiliary operations and known calibration. The constants depend on the detector and interval. Gate synthesis and classical processing time are separate costs. Changing settings between shots, shared memory, a growing alphabet or correlated errors require separate analysis.

## Reading and reproduction

- [Scientific route](science/README.md) covers the [model](science/model.md), [repetition threshold](science/noisy_readout.md), [full risk theorem](science/risk.md) and [interpretation](science/interpretation.md).
- [Learning route](learning/README.md) includes a [three-label example](learning/WORKED_EXAMPLE.md) and [30 milestones](learning/MILESTONES.md).
- [Related work](references/RELATED_WORK.md) and the [bibliography](references/references.bib) identify the inherited methods.

Run the [finite checks](verification/README.md) with Python 3.10 or later and the standard library.

```bash
python3 verification/check_construction.py
python3 verification/check_noise.py
python3 verification/check_risk.py
```

## Learning a phase with two uncalibrated binary settings

Two fixed binary settings with unknown common offset and contrast achieve minimax squared phase error of order 1/min(n,ln(eR))² for n ideal calls per shot and R repetitions per setting.

[Proof and scope](science/two-settings.md) · [Reproduce the calculation](verification/README.md#two-settings)

## Purpose

This repository serves as a record of the work and a guide for the author’s self-directed learning. For discussion or potential collaboration, please contact Ruge Lin at [gogoko699@gmail.com](mailto:gogoko699@gmail.com).
