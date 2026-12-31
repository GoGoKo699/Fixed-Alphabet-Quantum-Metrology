# Learning a phase with two uncalibrated binary settings

[Overview](../README.md) · [Starting result](model.md) · [Finite check](../verification/check_two_settings.py)

## Two histograms and no calibration record

On the fixed interior band I of the [ideal model](model.md), use two predetermined experiments, R shots each, with at most n forward phase calls per shot. Label the setting of each shot. If the intended probability of one is p, the reported probability is b+ap, with the same unknown (a,b) throughout. Assume a known compact class with nonempty interior, a bounded away from zero and positive, and both endpoint probabilities bounded away from zero and one. There are no additional calibration shots or recorded subsettings.

The minimax squared error is Θ(1/min(n,ln(eR))²). With just one setting the risk stays bounded below by a positive constant. With three it is Θ(1/R). Thus two repeated settings admit consistency when both budgets grow, but attaining error ε in root mean square can require exponentially many reports.

## Encoding in the difference

Use intended probability zero on the first setting. On the second, require k successive positive Ramsey tests of probability cos²(θ/2), resetting within the shot and emitting only their conjunction. This gives p = cos^(2k)(θ/2). Set k to the smaller of n and max(1,floor(c ln(eR))) for a sufficiently small fixed c. Since the band is compact inside (0,π), the gap a p between the two reports is at least C R^(−1/4). With probability at least 1−4 exp(−C′√R) the difference of empirical means is within half of that gap. Take its log divided by k and invert ln cos²(θ/2), clipping to the band and using an endpoint on a nonpositive observation. The unknown factor contributes bounded log error before division. The derivative of the inverted function is bounded away from zero on I. This proves the upper bound.

## Packing with nuisance parameters

Write p₁,p₂ for the intended probabilities and f=p₂−p₁. Each is a real trigonometric polynomial of degree at most n by expanding the forward-query amplitudes, also for mixtures and deferred measurements. Use a closed rectangle strictly inside the detector class. Partition p₁ into a fixed number of sufficiently small bins. Two phases in the same bin with the same sign of f and sufficiently close ratio of absolute differences have identical visible probabilities for suitable detectors. Indeed fix (a,b) at the rectangle center for the first phase, set a′=a f/f′ and choose b′ to match the first report. For magnitudes below c₀/√R match the first report with the same contrast. The second probabilities then differ by at most 2a c₀/√R. Bernoulli relative entropy on the interior is bounded by a constant times squared difference. Pinsker's inequality gives total variation below 1/2 for small c₀.

Consequently at most O(ln(eR)) phases can be mutually distinguishable at that level, by geometric bins above the cutoff. An equally spaced grid and the two-point risk bound prove the logarithmic obstruction.

## Why increasing repetitions cannot remove the call bound

If f is identically zero the first-report partition alone gives constant risk. Otherwise let M be its maximum absolute value on I. The set where |f| ≥ M exp(−C n) occupies at least half the band for a fixed sufficiently large C. Here is an elementary interpolation proof. A contrary sublevel set contains 2n+1 ordered points with successive spacings at least c_I/n, by selecting quantiles of its length. Multiply f by exp(inθ) to obtain a polynomial of degree at most 2n in exp(iθ). In the Lagrange formula each numerator on the unit circle is at most 2^(2n), and each denominator at point j is at least

```math
(c'_I/n)^{2n}j!\,(2n-j)!.
```

The sum of absolute interpolation weights is at most exp(C_I n) by the binomial formula and Stirling's bound. Taking C larger contradicts M. On that half-band only O(n) geometric bins are needed **without** a noise cutoff. One cell has length measure at least c/n and contains points separated by at least c/(2n) with identical laws. This proves the other obstruction.

One setting has only the first-report bins. Three settings suffice by using zero, one and a single Ramsey probability, then normalizing by the measured contrast. Clipping the denominator at the known lower bound controls mean squared error. For necessity, subtract the first probability from the other two and partition the resulting planar vector into radial shells of small fixed ratio. At radius r ≥ c₀/√R split the angle into O(1+r√R) pieces of width at most c₁/(r√R). A contrast change can equalize the radii while the offset matches the first report. Taking c₁ small gives the same variation bound. The total number of cells is O(√R) by geometric summation, proving the three-setting lower bound.
