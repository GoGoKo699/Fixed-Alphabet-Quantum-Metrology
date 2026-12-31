# Verification

Run from the repository root with Python 3.10 or newer. The construction checker uses only Python's standard library; it needs neither a quantum simulator nor a network connection.

```bash
python3 verification/check_construction.py
```

The checker covers the following finite examples.

| Check | Scope |
| --- | --- |
| Quantum measurement | For K=3 through K=8, builds the Pauli-string expansions over exact rational coefficients, verifies that the effects sum to the identity, certifies their positivity margin by the triangle bound on Pauli operator norms, and independently reconstructs the effects of the private random term-and-fallback realization. |
| Physical likelihood | 30 cases covering logical dimensions d=2 through d=4, several frequency bases, phase points and known offsets. It computes expectations by direct Pauli action on explicit logical phase-state amplitudes and sparse physical GHZ amplitudes. It also checks the logical-to-physical action on all code-basis states for each included Pauli word, including the Y phase convention. |
| Query budget | 24 integer-frequency examples at and around selected base transitions. Checks that the number of elementary forward queries is at most n, that the largest frequency meets its stated lower bound, and that the GHZ preparation CNOT count is the sum of the constituent-minus-one counts. |
| Curve and inverse | 462,240 pairs of sampled phases, including 28,875 within the inverse radius, on the monotonic interval. Checks the radial projections and the stated global inverse inequality, and compares the analytic derivative recursion with finite differences. |
| Global empirical decoder | Reproducible seeded multinomial experiments at K=3, b=16, and two R values, plus rounded exact-frequency cases at K=4 and K=5. Every sample is included. The checks verify the grid fitting inequality and the inverse guarantee whenever the fitted phases lie within the specified likelihood radius. Sample mean squared errors are printed as illustrations, not inferred asymptotic rates. |

The script certifies rational algebra in its explicitly constructed instances; curve values, likelihoods, GHZ amplitudes, derivatives and empirical fitting are floating-point finite checks with documented numerical tolerances. The code does not establish the universal lower bound, global inverse lemma for arbitrary continuous phases, minimax guarantees, hardware performance or asymptotic threshold by simulation. Those statements rely on the analytical proofs and the model assumptions. The empirical MSE values are not confidence bounds or a physical experiment.

## Noisy probes and readout rank

Run the independent finite checks with the same Python requirements.

```bash
python3 verification/check_noise.py
```

The checker evaluates the private phase randomization by summing binomial probabilities over X counts and conditional signs. At the worst allowed block visibility the 64-probe first coefficient is about 0.955574676. Two smaller examples with powers two and three test Fourier selection alone, below the probe count used to prove a uniform lower bound on the coefficient. In each case the script checks two shifted phases against the predicted harmonic with absolute tolerance 1e-11.

It also checks 134 harmonic budgets including crossover cases, the dyadic full-output allocation, exact inversion and support reduction for a rank-three detector with four extreme columns and zeros, Hellinger contraction on a finite grid, and the probability margin for ranks three through ten. Success ends with `rank-three detector, support reduction and positivity checked`. The derivative and asymptotic claims rely on the [proof](../science/noisy_readout.md).

## Full risk curve

```bash
python3 verification/check_risk.py
```

This standard-library script checks two parts of the [full risk proof](../science/risk.md).

- **Grid traversal.** Five grids in dimensions two through six contain 17,408 vertices in total. The checks verify coverage, uniqueness, prescribed ends, elementary adjacency, contiguity of every aligned dyadic block and the transverse separation rule for parallel edges crossing a common gap. These are the discrete properties used in the [separated curve](../science/separated_curve.md).
- **Spin measurement.** Three small examples use lower digit sizes 2, 4 and 7 with 3, 6 and 7 noisy spin probes, respectively. The code explicitly projects the product matrix onto the symmetric Dicke sector. Summing the joint matrix by total-charge difference checks every harmonic against the two-term [response formula](../science/noisy_encoder.md#the-joint-phase-measurement). A separate finite phase POVM calculation applies an inverse to two harmonics, forms three label probabilities and compares the resulting law at each of three phases with its intended value. The example uses only the maximum spin sector and includes every other sector through a baseline label. The theorem uses a wider set of spin sectors for a uniform probability bound.

All grid checks are discrete. Floating-point checks use absolute tolerance $`10^{-12}`$, allowing for accumulation in the finite matrix and phase-grid sums. The last line is `Grid, harmonic response and label checks passed`. These examples test indexing, phase signs, normalization and label conversion. They do not certify the continuous geometric bounds, uniform stability of Fourier inversion or the asymptotic minimax theorem.

## [The price of learning the detector](../science/extension.md)

Run `python3 verification/check_extension.py` from the repository root with Python 3.11 and numpy. Successful execution ends without an assertion failure. The finite examples exercise the calculation under the assumptions on the linked page. The general conclusion uses the proof there.

## Two settings

[Proof](../science/two-settings.md) · [Script](check_two_settings.py)

Constructs indistinguishable detector and phase pairs at separation proportional to the reciprocal call budget, using the proposed conjunction circuit.

Run with Python 3.11 or later at the repository root, keeping assertions enabled.

```bash
python3 verification/check_two_settings.py
```

Expected output follows.

```text
Two-setting ambiguity checked at three call budgets
```
