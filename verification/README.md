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
