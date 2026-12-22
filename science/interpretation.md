# Interpretation: the cost of global disambiguation

## Local information is not global accuracy

A high-frequency phase probe can produce a likelihood proportional to a sinusoid of frequency $`n`$. Where the sinusoid has a favorable slope it is locally sensitive, yet different phases separated by its period generate the same likelihood. Repeating precisely the same detector does not resolve those aliases. A global minimax guarantee includes the entire allowed interval, not just a neighborhood of a correctly chosen fringe.

When the external detector returns one of $`K`$ categories, its likelihood is a point of a $`(K-1)`$-dimensional simplex. Passing to square-root probabilities sends the likelihood to the positive orthant of a unit sphere. The detector traces a one-dimensional curve on this sphere as the unknown phase varies. Independent repetitions improve statistical resolution, but they do not add coordinate dimensions to that curve; the sufficient statistic is its categorical count vector.

## Where the logarithmic overhead enters

At the target precision, phase differences of order $`1/(n\sqrt R)`$ must be detectable with probability bounded away from random guessing. Quantum query bandwidth limits how quickly the motion of the square-root likelihood can turn off. The [converse](converse.md) uses this to extract order $`n`$ separated phase intervals, each traversing a curve segment with constant diameter.

Distinguishing two distinct intervals separated on the order of $`1/n`$ must have failure probability of order at most $`1/R`$, rather than just a constant probability. That strengthens the required separation in square-root likelihood space to order $`\sqrt{\log R/R}`$. A one-dimensional arc of constant extent occupies order $`\sqrt{R/\log R}`$ packing sites at that resolution, on a sphere of fixed dimension $`K-1`$. The packing constraint ultimately gives

```math
n\lesssim\left(\frac{R}{\log R}\right)^{(K-2)/2}.
```

For fixed $`K`$, inverting this inequality yields the claimed repetition order. The [construction](construction.md) gives a matching family of folded but separated nested curves; one low-frequency coordinate disambiguates high-frequency excursions. Their coordinates are encoded in physically valid categorical probabilities rather than digital copies of several independent measurement outcomes.

## Two physically distinct kinds of noise

A fixed invertible readout matrix lets the decoder estimate the intended frequencies by applying its inverse. That changes the sample variance by a constant factor. When the matrix loses rank, distinct intended mixtures can become indistinguishable. For instance, a detector with three visible lights whose third response column is the average of the other two supplies just one independent probability. Adding the third light has not lifted the binary obstruction.

Independent phase errors act earlier. A long probe loses visibility exponentially with its length, and inverting the visibility of an arbitrarily long probe would amplify statistical error. The [noisy theorem](noisy_readout.md) uses shorter probes to synthesize a bounded estimate of one randomly chosen harmonic. It separates the effects of lowering the precision benchmark and reducing the dimension of the observed probability vectors.

## What would escape the obstruction?

| Modification | Why the theorem does not apply unchanged |
| --- | --- |
| Known shot-dependent basis or interrogation time | The data are independent but not identically distributed, with setting labels known. |
| Long per-shot output record | It is not a fixed alphabet, even if each constituent detector is binary. |
| Adaptive settings based on previous outputs | The joint record is no longer sampled from one fixed likelihood curve. |
| Coherent intershot memory | The block-reset product distribution is lost. |
| Local risk or a shrinking prior interval | Distant phase aliases need not be resolved at the stated confidence. |
| Growing alphabet | The constants and packing argument are not uniform in $`K`$. |

None of these changes is an error in other metrology protocols; they are precisely different resources. The theorem is a tradeoff for a specific interface, not a universal lower bound on all phase estimation.

## Remaining scientific questions

The sharp repetition order leaves open the complete minimax risk at intermediate $`R`$, effective finite-size constants, full-circle constructions without a calibrated monotone coordinate, and robustness under unknown calibration, correlated noise or imperfect resets. A meaningful hardware extension would compare the cost of increasing the output interface with the additional interrogation time, repetition and control cost, while keeping the information recorded and charged explicit.
