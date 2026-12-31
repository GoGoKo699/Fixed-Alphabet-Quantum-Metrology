# Scientific route

Start with the [ideal shot model](model.md) and the [noisy channel and detector](noisy_readout.md#model-and-theorem). The shot design may depend on both budgets. The only external record is one visible label per independently reset shot.

## What precision can the label counts support?

1. The [full risk theorem](risk.md) gives both terms of the error, the testing and bandwidth converse, and the choice of experiment for each budget.
2. The [separated curve](separated_curve.md) gives the geometry and the decoder near the best count-limited precision.
3. The [bounded phase readout](noisy_encoder.md) realizes the needed coordinates with ideal or independently dephased calls.

## When is the full-output precision attainable?

The [ideal converse](converse.md) derives the repetition obstruction from two-point tests, amplitude derivatives and sphere packing. The [nested construction](construction.md) attains this threshold with a simpler measurement. The [noisy analysis](noisy_readout.md) adds the full-output benchmark under dephasing, the role of detector rank and the bounded synthesis of a harmonic used by the nested construction. These proofs also supply ingredients for the full risk theorem.

The [interpretation](interpretation.md) connects the scales to physical choices. The [verification route](../verification/README.md) checks finite examples.

## [The price of learning the detector](extension.md)

For one fixed signal circuit and full-dimensional uncertainty about a uniformly positive invertible detector, the minimax risk law replaces the repetition count by the smaller of the signal and calibration budgets.

## Learning a phase with two uncalibrated binary settings

Two fixed binary settings with unknown common offset and contrast achieve minimax squared phase error of order 1/min(n,ln(eR))² for n ideal calls per shot and R repetitions per setting. [Proof](two-settings.md) · [Calculation](../verification/check_two_settings.py)
