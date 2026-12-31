# Learning route

How far can extra phase calls improve the estimate when each repetition reports only one label? Start with a three-label detector. Follow its transition from coherent precision to an error limited by the label counts.

Start with one selected educational anchor:

**R. Demkowicz-Dobrzański, M. Jarzyna and J. Kołodyński, [Quantum limits in optical interferometry](https://arxiv.org/abs/1405.7703v3)** (Progress in Optics 60, 345–435, 2015; arXiv v3, 16 August 2018). Read the targeted estimation, decoherence-free phase, multipass and local dephasing sections described in the [source bridge](ANCHOR_BRIDGE.md).

| Route | Purpose |
|---|---|
| [Source bridge](ANCHOR_BRIDGE.md) | Translate phase encoding and conventional local precision into the fixed-alphabet, worst-case task. |
| [Worked example](WORKED_EXAMPLE.md) | See how a three-outcome block separates two phases and how the optimal error depends on its budget. |
| [30 milestones](MILESTONES.md) | Build the project from the background ideas to the full minimax error. |
| [Model](../science/model.md), [converse](../science/converse.md), [construction](../science/construction.md), [noisy readout](../science/noisy_readout.md), [interpretation](../science/interpretation.md) | Read the authoritative scientific account and the exact proof scope. |
| [Risk theorem](../science/risk.md), [geometry](../science/separated_curve.md), [encoder](../science/noisy_encoder.md) | Study the error before the repetition threshold and the experiment that achieves it. |

The review supplies the interferometry foundations. The project develops the finite-alphabet argument and the measurement design.

## Learning a phase with two uncalibrated binary settings

Can the size of a fringe carry information even when its unknown gain cannot be estimated separately? Compare one, two and three repeated designs.

[Starting result](../science/model.md) · [Solution](../science/two-settings.md) · [Finite example](../verification/check_two_settings.py)
