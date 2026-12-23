# Worked example: three outcomes, two phase scales

Consider the fixed phase interval $`I=[\pi/6,\pi/3]`$. A single qubit is prepared in $`(|0\rangle+|1\rangle)/\sqrt{2}`$. Repeating the phase gate twelve times on it gives the state

```math
|\psi_{12}(\varphi)\rangle=
\frac{|0\rangle+e^{12i\varphi}|1\rangle}{\sqrt{2}}.
```

The endpoints $`\varphi_1=\pi/6`$ and $`\varphi_2=\pi/3`$ give phases $`2\pi`$ and $`4\pi`$ in this register. It therefore has exactly the same state at both endpoints. No measurement of this register alone can tell them apart, however often it is repeated.

## Add one coarse phase call

Prepare a second qubit in the same equal superposition, but apply only one phase call to it. Use both qubits together in the fixed experiment. Write $`X_c`$ for Pauli X on the coarse register, and $`X_f,Y_f`$ for Pauli X and Y on the twelve-call register. The expected values of the two Hermitian operators

```math
A_1=(2I+X_c)\otimes X_f,\qquad
A_2=(2I+X_c)\otimes Y_f
```

are

```math
x_1(\varphi)=(2+\cos\varphi)\cos(12\varphi),\qquad
x_2(\varphi)=(2+\cos\varphi)\sin(12\varphi).
```

These are the Cartesian coordinates of a point with radius $`2+\cos\varphi`$ and angle $`12\varphi`$ modulo $`2\pi`$. The radius is strictly decreasing on the phase interval. Once it determines the coarse location accurately enough, the angle can recover the fine phase without choosing the wrong turn.

The total per-block phase cost is exactly thirteen calls: one on the coarse and twelve on the fine register. Using two logical qubits here means that repeated calls can be made sequentially; separate physical qubits in coherent GHZ superpositions offer the corresponding parallel realization.

## Turn these coordinates into three probabilities

Neither $`A_1`$ nor $`A_2`$ is a probability by itself. Use the following three-effect measurement, with $`\eta=1/36`$:

```math
E_1=I/3+\eta A_1,\quad
E_2=I/3+\eta A_2,\quad
E_3=I/3-\eta(A_1+A_2).
```

The norms of both coordinate operators are at most 3, and the norm of their sum is at most 6. Thus each effect is positive: the smallest eigenvalue of the first two is at least $`1/3-3/36`$, and that of the third is at least $`1/3-6/36`$. The three effects sum to identity, so this is one genuine three-outcome POVM. It returns just one label per trial, not two quadrature values or a separate setting identifier.

A direct implementation can use just private random choices and Pauli measurements. For each of the two coordinate operators, choose its term with coefficient 2 with probability 1/9 and its term with coefficient 1 with probability 1/18. Return its coordinate's label on a positive sign and label 3 on a negative sign. Also return each of labels 1 and 2 directly with probability 1/4, and return label 3 directly with probability 1/6. These options have total probability one, reproduce the effects above, and retain every trial.

Its first two probabilities are $`q_1=1/3+x_1/36`$ and $`q_2=1/3+x_2/36`$; normalization fixes the last one.

For the two previously ambiguous phases, cosine of the fine phase is one and sine is zero. The coarse cosine is different:

| Phase | Radius | First probability | Second probability |
|---|---|---|---|
| $`\pi/6`$ | $`2+\sqrt3/2`$ | $`1/3+(2+\sqrt3/2)/36`$ | $`1/3`$ |
| $`\pi/3`$ | $`2+1/2`$ | $`1/3+(2+1/2)/36`$ | $`1/3`$ |

The first probabilities differ by $`(\sqrt3-1)/72`$. The new fixed experiment distinguishes the two phases even though its fine register alone did not.

## Why repetitions still matter

The provided data are $`R`$ independent labels drawn from these three probabilities. From their frequencies, estimate the two coordinates by the inverse affine map. Their sampling errors are of order $`1/\sqrt R`$. Nearby turns of the curve at a higher amplification frequency are separated radially by order the inverse frequency: choosing the correct turn reliably therefore takes many repetitions.

The general three-outcome construction increases the fine frequency to order $`n`$, maintaining a fixed coarse call and a positive radius. At fixed $`K=3`$, the theorem shows that repetition order $`n^2\log n`$ is both sufficient and necessary to attain worst-case MSE of order $`1/(n^2R)`$ (with different constants allowed). The logarithm is needed to suppress rare wrong-turn errors enough for this worst-case squared-error target; simply obtaining a locally steep response is not sufficient.

This finite example demonstrates the coordinate and measurement mechanism. It does not itself establish the asymptotic theorem. For the nested construction at any fixed alphabet size and its performance guarantee, see the [construction](../science/construction.md); see the [converse](../science/converse.md) for why improving the POVM or internal circuit cannot remove the threshold under the same interface.

## What if the detector confuses two labels?

In the same ideal-call example suppose a calibrated detector flips labels 1 and 3 with probability $`p`$, leaving 2 unchanged. The first visible probability is $`(1-p)q_1+p q_3`$. Since both endpoints have the same second probability, the first visible difference is

```math
(1-2p)(\sqrt3-1)/72.
```

At $`p=1/4`$ the separation halves. At $`p=1/2`$ the two displayed endpoint laws coincide completely. The fixed experiment then fails on these two phases no matter how often it is repeated. An optimized sensor can still use the detector’s two distinct columns and attain risk of order $`1/R`$. This is the [rank-two case](../science/noisy_readout.md#why-rank-is-the-relevant-dimension).

## Three labels with a fixed repetition budget

Return to three ideal labels and ideal phase calls. Let $`R`$ grow and compare experiments designed for different numbers of calls. The [minimax theorem](../science/risk.md) gives the better precision achievable with an optimally designed shot at each budget. Its two lower bounds are

```math
\frac1{n^2R}
\quad\text{and}\quad
\frac{1+\log_+(R/n)}{R^2}
```

up to fixed factors, where $`\log_+(x)=\max(0,\log x)`$. At $`n=\lfloor R^{2/3}\rfloor`$ the first is of order $`R^{-7/3}`$. The second is larger, of order $`(\log R)/R^2`$. The count record and the need to identify turns now set the error. Increasing to $`n=R`$ removes this logarithmic factor. Taking still more calls cannot improve the order $`R^{-2}`$.

The spiral above explains the need for separation. Reaching the final precision also requires changing the design. The [unequally spaced curve](../science/separated_curve.md) leaves extra room between parts associated with distant phases, while allowing portions associated with nearby phases to pass closer together.
