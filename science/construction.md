# A fixed-measurement multiscale construction

The logarithmic repetition threshold is attainable without reporting the choice of scale, the choice of measurement basis, or any raw sensor outcomes. This section gives an explicit K-outcome experiment, an estimator, and its full query ledger. Its estimates are for fixed K and a fixed monotonic phase interval.

## Frequencies and a nested likelihood curve

Let $`d=K-1\geq 2`$. Work on a nonwrapping compact interval $`I`$ and choose a known offset $`\phi`$ such that $`f_1(\theta)=\cos(\theta-\phi)`$ is monotone with $`|f_1'(\theta)|\geq m_0>0`$ throughout $`I`$. For example, $`I=[\pi/6,\pi/3]`$ and $`\phi=0`$ work. For sufficiently large n, choose

```math
b=\left\lfloor (n/d)^{1/(d-1)}\right\rfloor\geq 2,
\qquad \nu_j=b^{j-1}\quad (1\leq j\leq d).
```

The total number of phase calls is $`n'=\sum_j\nu_j\leq d b^{d-1}\leq n`$ and $`\nu_d=\Theta_K(n)`$. Here and below all constants may depend on the fixed interval, its offset and K.

Set $`F_1(\theta)=(f_1(\theta))`$, $`B_1=1`$. For each $`j=2,\ldots,d`$ define $`r_j=B_{j-1}+1`$, $`B_j=r_j+B_{j-1}=2^j-1`$. Replace the first coordinate of $`F_{j-1}`$ by two coordinates, preserving all others:

```math
F_j(\theta)=\big((r_j+F_{j-1,1}(\theta))\cos(\nu_j\theta),
 (r_j+F_{j-1,1}(\theta))\sin(\nu_j\theta),
 F_{j-1,2}(\theta),\ldots,F_{j-1,j-1}(\theta)\big).
```

The radius of each circle lies between 1 and $`B_j`$. Every coordinate is bounded in magnitude by $`B_j`$. The fastest coordinate pair winds $`\nu_d`$ times per $`2\pi`$, but its radius preserves the previous scale; recursive radius extraction retains the monotonic coarse signal.

For example, K=3 uses the planar spiral-like curve

```math
F_2(\theta)=\big((2+\cos(\theta-\phi))\cos(b\theta),
 (2+\cos(\theta-\phi))\sin(b\theta)\big).
```

## Global inverse at the resolution of adjacent windings

Define the radius projection on the ambient j-dimensional Euclidean space by

```math
P_j(u,v,z)=\big(\sqrt{u^2+v^2}-r_j,z\big).
```

It is 1-Lipschitz: the reverse triangle inequality bounds the difference of the first coordinates, and the remaining coordinates are unchanged. Moreover $`P_j F_j=F_{j-1}`$. Consequently, if $`\delta=\|F_d(\theta)-F_d(\vartheta)\|_2`$, then

```math
\|F_j(\theta)-F_j(\vartheta)\|_2\leq\delta
\quad\text{for every }j\leq d.
```

Write $`C_0=\max(1/m_0,\pi/2)`$ and $`a=\min(1,\pi/(2C_0))`$. We prove the following global inverse lemma:

```math
\delta\leq a/b\quad\Longrightarrow\quad
|\theta-\vartheta|\leq C_0\delta/\nu_d.
```

The base is monotonicity: $`m_0|\theta-\vartheta|\leq |f_1(\theta)-f_1(\vartheta)|\leq\delta`$. Suppose the bound $`|\theta-\vartheta|\leq C_0\delta/\nu_{j-1}`$ holds. Then

```math
\nu_j|\theta-\vartheta|\leq bC_0\delta\leq\pi/2.
```

The squared distance of the two planar vectors at stage j, with radii R and S at least one and angle difference $`\Delta=\nu_j(\theta-\vartheta)`$, is

```math
(R-S)^2+4RS\sin^2(\Delta/2)\geq 4\sin^2(\Delta/2).
```

For $`|\Delta|\leq\pi`$, this gives $`\delta\geq 2|\Delta|/\pi`$, hence the same induction bound at stage j. The lemma follows. This is a statement about *every pair of phases in I*, not about a local chart selected using the true phase. In particular, the curve is injective, and moving substantially farther than $`1/\nu_d`$ cannot be confused with another winding within likelihood resolution $`a/b`$.

## Quantum implementation of the K outcomes

Supply d independent logical qubits in phase states. The j-th is

```math
|\chi_j(\theta)\rangle=\frac{|0\rangle+e^{i(\nu_j\theta-\phi_j)}|1\rangle}{\sqrt2},
\qquad \phi_1=\phi,\quad \phi_j=0\ (j>1).
```

This is not a free phase-power oracle. One implementation uses a single physical qubit with $`\nu_j`$ successive supplied elementary calls; another prepares a $`\nu_j`$-qubit GHZ state and uses the elementary phase gate on every constituent. The known offset on the first logical qubit costs one known phase gate (or none if $`\phi=0`$).

Define Hermitian operators $`A_{j,i}`$ for the j coordinates of $`F_j`$ on its j logical qubits. Start with $`A_{1,1}=X`$. At each stage set

```math
\begin{aligned}
 A_{j,1}&=(r_j I+A_{j-1,1})\otimes X,\\
 A_{j,2}&=(r_j I+A_{j-1,1})\otimes Y,\\
 A_{j,i+1}&=A_{j-1,i}\otimes I\qquad (2\leq i\leq j-1).
\end{aligned}
```

Product-state expectations of these operators are precisely the coordinates of $`F_j`$. The sum of absolute coefficients in each Pauli-string expansion, and thus the operator norm of each observable, is at most $`B_j`$ by induction.

Abbreviate $`A_i=A_{d,i}`$ and choose the fixed constant $`\lambda=1/(2KdB_d)`$. On the d logical probes the measurement effects are

```math
E_i=I/K+\lambda A_i\quad (1\leq i\leq d),\qquad
E_K=I/K-\lambda\sum_{i=1}^d A_i.
```

The effects sum to the identity, and the triangle inequality gives $`E_i\succeq I/(2K)`$ for every i, including K. Their outcome probabilities are

```math
q_i(\theta)=1/K+\lambda F_{d,i}(\theta),\qquad
q_K(\theta)=1/K-\lambda\sum_{i=1}^d F_{d,i}(\theta).
```

The same POVM is used on every shot. Its affine map from the d-dimensional curve is injective; no phase-dependent receiver settings, calibration at the unknown phase, or fine-branch side channel is required.

### A direct product-Pauli realization

No difficult collective POVM compiler is needed. Expand $`A_i=\sum_s c_{is}P_{is}`$ with Pauli strings $`P_{is}`$, and set $`L_i=\sum_s|c_{is}|\leq B_d`$. The following fixed, private random choice implements exactly the displayed effects:

1. With probability $`2\lambda |c_{is}|`$ choose term (i,s), measure its signed Pauli observable $`\mathrm{sgn}(c_{is})P_{is}`$, emit i on sign +1 and K on sign -1.
2. With probability $`1/K-\lambda L_i`$ emit label i directly, for each $`i\leq d`$.
3. With probability $`1/K-\lambda\sum_{i=1}^{d} L_i`$ emit label K directly.

All these probabilities are nonnegative and sum to 1. The contribution of the term branches to the probability of i is $`\lambda L_i+\lambda \langle A_i\rangle`$, so the direct labels supply the correct baseline. The common fallback label is K, not a discarded trial. The random choice and signs are erased from the delivered record. These rational probabilities can be sampled using fair private bits (exact variable-time sampling); such classical implementation costs depend only on the fixed K. No measurement basis or setting identifier is returned.

For a GHZ block, logical X is the product of physical X operators; logical Y can use Y on one constituent and X on the others. Both preserve the logical code subspace. A signed Pauli-string measurement is therefore realized by single-qubit Pauli measurements and multiplication of their classical signs. Internal signs may be recorded transiently, but only the single K-ary label is delivered.

## Uniform local Fisher information

The derivative obeys the exact recursion

```math
\|F_j'(\theta)\|_2^2=\|F_{j-1}'(\theta)\|_2^2+
\nu_j^2(r_j+F_{j-1,1}(\theta))^2.
```

It follows that $`\nu_d\leq\|F_d'(\theta)\|_2\leq C_K\nu_d`$ uniformly, since the final radius is at least 1 and all the radii are bounded by fixed K-dependent constants. The strictly positive effects imply $`q_i\geq 1/(2K)`$, and hence the classical Fisher information of one retained label satisfies

```math
\lambda^2\|F_d'(\theta)\|_2^2\leq
\sum_{i=1}^K \frac{q_i'(\theta)^2}{q_i(\theta)}\leq
2K\lambda^2(1+d)\|F_d'(\theta)\|_2^2.
```

In particular it is $`\Theta_K(n^2)`$ uniformly. The finite-sample bound below is stronger than the local Fisher calculation: it pays for distinguishing different windings, not only for estimation within a known winding.

## Statistical decoder and repetition cost

From R independent retained labels form empirical frequencies $`\widehat q_i`$ and

```math
\widehat F_i=(\widehat q_i-1/K)/\lambda,\quad i\leq d.
```

This estimate is unbiased, and $`\mathbb E\|\widehat F-F_d(\theta)\|_2^2\leq d/(4\lambda^2 R)`$. A union bound on the d scalar Hoeffding inequalities gives

```math
\Pr\{\|\widehat F-F_d(\theta)\|_2>t\}\leq
2d\exp(-2\lambda^2Rt^2/d).
```

Choose $`\widehat\theta`$ as a closest point on the known curve to $`\widehat F`$ (ties can go to the smallest phase). Compactness gives existence, and $`\|F_d(\widehat\theta)-F_d(\theta)\|_2\leq 2\|\widehat F-F_d(\theta)\|_2`$ since the true phase was available as a feasible point. On the event $`\|\widehat F-F_d(\theta)\|_2\leq a/(2b)`$, the global inverse lemma gives

```math
|\widehat\theta-\theta|\leq
2C_0\|\widehat F-F_d(\theta)\|_2/\nu_d.
```

On the complement, use the square of the fixed interval length as a loss bound. For positive constants $`C_1,C_2,c`$ independent of n and R, the worst-case risk is at most

```math
\frac{C_1}{n^2R}+C_2\exp(-cR/b^2).
```

For all sufficiently large n and $`R\geq C b^2\log n`$ with a sufficiently large fixed C, the second term is at most a constant times $`1/(n^2R)`$. Indeed, setting $`x=R/b^2`$, the expression $`n^2b^2x e^{-cx}`$ is uniformly bounded for $`x\geq C\log n`$ by monotonicity for large x and $`b\leq n`$. Since $`b^2=\Theta_K(n^{2/(K-2)})`$, this attains the stated threshold with global squared risk $`O_K(1/(n^2R))`$.

A finite classical decoder can instead minimize over a uniform grid with spacing at most $`1/(L\sqrt R)`$, where $`L=\sqrt{1+\sum_{j=2}^d\nu_j^2 B_j^2}`$ is a uniform Lipschitz bound on the final curve. This uses $`O_K(n\sqrt R)`$ curve evaluations and ensures fitted-curve distance at most twice the empirical error plus $`1/\sqrt R`$. For R above a larger constant times the same threshold, this extra term preserves the bound by using the inverse lemma with a smaller good-event margin. Computing each curve coordinate to $`O_K(1/\sqrt R)`$ absolute error and doing approximate grid minimization to that tolerance changes only constants. No classical-time optimality claim is made. The nearest-point or grid decoder does not need the erased measurement settings.

## Resource ledger and scope

| Item | Parallel GHZ implementation | Serial-query implementation |
| --- | --- | --- |
| Supplied oracle uses per shot | $`n'\leq n`$ elementary calls; pad to n if desired | Same; each probe receives exactly its assigned number of forward calls |
| Active physical probes | $`n'`$ GHZ constituents; n if padding all simultaneously | d qubits; padding can precede preparation of an existing probe |
| GHZ or probe preparation | d Hadamards and $`n'-d`$ CNOTs | d Hadamards, no entangling preparation gates |
| Known phase offset | At most one known one-qubit phase gate | Same |
| Pauli readout | At most $`2n'`$ basis-change gates and $`n'`$ local measurements | At most 2d basis-change gates and d local measurements |
| Forward query depth | One layer if n parallel calls are available | At most n sequential calls |
| Output per shot | One of exactly K possible labels | Same |
| Total charged calls | nR with padding | nR with padding |

The preparation uses the usual all-to-all star CNOT circuit for each GHZ; other connectivity can add routing overhead. Ancillary measurement settings require only fixed-K *classical* random choices and classical sign multiplication. A different detector setting is never shared with the decoder. Every shot uses the same rule and every shot contributes one label. Padding does not use a parameter-dependent operation: $`U_\theta|0\rangle=|0\rangle`$. Neither construction assumes a free powered oracle, QRAM, adaptive choices across shots, postselection, or reusable quantum memory between shots.

When K=2, a single logical probe at frequency one with a monotone $`X`$-measurement likelihood on the same band, followed by clipped inversion of its empirical frequency, gives the $`O(1/R)`$ benchmark. The extra queries may be padded. This does not achieve the per-shot Heisenberg prefactor for increasing n.

The constants can be large for large K because of the explicit positivity margin. The result fixes K before taking n and R large and does not establish the same scaling with growing K, on a full periodic circle, or under setting leakage or nonidentical shot experiments. For independent phase errors and calibrated readout confusion, the [noisy construction](noisy_readout.md#synthesizing-one-harmonic-despite-dephasing) reuses the curve and changes how its coordinates are measured.
