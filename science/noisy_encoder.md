# Encoding the curve with a bounded quantum readout

[Risk theorem](risk.md) · [Separated curve](separated_curve.md) · [Spin and Fourier checks](../verification/README.md)

This page gives the quantum step near the best precision available from the label counts. The experimenter knows the curve and its Fourier coefficients. The phase $`\theta`$ at which to evaluate it is unknown. A noisy phase measurement blurs the curve, so the task is to compensate for this blur while keeping the probabilities of the final label physical.

Keep $`X\le R^{1/8}`$ and the [notation of the theorem](risk.md#statement). Write $`F`$ for the curve of speed $`L`$ in the [geometric construction](separated_curve.md), and $`a=A\delta X^2`$. We prove the following statement for all sufficiently large $`R`$. **At most $`n`$ calls suffice to generate a private bounded vector $`V`$ such that**

```math
\sup_{\theta\in I}\|\mathbb E_\theta V-F(\theta)\|
\le C\delta .
```

The bound on $`\|V\|`$ can be taken independently of the large fixed separation constant $`A\ge1`$. This lets one fix the affine probability scale and the concentration exponent from the [one-label conversion](risk.md#near-the-count-limit) before choosing $`A`$.

## Resolution needed for the curve

Extend $`F`$ periodically over the unused part of the circle. Continue at each end along the outward tangent, slowing linearly to zero over angle $`c/L`$. Connect the two stopped positions by a line segment with smooth step parametrization $`3u^2-2u^3`$ over the remaining angle. The extension stays bounded and satisfies

```math
\|F'\|_\infty\le C L,\qquad
\mathrm{Lip}(F')\le C L^2/a .
```

The interval is fixed and $`L`$ grows uniformly in this regime for each fixed $`A`$. Take $`T=\lfloor\eta\min(D,S)\rfloor`$ with a sufficiently small fixed $`\eta\gt0`$. The useful estimates are

```math
\begin{aligned}
T&\asymp S/X,\qquad L\lesssim (\delta B)^{1-d},\\
\frac{L^2}{a T^2}&\lesssim \delta,\\
\frac{L}{M}&\lesssim R^{-3/8}\sqrt{\log(eR)}.
\end{aligned}
```

Indeed $`S=\delta^{-d}`$ and $`M\ge D/\sqrt{\log(eR)}`$. For the last estimate use $`X\le R^{1/8}`$. The first displayed inequality for $`L`$ drops a factor $`A^{1-d}\le1`$.

### Ideal calls

Use a charge basis $`|j\rangle`$ for $`0\le j\le n`$ realized by unary bit strings with $`j`$ ones. Prepare the sine state with coefficients

```math
c_j=\sqrt{\frac2{n+2}}\sin\frac{\pi(j+1)}{n+2}.
```

One call on each of the $`n`$ qubits imprints $`e^{ij\theta}`$. Measure the continuous covariant phase POVM with vector $`\sum_j e^{ijy}|j\rangle`$ and normalized measure $`dy/(2\pi)`$. The circular estimation error $`Y-\theta`$ on $`[-\pi,\pi]`$ is symmetric. Its mean cosine is $`\sum_{j=0}^{n-1}c_j c_{j+1}=\cos(\pi/(n+2))`$ by the sine addition formula. The mean squared circular error is $`O(n^{-2})`$ since $`u^2\le(\pi^2/2)(1-\cos u)`$ on that interval. Take $`V=F(Y)`$. The linear Taylor term averages to zero and the remaining bias is bounded by $`C L^2/(a n^2)=O(\delta)`$. The private outcome can be integrated into the final finite POVM directly.

### Noisy calls

First approximate $`F`$ by a trigonometric polynomial $`P`$ of degree at most $`T`$. Convolve with the nonnegative normalized Jackson kernel proportional to

```math
\left[\frac{\sin(hx/2)}{\sin(x/2)}\right]^4,
\qquad h=\lfloor T/2\rfloor+1 .
```

Its degree is $`2(h-1)`$. On $`[-\pi,\pi]`$ the unnormalized kernel is bounded above by $`C\min(h^4,|x|^{-4})`$ and below by $`c h^4`$ on $`|x|\le1/h`$. Splitting there gives normalization of order $`h^3`$ and normalized second moment $`O(h^{-2})`$. Symmetry and the derivative bounds imply

```math
\begin{aligned}
\|P-F\|_\infty&\le C L^2/(a T^2)\lesssim\delta,\\
\|P'\|_\infty&\le C L.
\end{aligned}
```

Also $`\|P\|_\infty\le\|F\|_\infty`$. We now realize $`P`$ in expectation. The important part is to control the sup norm of the statistic used before sampling the final label.

## A phase measurement with computable harmonics

Take $`0\lt\sigma\le1`$ and put

```math
p=\lfloor\min(n,\sigma^{-2})\rfloor,\qquad
b=\left\lfloor\frac{n-p+1}{p}\right\rfloor.
```

Thus $`b+1\asymp n/p`$, $`p\sqrt{b+1}\asymp M`$ and $`p\sigma^2\le1`$. We first treat $`b`$ larger than a fixed constant. The small-$`b`$ case is given below.

Prepare two independent registers.

- A uniform superposition of unary charges $`j=0,\ldots,p-1`$ on $`p-1`$ qubits. Apply one phase call to each. The resulting matrix at phase zero has entries $`e^{-\sigma^2|j-k|/2}/p`$, since exactly $`|j-k|`$ sites differ.
- A product of $`b`$ equatorial qubits, each using $`p`$ successive calls. At phase zero each output has state $`(I+v X_{\rm P})/2`$, where $`X_{\rm P}`$ is Pauli X and $`v=e^{-p\sigma^2/2}\ge e^{-1/2}`$. At general phase it is rotated through angle $`p\theta`$.

The total cost is $`p-1+bp\le n`$. All preparation and known rotations use no phase oracle.

### Spin resolution

Measure total spin $`j_{\rm spin}`$ on the second register. Put $`N=2j_{\rm spin}`$. The outcome probabilities are phase independent because the common rotation preserves total spin. Use the sectors with $`N\ge c_0 b`$, for example $`c_0=e^{-1/2}/2`$. Their probability $`p_{\rm use}`$ is bounded below by a positive constant. Indeed at zero phase the transverse spin has mean $`bv/2`$ and its restriction in a sector is at most $`N/2`$, so $`\mathbb E N\ge bv`$. On all other outcomes set $`V=0`$ and emit the corresponding baseline label. Every shot counts.

For clarity, the representation used here is the ordinary angular-momentum decomposition of $`b`$ spins. Collective Pauli rotations act on each spin-$`N/2`$ representation as on the symmetric subspace of $`N`$ qubits and trivially on its multiplicities. The product state at zero phase is proportional to $`\exp(2\mathrm{arctanh}(v)J_x)`$, where $`J_x`$ is the collective X spin. Consequently discarding the multiplicity space gives, after normalization, the restriction of

```math
\left(\frac{I+v X_{\rm P}}{1+v}\right)^{\otimes N}
```

to that symmetric subspace. Its Dicke basis is indexed by excitation number $`h=0,\ldots,N`$. A phase shift on the second register acts as multiplication by $`e^{iph\theta}`$ up to an overall phase in this sector. Spin resolution for mixed phase estimation is an established technique. See the [source comparison](../references/RELATED_WORK.md).

Write $`\rho_N`$ for the normalized spin matrix at phase zero. It is entrywise nonnegative. Define the diagonal sums

```math
\zeta^{(N)}_\ell=\sum_{h=0}^{N-\ell}
(\rho_N)_{h,h+\ell},\qquad 0\le\ell\le N ,
```

extended evenly and by zero outside the range. These are the Fourier coefficients of the canonical phase measurement on this spin. Write $`\zeta_\ell`$ for their conditional average over the used sectors.

### Two estimates on spin harmonics

Uniformly over the used sectors, and hence for their conditional average,

```math
\begin{aligned}
\zeta_0&=1,\qquad
|\zeta_{\ell+1}-\zeta_\ell|\le C/\sqrt b,\\
\zeta_\ell&\ge c\,e^{-C\ell^2/b}
\qquad (|\ell|\le c' b).
\end{aligned}
```

For the first estimate, let $`u=(1-v)/(1+v)`$. The eigenvalues in the X basis are proportional to $`u^k`$ for $`k`$ units below the maximal spin. Since $`u`$ is bounded away from one, $`\langle J_x\rangle\ge N/2-C`$. The adjacent X-spin matrix elements in the Dicke basis have magnitude $`\sqrt{(h+1)(N-h)}/2\le(N+1)/4`$. Entrywise positivity therefore gives $`\zeta^{(N)}_1\ge1-C/N`$. For a random canonical phase $`Y`$ the difference of successive characteristic coefficients has magnitude at most

```math
\sqrt{\mathbb E |e^{iY}-1|^2}
=\sqrt{2-2\zeta^{(N)}_1}
```

by Cauchy–Schwarz. This also covers the ends of the Fourier support.

For the lower estimate use a classical calculation on the unnormalized matrix. The single-site factor is a symmetric bit-flip transition matrix with flip probability $`q=v/(1+v)`$ bounded away from zero and one. Its tensor power restricted to the symmetric subspace has trace $`\sum_{k=0}^N u^k`$ between one and a uniform constant. Its Dicke entry from weight $`k`$ to $`k+\ell`$ equals

```math
\sqrt{\frac{\binom{N}{k}}{\binom{N}{k+\ell}}}\,
\Pr\{K_{\rm out}=k+\ell\mid K_{\rm in}=k\}.
```

Here the random variables are the output and input weights. The formula follows by summing the product transition probabilities over all strings in the two normalized equal-weight superpositions. For $`|k-N/2|\le\sqrt N`$ the prefactor is bounded below by a constant by the central binomial estimate. The output weight is the sum of independent binomials with sizes $`k,N-k`$ and parameters $`1-q,q`$. Its mean lies within $`\sqrt N`$ of the center.

For $`0\le\ell\le c''N`$ with sufficiently small fixed $`c''`$, take order $`\sqrt N`$ terms of the convolution whose first count is within $`\sqrt N`$ of its mean. The second count differs from its mean by at most $`\ell+3\sqrt N`$. Both count fractions lie in a fixed compact subinterval of $`(0,1)`$ for large enough $`N`$. Stirling's inequalities give, for a binomial of size $`s`$ and parameter $`w`$ on such an interior range,

```math
\Pr\{\mathrm{Bin}(s,w)=k'\}\ge
\frac c{\sqrt{s}}\exp\left(-C\frac{(k'-sw)^2}{s}\right).
```

Indeed the Bernoulli relative entropy in the Stirling exponent is bounded above by a constant times the squared displacement of the fraction from $`w`$ by Taylor's theorem. The selected summands are thus at least $`c N^{-1} e^{-C\ell^2/N}`$ each. Sum first over the convolution terms, then over the order $`\sqrt N`$ central input weights. Normalize by the bounded trace and use $`N\ge c_0 b`$. This proves the second estimate.

### The joint phase measurement

Condition on a used spin sector. The basis of the two registers has consecutive nondegenerate charges $`ph+j`$ with $`0\le h\le N`$ and $`0\le j\lt p`$. Use the same covariant phase POVM as for the sine state, indexed now by these charges. Average over the used sectors. For $`k=\ell p+s\ge0`$ with $`0\le s\lt p`$ write $`\gamma_k=\mathbb E[e^{ik(Y-\theta)}\mid\mathrm{use}]`$. The exact harmonic response is

```math
\begin{aligned}
\gamma_k={}&(1-s/p)e^{-\sigma^2s/2}\zeta_\ell\\
&+(s/p)e^{-\sigma^2(p-s)/2}\zeta_{\ell+1}.
\end{aligned}
```

The POVM integrates to the identity by Fourier orthogonality. The formula follows by summing entries separated by $`k`$ in total charge. Exactly $`p-s`$ choices of the lower charge digit advance the upper digit by $`\ell`$, and $`s`$ carry into the next upper digit. The first group changes the lower digit by $`s`$, the second by $`s-p`$. Negative frequencies extend evenly.

## Bounded inversion of the blur

We must invert this response on a polynomial with many harmonics without paying for the sum of the absolute values of all its Fourier coefficients. Write $`\gamma_k=H_k G_k`$, with $`H_k`$ defined by replacing both spin coefficients by one. These two factors admit different estimates.

**Periodic factor.** The sequence $`H_k`$ samples the one-periodic function with values

```math
H(x)=(1-x)e^{-\alpha x}+x e^{-\alpha(1-x)}
```

on $`[0,1]`$, at $`x=k/p`$ modulo one, with $`\alpha=p\sigma^2/2\le1/2`$. It is bounded below by $`e^{-1/2}`$. Its reciprocal is continuous periodic, with uniformly bounded second derivative away from the integer joins and bounded first derivative jumps. Two integrations by parts on the unit interval give Fourier coefficients of size $`O((1+|j|)^{-2})`$. Hence multiplication of the $`k`$-th Fourier coefficient by $`1/H_k`$ is a sum of translations through angles $`2\pi j/p`$ with absolutely summable weights of bounded total magnitude. Grouping equal translations leaves only $`p`$ shifts. This operation has uniformly bounded sup norm as a linear operator.

**Slowly varying factor.** The sequence $`G_k`$ is a convex interpolation of neighboring spin harmonics. Its weight on the second coefficient is $`x e^{-\alpha(1-x)}/H(x)`$, uniformly Lipschitz from zero to one. The two spin estimates, including the join between consecutive periods, give

```math
\begin{aligned}
G_0&=1,\qquad |G_{k+1}-G_k|\le C/M,\\
G_k&\ge c e^{-C k^2/M^2}\qquad (|k|\le c' n).
\end{aligned}
```

In the second line choose $`c'`$ small enough that both upper digits are within the proved spin range. The extra one in the carried digit changes only the constants.

Fix $`\varepsilon=1/32`$. Choose $`\eta`$ in the definition of $`T`$ small enough that $`2T\le c'n`$ and $`C(2T/M)^2\le\varepsilon\log(eR)`$. On $`|k|\le2T`$ the reciprocal of $`G_k`$ is bounded by $`C R^\varepsilon`$. The sequence $`u_k=1/G_k-1`$ satisfies

```math
\begin{aligned}
|u_{k+1}-u_k|&\le C R^{2\varepsilon}/M,\\
|u_k|&\le C R^{2\varepsilon}|k|/M,
\end{aligned}
```

for adjacent indices in range, using $`u_0=0`$. The smallness near frequency zero is essential.

### A kernel bound

If coefficients $`a_k`$ supported on $`|k|\le2t`$ have size at most $`U`$ and first differences at most $`V_0/t`$, for $`t\ge1`$, their trigonometric kernel has normalized integral of its absolute value at most $`C(U+V_0)`$. Apply Cauchy–Schwarz with weight $`1+t^2\sin^2(x/2)`$. Its reciprocal integrates to $`O(1/t)`$ by splitting at $`1/t`$. Parseval bounds the weighted square integral of the kernel by $`C t(U^2+V_0^2)`$, since multiplying by $`1-e^{ix}`$ takes first differences. By convolution the same constant bounds the Fourier multiplier on bounded functions.

### Inversion on the chosen curve

For completeness let $`\chi(x)`$ be even, one on $`|x|\le1`$, zero on $`|x|\ge2`$ and linear between. For dyadic $`t=1,2,4,\ldots`$ use the band cutoff

```math
\chi(k/t)-\chi(2k/t).
```

These cutoffs telescope to one at every nonzero integer $`|k|\le T`$ when taken through the first dyadic $`t\ge T`$. Multiply also by $`\chi(k/T)`$ so all bands end by $`2T`$. They have slopes $`O(1/t)`$, and each band is supported on $`t/2\le |k|\le2t`$.

The correction multiplier $`u_k`$ applied to $`P`$ on one band equals the multiplier $`u_k/(ik)`$ times that cutoff applied to $`P'`$. Set the zero-frequency multiplier to zero. On the band the size is $`O(R^{2\varepsilon}/M)`$ and first differences are $`O(R^{2\varepsilon}/(Mt))`$ by the bounds on $`u_k`$. The cutoffs vanish at the outer endpoints, so the same estimates hold after extension by zero. The kernel bound, summed over $`O_d(\log(eR))`$ bands because $`T\le S`$, gives total sup norm of the correction at most

```math
C R^{2\varepsilon}\log(eR)\,L/M=o(1).
```

Thus the polynomial obtained by dividing the coefficients of $`P`$ by $`G_k`$ stays bounded. Applying the bounded inverse for $`H_k`$ leaves a bounded real vector polynomial $`P_*`$. Real values follow from the real even multipliers. The bounds are independent of $`A`$ for sufficiently large $`R`$.

### When there are few complete probes

For $`b`$ below the fixed large cutoff, $`n\sigma^2`$ is bounded since $`n\lt(b+2)p`$. Instead prepare the uniform unary state on charges $`0,\ldots,n`$ and use exactly $`n`$ calls. Its canonical phase response is

```math
\gamma_k=(1-|k|/(n+1))e^{-\sigma^2|k|/2}
\qquad (|k|\le n).
```

For $`|k|\le n/2`$ the reciprocal is bounded and first differences are $`O(1/n)`$. Multiply that reciprocal by $`\chi(4k/n)`$ and extend by zero. The kernel bound gives a uniformly bounded operator. Since $`T\le n/4`$ for small $`\eta`$, this operator inverts the response on the entire polynomial. Set $`p_{\rm use}=1`$ in this case.

## The one-symbol experiment

For a used outcome take $`V=P_*(Y)/p_{\rm use}`$. All other outcomes give zero. By construction

```math
\mathbb E_\theta V
=\sum_{|k|\le T}\widehat P_*(k)\gamma_k e^{ik\theta}
=P(\theta).
```

The bounded norm and the approximation to $`F`$ give the desired conclusion. There is no postselection. The [one-label conversion and decoder](risk.md#near-the-count-limit) use the same stochastic rule in every shot.

The group measurement can use a finite equally spaced phase grid with more points than the maximum charge span plus $`T`$. This integrates the POVM and the polynomial-weighted outcome probabilities exactly by discrete Fourier orthogonality. All state preparations, spin decompositions, phase measurements and classical tables are parameter independent apart from the charged calls. The Schur transformation and the final readout may require substantial coherent control. The theorem counts phase calls and repetitions, with ideal auxiliary operations and known real calibration. It gives no gate complexity or finite-precision hardware guarantee.

[Return to the full risk proof](risk.md) · [Check the harmonic response](../verification/README.md)
