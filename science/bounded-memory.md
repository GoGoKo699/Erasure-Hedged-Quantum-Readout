# Smaller quantum memories

The same comparison task allows a first input of dimension $`d\ge 2`$ and a memory of dimension $`m\le d`$. Only the memory and a classical outcome persist before the second input arrives. The encoder finishes before the memory erasure flag is available. This section finds the optimum for every $`(d,m,p)`$ and gives the range of survival probabilities in which a weak measurement is strictly better than every instrument with rank-flat effects. An effect is rank-flat if all its nonzero eigenvalues are equal.

## Exact optimum

The equal-prior hypotheses are that the second pure input is the first state again or a uniformly chosen orthogonal state. The first state is Haar distributed. Let $`p`$ be the memory survival probability and $`e=(e_1,\ldots,e_d)`$ the normalized eigenvalues of a nonzero Kraus effect. Define the survivor and erasure scores

```math
\begin{aligned}
S(e)&=1-\frac1d+\sum_{i\lt j}\sqrt{\frac{(e_i-e_j)^2}{d^2}+4e_ie_j},\\
F(e)&=\sum_i|e_i-1/d|.
\end{aligned}
```

The optimal success probability is

```math
P_{d,m}(p)=\frac12+\frac{d}{4(d^2-1)}
\max_{\substack{e_i\ge 0,\ \sum_i e_i=1\\ \#\{i:e_i\gt 0\}\le m}}
\big[pS(e)+(1-p)F(e)\big].
```

To see the rank restriction and its sufficiency, refine the encoding into single-Kraus branches and retain the refined classical outcomes. A branch is a map $`K:\mathbb C^d\to\mathbb C^m`$, so its effect $`K^\dagger K`$ has rank at most $`m`$. Its polar isometry preserves the survivor trace norm on its support. The two twirled input states differ by $`(\mathsf{Swap}-I/d)/(d^2-1)`$, so the survivor trace norm on a branch is the effect trace times $`S(e)/(d^2-1)`$. On erasure, the unnormalized difference on the second input is $`[K^\dagger K-\mathrm{Tr}(K^\dagger K)I/d]/(d^2-1)`$ in the common input basis, giving the corresponding $`F(e)`$. Summing the effect traces gives $`d`$. To attain the maximum, take the $`d`$ cyclic permutations of the diagonal effect with spectrum $`e`$. They sum to the identity. Each square root can be followed by an isometric embedding of its support into $`\mathbb C^m`$. Retain its cyclic index and use the Helstrom measurement after observing the erasure flag.

For the scalar version, fix the number $`k`$ of entries strictly above $`1/d`$, allowing entries at the boundary in either group when writing the closed domains below. Choose a support of size $`m`$ that contains all nonzero entries and write $`\ell=m-k`$. The square-root summand is concave in its two nonnegative arguments since it is $`\sqrt{(x+y)^2-(1-d^{-2})(x-y)^2}`$. Thus $`S`$ is symmetric and concave. Averaging the high entries and averaging the $`\ell`$ remaining support entries separately raises $`S`$ while leaving $`F`$ fixed. Coordinates outside the chosen support stay zero. For $`1\le k\lt m`$ the resulting family is

```math
e=\left(\underbrace{\frac{1-r}{k},\ldots,\frac{1-r}{k}}_{k},
\underbrace{\frac{r}{\ell},\ldots,\frac{r}{\ell}}_{\ell},
\underbrace{0,\ldots,0}_{d-m}\right),\qquad 0\le r\le \frac\ell d.
```

The uniform spectrum when $`m=d`$ lies at the right endpoint of each family. If all $`m`$ allowed entries are high, averaging gives the rank-$`m`$ flat spectrum. Substitution gives

```math
\begin{aligned}
S_{k}(r)&=1+\frac{d-m-1}{d}+(k-1)+(m-2k)r
+\sqrt{\left(\frac\ell d-\frac{m}{d}r\right)^2+4k\ell r(1-r)},\\
F_{k}(r)&=2(1-k/d-r).
\end{aligned}
```

It therefore suffices to take the maximum over $`m-1`$ concave scalar optimizations and the rank-$`m`$ flat spectrum. Write $`S_j^{\mathrm{flat}}=(d-1)(j+1)/d`$ and $`F_j^{\mathrm{flat}}=2(1-j/d)`$ for the scores of the rank-$`j`$ flat spectrum. For $`k\lt m`$, the left endpoint of family $`k`$ is the rank-$`k`$ flat spectrum. When $`m=d`$, the expression reduces to the equal-dimension optimum. For $`m=1`$, the feasible spectra are rank one and the probability is $`1/2+1/[2(d+1)]`$ for every $`p`$.

## Onset of a weak-measurement advantage

For $`2\le m\le d`$, define

```math
R=\frac{(d-1)(2d+m)}{d},\qquad
p_{\mathrm c}(d,m)=\frac{2}{R+2}=\frac{2d}{2d^2+m(d-1)}.
```

For $`p\le p_{\mathrm c}`$, rank-one classical encoding is globally optimal. For $`p\gt p_{\mathrm c}`$, some weak encoding strictly improves on that classical strategy. Indeed, all feasible spectra satisfy

```math
S(e)-S_1^{\mathrm{flat}}\le \frac{R}{2}\big(F_1^{\mathrm{flat}}-F(e)\big).
```

For a rank-flat spectrum this follows directly from its scores. For the other spectra it suffices to prove it on the scalar families. Set $`\alpha=\ell/d`$, $`A=\alpha+(k-1)(R-d+1)/d`$ and $`C=R-m+2k=2d-m/d+2(k-1)`$. On family $`k`$, the required inequality is equivalent to

```math
\sqrt{(\alpha-mr/d)^2+4k\ell r(1-r)}\le A+Cr.
```

The right side is nonnegative. Upon squaring, the difference has nonnegative constant, linear and quadratic coefficients. For the constant and linear coefficients use $`A\ge k\alpha`$ and $`kC-(2kd-m/d)=(k-1)(2k-m/d)\ge0`$. For the quadratic coefficient, $`C^2-(m/d)^2+4k\ell\gt 0`$. This proves the bound. The rank-one family has $`S_1'(0)=R`$ and $`F_1'(0)=-2`$, so perturbing its left endpoint raises the objective exactly when $`p\gt 2/(R+2)`$. For the unrestricted memory dimension $`m=d`$, this recovers $`p_{\mathrm c}=2/(3d-1)`$.

## High-survival compression and the intermediate region

When $`2\le m\lt d`$, there is a second threshold $`p_{\mathrm h}(d,m)`$ strictly below one. Define the difference between each scalar family and the rank-$`m`$ flat point by

```math
\Delta F_k(r)=F_k(r)-F_m^{\mathrm{flat}}=2(\ell/d-r),\qquad
\Delta S_k(r)=S_m^{\mathrm{flat}}-S_k(r).
```

Then

```math
p_{\mathrm h}(d,m)=
\max_{\substack{1\le k\lt m\\0\le r\le \ell/d}}
\frac{\Delta F_k(r)}{\Delta F_k(r)+\Delta S_k(r)}.
```

The rank-$`m`$ flat spectrum uniquely maximizes $`S`$ up to permutations among spectra with at most $`m`$ nonzero entries. This follows by averaging its padded $`m`$ coordinates, with strict improvement whenever any two differ. For strictness, average a pair of distinct coordinates using their transposition. The square-root term for that pair increases strictly and the sum of the other terms cannot decrease by concavity. Each family $`k\lt m`$ has a low coordinate of value at most $`1/d\lt 1/m`$, so $`\Delta S_k`$ is strictly positive throughout its compact parameter interval. The ratio in the threshold formula is therefore continuous, has a maximum strictly below one, and is exactly the survival probability at which a given family point and the rank-$`m`$ flat point tie. This establishes optimality of flat rank-$`m`$ compression for $`p\ge p_{\mathrm h}`$.

Among rank-flat spectra, the objective is affine in the rank, so the largest score occurs at rank one or rank $`m`$. These two scores cross at $`p_*=2/(d+1)\gt p_{\mathrm c}`$. At $`p_*`$ the weak perturbation of the rank-one point strictly beats both endpoints. Consequently $`p_{\mathrm h}\gt p_*`$. For $`p_{\mathrm c}\lt p\lt p_{\mathrm h}`$ both endpoints are strictly beaten, hence so is every instrument with rank-flat effects and every randomized mixture of such instruments. Every maximizing spectrum in this interval has $`m`$ nonzero entries and two distinct positive eigenvalues. A spectrum with no positive entries below $`1/d`$ averages to a rank-flat point with the same $`F`$. A spectrum with positive low entries and unused support improves strictly by averaging a positive low entry with a zero in that support. Averaging within a high or low group is also strict whenever two of its entries differ.

When $`m=d`$, the high-survival threshold is $`p_{\mathrm h}=1`$. At the uniform point, $`S`$ is smooth and its directional derivative along the spectrum simplex vanishes by symmetry, whereas a nonuniform perturbation raises $`F`$ linearly. Thus for each $`p\lt 1`$ a weak perturbation strictly beats the uniform point. Above $`p_{\mathrm c}`$ the same weak-region conclusion holds until $`p=1`$.

### One-qubit memory

When $`m=2\lt d`$, set $`a=1-2/d`$, $`q=1-d^{-2}`$ and $`y=1-2r`$ in the sole scalar family. Then $`\Delta F_1=y-a`$ and $`\Delta S_1=1-\sqrt{1-qy^2}`$. The minimum of $`\Delta S_1/\Delta F_1`$ on $`a\lt y\le1`$ occurs at $`y=2a/(1+qa^2)`$. For this derivative calculation, let $`s=\sqrt{1-qy^2}`$. Stationarity gives $`s=1-qay`$, which has exactly the stated solution in the interval. The ratio diverges at the left endpoint and its derivative is positive at the right endpoint. Hence

```math
p_{\mathrm h}(d,2)=\frac{1-qa^2}{1-qa^2+2qa}.
```

Two qutrit inputs with one intervening qubit memory therefore have three phases separated by $`p_{\mathrm c}=3/11`$ and $`p_{\mathrm h}=73/121`$. The high-survival encoder uses three cyclic rank-two effects with both nonzero eigenvalues equal to $`1/2`$. A single projective partition into rank-two blocks is unavailable for dimension three.

The threshold uses the Haar symmetry of the hypotheses. The [telescope comparison](telescope.md) keeps both dimensions and the flag rule fixed and exhibits a source for which every positive loss probability changes the best encoder.
