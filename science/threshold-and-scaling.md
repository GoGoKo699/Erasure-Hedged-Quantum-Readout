# The survival threshold and the large-dimension limit

Let $`p`$ be the survival probability, $`q=1-p`$, and $`P_*(d,p)`$ the optimal success probability in the [state-comparison model](model.md). The [exact instrument](optimal-instrument.md) reduces the problem to high and low spectral groups of size $`k`$ and $`\ell=d-k`$, with total low-group weight $`r\in[0,\ell/d]`$.

## A sharp threshold at finite dimension

A rank-one effect has branch scores

```math
S_1(0)=F_1(0)=2(d-1)/d.
```

Its score is independent of $`p`$. The cyclic instrument built from this spectrum is a basis measurement. To compare it with any candidate spectrum, define $`\Delta=(k-1)/d+r`$ and note that $`F_1(0)-F_k(r)=2\Delta`$. We claim

```math
S_k(r)-S_1(0)\le 3(d-1)\Delta .
```

To check the inequality, subtract the linear terms from the stated formula for $`S_k(r)`$. The result is the comparison of its radical with $`A+Cr`$, where

```math
A=\frac{\ell+2(d-1)(k-1)}{d},
\qquad C=2d+2k-3.
```

Both sides are nonnegative. The difference of their squares has constant coefficient $`A^2-(\ell/d)^2`$ and quadratic coefficient $`C^2-1+4k\ell`$, both nonnegative. Its linear coefficient satisfies

```math
2AC+2\ell/d-4k\ell
\;\ge\;\frac{2\ell}{d}(2d-2)(k-1)\;\ge\;0,
```

using $`A\ge(2k-1)\ell/d`$ and $`C\ge2d-1`$. This proves the upper bound over the full interval. The corresponding score improvement over the rank-one instrument is at most $`[3p(d-1)-2q]\Delta`$. The rank-one instrument is therefore optimal when $`p\le 2/(3d-1)`$.

For the converse, take $`k=1`$ and differentiate the objective at $`r=0`$. The survival score has right derivative $`3(d-1)`$ and the erasure score has derivative $`-2`$. Above the proposed threshold, a small positive $`r`$ strictly increases the objective. Thus

```math
p_{\mathrm{c}}(d)=\frac{2}{3d-1},
\qquad
P_*(d,p)=\frac12+\frac{1}{2(d+1)}
\quad\text{for }0\le p\le p_{\mathrm{c}}(d).
```

## When the retained state must be weakly measured

At the endpoint $`r=0`$, the spectrum is flat on a rank-$`k`$ subspace and zero on its complement. Its objective is

```math
p\,(k+1)\frac{d-1}{d}+2q\frac{d-k}{d}.
```

If its slope in $`k`$ is negative, the rank-one endpoint is best among these endpoints. Once $`p\gt p_{\mathrm{c}}(d)`$ it is strictly suboptimal. If the slope is nonnegative, then $`p(d-1)\ge2q`$. At every endpoint $`r=0`$, the right derivative of the objective is $`p(d-1)(2k+1)-2q\gt 0`$, so these endpoints are again suboptimal. At the other endpoint $`r=\ell/d`$, the spectrum is uniform and $`S_k`$ has zero derivative. For $`p\lt 1`$, decreasing $`r`$ raises the erasure score to first order. Uniform retention is therefore suboptimal in this range.

For $`p_{\mathrm{c}}(d)\lt p\lt 1`$, the optimal spectrum is an interior point for at least one $`k`$ and has full rank with two distinct eigenvalues. The strict averaging argument for $`S`$ implies this form for every normalized spectrum used in an optimal fine-grained instrument. In particular, a classical mixture of projective instruments and direct storage cannot attain the optimum.

The best success probability over projective instruments and direct storage, including their randomized mixtures, is

```math
P_{\mathrm{baseline}}(d,p)
=\frac12+\max\left\{\frac{1}{2(d+1)},\frac p4\right\}.
```

Each normalized projective effect has a flat spectrum on its support. The objective for such effects is affine in their support rank, including rank $`d`$ for direct storage, so its maximum occurs at rank one or rank $`d`$. Randomization averages the success probabilities of its components. Both endpoints are attainable.

## Closed form for a qubit memory

For $`d=2`$ the effects can be chosen as $`E_\pm=(I\pm tZ)/2`$, with $`0\le t\le1`$ and $`Z=\mathrm{diag}(1,-1)`$. The normalized effect spectrum has entries $`(1+t)/2`$ and $`(1-t)/2`$. Its scores are $`S=\frac12+\frac12\sqrt{4-3t^2}`$ and $`F=t`$. Maximizing over $`t`$ gives

```math
t_*=
\begin{cases}
1, & 0\le p\le 2/5,\\
\dfrac{4(1-p)}{\sqrt{9p^2+12(1-p)^2}}, & 2/5\lt p\le1,
\end{cases}
```

```math
P_*(2,p)=
\begin{cases}
\dfrac23, & 0\le p\le 2/5,\\
\dfrac12+\dfrac p{12}
  +\dfrac16\sqrt{p^2+\dfrac43(1-p)^2}, & 2/5\lt p\le1.
\end{cases}
```

## Survival probability inversely proportional to dimension

Let $`p=\alpha/d`$ for a fixed $`\alpha\ge0`$ and take $`d\to\infty`$. Write $`u=\ell/d`$ and $`x=u-r`$. Uniformly over feasible $`k,r`$, the erasure score is $`2x`$ and

```math
\frac{S_k(r)}{d}
=\left(\sqrt{(1-u)(1-r)}+\sqrt{ur}\right)^2+O(d^{-1}).
```

Indeed, the contribution of $`(u-r)^2`$ inside the radical divided by $`d`$ is at most $`1/d`$ in absolute value. The remaining terms give the binary fidelity displayed above. Its value is at most $`1-x^2`$. To see this directly, set $`a=\sqrt{u(1-r)}`$ and $`b=\sqrt{r(1-u)}`$. The fidelity equals $`1-(a-b)^2`$, while $`x=(a-b)(a+b)`$ and $`a+b\le1`$ by Cauchy–Schwarz. Equality at a fixed $`x`$ is attainable at $`u=(1+x)/2`$ and $`r=(1-x)/2`$.

The limiting score is thus the maximum of $`\alpha(1-x^2)+2x`$ over $`0\le x\le1`$. The discrete condition on $`\ell/d`$ approaches the full interval. For an interior maximizer, choose $`\ell`$ by rounding $`du`$ and use the limiting value of $`r`$. When the limiting maximizer is at $`x=1`$, the rank-one measurement approaches it. The success bias satisfies

```math
\lim_{d\to\infty}d\left(P_*(d,\alpha/d)-\tfrac12\right)
=
\begin{cases}
\tfrac12, & 0\le\alpha\le1,\\
\tfrac14(\alpha+\alpha^{-1}), & \alpha\gt 1.
\end{cases}
```

The corresponding projective-and-storage limit is $`\max\{2,\alpha\}/4`$. At $`\alpha=2`$, the leading coefficient improves from $`1/2`$ to $`5/8`$, a 25% increase in the bias above random guessing. This is a statement about the specified single-pair protocol and its survival model.

[Model](model.md) · [Optimal instrument](optimal-instrument.md)

The [unflagged experiment](unflagged-memory.md) gives scaled bias $`1/2`$ for the same $`p=2/d`$ regime. Its exact optimum allows arbitrary instruments and charges every trial.
