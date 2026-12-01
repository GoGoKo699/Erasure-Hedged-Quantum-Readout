# Exact optimization and readout

We derive an optimal one-way instrument for the [state-comparison model](model.md). Let $`q=1-p`$ be the probability that Alice's output is erased. The constant $`d^2-1`$ in the difference of the averaged states is taken outside the optimization.

## Reduction to one effect spectrum

Refine every classical outcome to label an individual Kraus operator $`K_j`$. Bob may ignore the extra label, so this refinement can only improve performance. It leaves the retained system dimension unchanged. Once refined, the positive effects $`E_j=K_j^\dagger K_j`$ satisfy $`\sum_j E_j=I`$. Write $`t_j=\mathrm{Tr}E_j`$ and let $`e=(e_1,\ldots,e_d)`$ be the eigenvalues of $`E_j/t_j`$ for a nonzero effect. The entries of $`e`$ sum to one.

The polar decomposition of $`K_j`$ and the simultaneous unitary invariance of $`W-I/d`$ reduce the two branch trace norms to the diagonal effect with spectrum $`t_je`$. Bob can absorb the unitaries into his final measurement. The branch scores per unit trace of the effect are

```math
\begin{aligned}
S(e)&=1-\frac1d+\sum_{i\lt j}
        \sqrt{\frac{(e_i-e_j)^2}{d^2}+4e_ie_j},\\
F(e)&=\sum_{i=1}^d\left|e_i-\frac1d\right|.
\end{aligned}
```

For the survival branch, conjugate $`W-I/d`$ by $`\sqrt{\mathrm{diag}(e)}\otimes I`$. Each $`|ii\rangle`$ contributes $`(1-1/d)e_i`$. On the span of $`|ij\rangle,|ji\rangle`$, the block is

```math
\begin{pmatrix}
-e_i/d & \sqrt{e_ie_j}\\
\sqrt{e_ie_j} & -e_j/d
\end{pmatrix}.
```

Its determinant is nonpositive, so its trace norm equals its eigenvalue gap. For the erasure branch, tracing out the first system leaves $`\mathrm{diag}(e)-I/d`$. This follows from $`\mathrm{Tr}_A[(E\otimes I)W]=E`$.

The flag and outcome label are orthogonal classical records. The trace norm of the weighted difference adds over those records. With equal hypothesis priors, optimal final measurements give success probability

```math
\frac12+\frac{1}{4(d^2-1)}\sum_jt_j\bigl[pS(e^{(j)})+qF(e^{(j)})\bigr]
\;\le\;
\frac12+\frac{d}{4(d^2-1)}\max_e\bigl[pS(e)+qF(e)\bigr],
```

where $`\sum_jt_j=d`$. Every spectrum can attain this bound for its own score. Place it on the diagonal and cyclically shift the entries to define $`d`$ effects

```math
E_j=X^j\mathrm{diag}(e)X^{-j},
\qquad X|i\rangle=|i+1\bmod d\rangle,
\qquad j=0,\ldots,d-1.
```

Their sum is $`I`$ because $`\sum_i e_i=1`$. Each effect has the same score and trace one. Use the Kraus operators $`\sqrt{E_j}`$ and store the outcome $`j`$. Maximizing over all normalized spectra consequently gives the exact success probability over arbitrary instruments, including ones with more classical outcomes.

## Two eigenvalues suffice

For $`a,b\ge0`$, the pair term in $`S`$ can be written as

```math
\sqrt{(a+b)^2-(1-d^{-2})(a-b)^2}.
```

For $`a+b\gt 0`$, this is the perspective of the concave function $`z\mapsto\sqrt{1-(1-d^{-2})z^2}`$ on $`[-1,1]`$. It extends continuously to $`(0,0)`$ and is concave throughout the nonnegative quadrant. Thus $`S`$ is symmetric and concave. Averaging spectrum entries within the group at or above $`1/d`$, or within the group at or below $`1/d`$, leaves $`F`$ fixed and can only raise $`S`$. For $`p\gt 0`$, averaging unequal entries in one group strictly improves the objective because it strictly increases their mutual pair term at fixed pair sum. This proves the two-eigenvalue form. The uniform spectrum can be represented by any group size.

Let $`k`$ be the number of high entries, $`\ell=d-k`$ the number of low entries, and $`r`$ the total weight of the low group. The high and low values are $`(1-r)/k`$ and $`r/\ell`$, respectively, with $`0\le r\le\ell/d`$. Summing the equal-group and mixed-group contributions gives

```math
\begin{aligned}
S_k(r)&=1-\frac1d+(k-1)+(d-2k)r
          +\sqrt{(\ell/d-r)^2+4k\ell r(1-r)},\\
F_k(r)&=2(\ell/d-r),\\
P_*(d,p)&=\frac12+\frac{d}{4(d^2-1)}
  \max_{1\le k\le d-1}\;
  \max_{0\le r\le\ell/d}\;
     \bigl[pS_k(r)+qF_k(r)\bigr].
\end{aligned}
```

The continuous maximization is concave for each $`k`$ and the domain is closed. For $`p\gt 0`$, the mixed-group radical is strictly concave in $`r`$ for $`d\ge2`$, so testing its stationary point and the interval endpoints determines the optimum. Directly maximizing the convex-weighted branch scores retains the rate of every outcome, including erased attempts.

## The two decoding settings

Use a maximizing spectrum in the cyclic instrument above. The classical outcome requires $`\lceil\log_2d\rceil`$ bits.

- **Erased memory.** Bob compares his system against the high and low eigenspaces of $`E_j`$. The sign of $`E_j-I/d`$ determines the guess. Any zero block can be assigned either hypothesis.
- **Surviving memory.** Bob measures the sign of the filtered swap operator. The vectors $`|ii\rangle`$ and each span of $`|ij\rangle,|ji\rangle`$ are invariant. The equal-eigenvalue blocks use the symmetric and antisymmetric combinations. All mixed-eigenvalue blocks use the same pair of eigenvectors up to the ordering of the high and low basis labels.

[Model](model.md) · [Qubit solution, sharp threshold and scaling](threshold-and-scaling.md)
