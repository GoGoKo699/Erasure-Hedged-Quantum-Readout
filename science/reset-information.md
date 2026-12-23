# When can a memory reveal its own reset?

A fixed pure reset can preserve the full leading advantage of a perfect flag. A maximally mixed reset can destroy it. Even when the memory and an auxiliary output each look maximally mixed, correlations between them can reveal a reset. A binary decision problem on the output distinguishes these cases.

## Model and result

Keep the [two arrivals, Haar orientation and equal priors](model.md). Alice has a persistent classical record and sends one qudit of dimension $`d`$ through a memory. On survival the device returns that qudit and a fixed side state $`\sigma`$. On reset it discards the input and delivers a fixed joint state $`\Omega`$ of the memory qudit and side register. Its channel is

```math
\mathcal M(Z)=pZ\otimes\sigma+(1-p)\mathrm{Tr}(Z)\Omega .
```

The states are known and can depend on dimension. The side register may have any finite dimension. It is supplied by the device only at the output. Alice has no input to it. Bob can measure it jointly with the returned memory and fresh specimen using Alice's record. Every trial counts.

Write $`P_M`$ for optimal success and $`P_F`$ for optimal success with an extra perfect branch flag. With the flag, the side state on survival and the entire fixed reset output can be discarded without loss. Thus $`P_F`$ is exactly the [flagged optimum](optimal-instrument.md). Put

```math
C=\frac{I_d}{d}\otimes\sigma,\qquad
e=1-\frac12\lVert C-\Omega\rVert_1 .
```

The quantity $`e`$ is the minimum **sum of conditional errors** for distinguishing a surviving maximally mixed input from a reset. Equivalently it is twice the equal-prior Helstrom error. Weighting the two errors by the actual survival and reset probabilities would make the always-reset rule look accurate whenever survival is rare.

**Theorem.** Fix $`\alpha\gt1`$ and put $`p=\alpha/d`$. For all sufficiently large dimensions,

```math
c_\alpha e\ \le\ d(P_F-P_M)\ \le\ C_\alpha e ,
```

where the two positive constants and the dimension threshold depend only on $`\alpha`$. This compares finite-dimensional optima without an additive error. In particular, the [flagged limiting scaled bias](threshold-and-scaling.md) of $`(\alpha+1/\alpha)/4`$ is attained in the limit precisely when $`e\to0`$. For fixed $`0\le\alpha\le1`$ a sharp measurement already gives the flagged limiting coefficient.

### Three reset mechanisms

* **No side register.** For reset eigenvalues $`w_i`$, the error sum is $`\sum_i\min(w_i,1/d)`$. This vanishes asymptotically exactly when a subspace of dimension $`o(d)`$ carries reset probability tending to one. For necessity take the eigenvectors with $`w_i\ge1/d`$. For sufficiency test membership in the proposed subspace. A pure reset has $`e=1/d`$.
* **Maximally mixed reset without a side register.** Here $`e=1`$. At $`\alpha=2`$ the [unflagged solution](unflagged-memory.md) gives limiting scaled bias $`1/2`$, compared with $`5/8`$ with a flag.
* **Identical marginals.** Take $`\sigma=I_d/d`$ and reset to a maximally entangled pair on two qudits. Both marginals agree with those of $`C`$. A test for the joint pure state gives $`e=1/d^2`$, optimal by direct diagonalization. The loss in success probability is of order $`d^{-3}`$. Taking the product of the same reset marginals instead gives $`e=1`$.

## The branch comparison

Refine each classical outcome to a single Kraus operator and normalize its effect $`E`$ to trace one as in the [flagged proof](optimal-instrument.md). By polar decomposition and a common input basis rotation, use the diagonal representative $`\sqrt E`$. Apply the matching output rotation to the memory part of $`\Omega`$. This preserves $`e`$ since the memory part of $`C`$ is proportional to identity. The reset orientation can still affect the branch score.

Label the memory, side register and fresh input by $`M,S,B`$. Write $`W`$ for swap on $`MB`$ and $`H=\sqrt E\otimes I_B`$. Removing the common Haar denominator gives the weighted contrasts

```math
\begin{aligned}
A &= p[H(W-I/d)H]_{MB}\otimes\sigma_S,\\
D &= (1-p)\Omega_{MS}\otimes(E-I/d)_B .
\end{aligned}
```

Indeed reset traces out the first output of the filtered swap contrast. With a flag Bob tests each sign separately. Otherwise he tests the sign of the sum. The scores are

```math
J(E)=\lVert A\rVert_1+\lVert D\rVert_1,\qquad
J_M=\lVert A+D\rVert_1 .
```

Average scores with weights given by the original effect traces divided by $`d`$. Multiplying the average by $`d/[4(d^2-1)]`$ gives success above one half. Write $`J_*`$ for the maximum flagged score. We bound $`J_*-J_M`$ below on every branch and attain the reverse bound with one complete instrument.

## Stability of the flagged optimizer

Write $`x_i=dE_{ii}`$ and group entries according as they are below one or at least one. Let $`u`$ be the fraction of low coordinates and $`r`$ their total mass in $`E`$. Group averaging preserves the reset score and cannot reduce the survival score. The [large-dimension calculation](threshold-and-scaling.md) gives uniform convergence of grouped scores to

```math
\alpha\big(\sqrt{(1-u)(1-r)}+\sqrt{ur}\big)^2+2(u-r).
```

On $`0\le r\le u\le1`$ the unique maximizer has $`u=(1+1/\alpha)/2`$ and $`r=1-u`$. Indeed the squared term is at most $`1-(u-r)^2`$ with equality for a positive difference only when $`u+r=1`$. Rounding group sizes approaches the maximum. By compactness, for sufficiently large $`d`$ and sufficiently small $`J_*-J(E)`$, both groups have at least a fixed fraction of the coordinates. Their scaled means lie in compact subintervals of $`(0,1)`$ and $`(1,\infty)`$, respectively. A grouped optimizer thus has uniformly bounded scaled entries. All constants below may depend on $`\alpha`$.

We must control individual entries even when the deficit is much smaller than $`1/d`$. Within a group the gain on averaging is the sum over unordered pairs of the following slacks times $`\alpha/d^2`$, since averaging preserves the group sum.

```math
x+y-\sqrt{4xy+(x-y)^2/d^2}
\ \ge\ \frac{(1-d^{-2})(x-y)^2}{2(x+y)} .
```

Both sides vanish at the origin. Cross-group terms cannot decrease in aggregate by concavity. At fixed $`x`$, the right side is convex in $`y`$. In a group of size $`k`$ and mean $`m`$, sum over ordered pairs including the zero diagonal and apply Jensen's inequality. The internal gain is at least

```math
\frac{\alpha(1-d^{-2})k}{4d^2}
\sum_{i\text{ in group}}\frac{(x_i-m)^2}{x_i+m}.
```

Choose fixed intervals $`[b,1-b]`$ and $`[1+b,B_0]`$ containing the respective ranges of means strictly in their interiors, with $`b\gt0`$. Outside the appropriate interval each summand is bounded below by a positive constant. Let $`G`$ project onto the good coordinates in the two intervals and $`L`$ onto the good low ones. Since the total gain cannot exceed $`J_*-J(E)`$, we get

```math
\frac{d-\mathrm{rank}(G)}{d}=O(J_*-J(E)),\qquad
m_L=\mathrm{rank}(L)\ge c d
```

after reducing the allowed deficit if necessary.

## An explicit receiver

Use the [cyclic instrument](optimal-instrument.md) for a grouped flagged optimizer and store its classical outcome. Project the joint device output using the equal-prior Helstrom test for $`C`$ against $`\Omega`$. Then apply the indicated flagged decision measurement to the projected state and the fresh specimen. This sequence must pay for the disturbance from the first test.

For a Hermitian contrast $`X`$ let $`S_X`$ be its sign and $`Q`$ the projection for the correct branch. With $`R=I-Q`$, expand $`Q S_X Q`$. The two linear terms cost $`2\mathrm{Tr}(R|X|)`$ together. The quadratic term costs at most $`\mathrm{Tr}(R|X|)`$ since

```math
|\mathrm{Tr}(S_X R X R)|\le\lVert R X R\rVert_1
\le\mathrm{Tr}(R|X|).
```

The last step follows by splitting into positive and negative parts. The wrong decision block costs at most one more copy of this bound. On a grouped optimum the bound on $`dE`$ gives $`|A|\le C_1 C\otimes I_B/d`$ by the norm of the filtered swap. Also $`\mathrm{Tr}_B |D|\le2\Omega`$. Applying the estimate to the two contrasts with their respective correct projections bounds the score loss by a constant times the sum of the two errors. This gives the upper bound on the gap.

## Extracting a reset test from any successful comparison

Put $`\Delta=J_*-J_M`$. Only sufficiently small $`\Delta`$ needs attention since $`e\le1`$. We have $`J_*-J(E)\le\Delta`$, so the stability result applies. Let $`Y`$ be the positive spectral projector of $`A+D`$ and $`P`$ the positive spectral projector of $`H(W-I/d)H`$ extended by the identity on the side register. The latter is optimal on survival even when $`\sigma`$ is singular.

Testing with $`Y`$ loses at most $`\Delta`$ on either contrast separately because the two losses are nonnegative and sum to $`J(E)-J_M`$. In particular,

```math
2\mathrm{Tr}[(Y-P)^2|A|]\le\Delta,\qquad
2\mathrm{Tr}(Y D_-)\le\Delta ,
```

where $`D_-`$ denotes the positive magnitude of the negative part. The first left-hand side equals the survival loss. This follows by expanding the square and using $`P|A|=A_+`$. It uses both signs of the survival contrast.

On $`G_M\otimes G_B`$, all absolute eigenvalues of the survival operator before multiplication by $`p`$ are bounded below by a constant times $`1/d`$. For distinct good indices its exchange block has off-diagonal $`\sqrt{x_i x_j}/d`$ and diagonal entries $`-x_i/d^2,-x_j/d^2`$. Thus for large enough $`d`$ both squared coordinates of its positive eigenvector are at least $`1/4`$, uniformly over the fixed intervals. The diagonal singletons are positive. These invariant blocks and the definition of $`L`$ give

```math
|A|\ge \frac{c_1}{d^2}G_M\otimes\sigma_S\otimes G_B,
\qquad D_-\ge\frac{c_2}{d}\Omega\otimes L_B.
```

To obtain a test on just the device output, average the comparison with a hypothetical fresh register maximally mixed on the low subspace. Define

```math
\Phi(T)=\mathrm{Tr}_B[(I_{MS}\otimes L_B/m_L)T],
\qquad V=\Phi(Y),\quad K=\Phi(P).
```

The map is a unital completely positive average of compressions. The operator $`K`$ is diagonal in memory coordinates and scalar on the side register. Its good entries are at least $`1/4`$ by the block bound. Set $`C_G=(G_M/d)\otimes\sigma_S`$. The Schwarz inequality for the average yields

```math
\begin{aligned}
\mathrm{Tr}[C_G(V-K)^2]
&\le \mathrm{Tr}[(C_G\otimes L_B/m_L)(Y-P)^2]\\
&\le d\Delta/(2c_1m_L),\\
\mathrm{Tr}(\Omega V)&\le d\Delta/(2c_2m_L).
\end{aligned}
```

For the first inequality one can also apply the ordinary squared-norm inequality for an average to each compressed vector. The last two bounds use the lower bounds on the absolute survival contrast and the negative reset part.

Decide survival on the spectral subspace $`V\ge I/8`$. Its projection is at most $`8V`$, so the reset error is $`O(\Delta)`$. For a unit good eigenvector of $`K`$ of eigenvalue $`k\ge1/4`$, rejection probability is bounded by 64 times its expectation of $`(V-K)^2`$. Indeed each rejected spectral value of $`V`$ differs from $`k`$ by at least $`1/8`$. Sum on a common eigenbasis of $`C_G`$ and $`K`$, and add at most $`1-\mathrm{Tr}(C_G)=O(\Delta)`$ for the remaining coordinates. This argument never assumes that $`V`$ commutes with $`K`$ or that the two output states commute.

The extracted test gives $`e\le O(\Delta)`$ on every refined branch. Averaging and restoring the Haar normalization proves the lower bound. The comparison itself has forced a good test for a reset, even though Bob was asked only to compare the two specimens.

[Scientific account](README.md) · [Finite checks](../verification/README.md) · [Related work](../references/RELATED_WORK.md)
