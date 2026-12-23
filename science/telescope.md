# When a small erasure risk changes the best encoder

Take two qutrit inputs and a qubit memory. In the [Haar comparison](bounded-memory.md#one-qubit-memory), one encoder maximizes both the survival score and the overall score for every survival probability from $`73/121`$ to one. In the [limiting telescope experiment](https://github.com/GoGoKo699/Quantum-Superresolution-Memory/blob/ecb83839fa42a18668131d60d31b839b9b8e3548/science/reduction.md), **every positive erasure risk makes a survival-optimal encoder suboptimal**. The difference comes from the input ensemble. The memory size, classical access and flag timing agree.

## The matched comparison

Write $`\eta`$ for survival probability to reserve $`p`$ for a ket. Alice processes the entire first input and passes a classical record and at most one qubit. Only then does an independent erasure occur. Bob gets the flag and the second input. He has no access to an erased qubit or its environment. There is no shared entanglement, quantum bypass, feedback or postselection.

In the Haar test, Alice receives a uniformly oriented pure state. Bob receives the same state or a uniformly random orthogonal state with equal probabilities. In the telescope test, decide narrow for $`zz`$ and wide for either $`pp`$ or $`mm`$, with respective preparation probabilities $`1/2,1/4,1/4`$. Juxtaposition denotes tensor product. One hidden sign persists across both halves. Set

```math
g=e^{-9/32},\quad z=(1,0,0),\quad
p,m=\left(g,\frac{1-g^2}{\sqrt2},\ \pm\sqrt{\frac{1-g^4}{2}}\right).
```

Let $`S,F`$ be success probabilities conditional on survival and erasure, including all record weights. Let $`C`$ be optimal success with only a classical record, $`S_*`$ the largest survival score and $`F_*`$ the best fallback subject to $`S=S_*`$. For any random choice between classical strategies and survival-optimal strategies before the flag, the score is at most

```math
\max\{C,\ \eta S_*+(1-\eta)F_*\}.
```

Even telling Bob the random choice only gives a convex combination of these bounds. Optimizing the two flags with unrelated first instruments would let Alice use information that arrives too late.

## Where symmetry enters

[Single-Kraus refinement](optimal-instrument.md) applies to both tests. Alice may reveal which map $`K`$ was used within each outcome. This preserves the qubit budget and Bob can ignore that label. Every refined effect $`M=K^\dagger K`$ has rank at most two. For the Haar source, simultaneous unitary invariance of the swap contrast makes its orientation immaterial. The [bounded-memory proof](bounded-memory.md) gives the transition by optimizing effect eigenvalues. At high survival the three effects $`(I-|j\rangle\langle j|)/2`$ for an orthonormal basis achieve $`(S,F)=(11/16,9/16)`$.

For the telescope, write $`\Pi(a)=aa^\dagger`$ and $`(c_z,c_p,c_m)=(1/2,-1/4,-1/4)`$. The two record contrasts are

```math
H_K=\sum_a c_a\Pi(Ka\otimes a),\qquad
L_K=\sum_a c_a\|Ka\|^2\Pi(a).
```

Bob guesses narrow on the positive spectral subspace of the available contrast. The sum over records of its positive eigenvalues gives the gain over always guessing wide. Here changing the basis of the same three effects changes both scores. In the displayed ket coordinates they give approximately $`(0.863776,0.801553)`$, and in the discrete Fourier basis they give $`(0.855038,0.774676)`$. Their eigenvalues alone cannot determine the branch scores.

## What survival optimality permits

[Quantum-Superresolution-Memory](https://github.com/GoGoKo699/Quantum-Superresolution-Memory) gives the [classical certificate](https://github.com/GoGoKo699/Quantum-Superresolution-Memory/blob/ecb83839fa42a18668131d60d31b839b9b8e3548/science/certificate.md) and the [sharp fallback proof and attaining effects](https://github.com/GoGoKo699/Quantum-Superresolution-Memory/blob/ecb83839fa42a18668131d60d31b839b9b8e3548/science/flagged-erasure.md). The resulting telescope bounds are

```math
\begin{gathered}
C\lt0.871139174,\quad S_*=0.875485178349\ldots,\\
0.843142646022295828\lt F_*\lt0.843142646022295830.
\end{gathered}
```

Here is how the fallback proof keeps all survival-optimal instruments in the comparison. Write $`v=(p+m)/2`$, $`r=(p-m)/2`$, $`A=\|v\|^2`$, $`B=\|r\|^2`$, $`J=1+A^2+B^2`$ and $`k=2g^2/(J+\sqrt{J^2-4g^4})`$. With $`Z=zz`$, $`E=vv+rr`$, $`O=vr+rv`$, twice the weighted joint contrast is $`\Pi(Z)-\Pi(E)-\Pi(O)`$. Its positive direction is $`Z-kE`$. Its negative space is spanned by $`E-kZ`$ and $`O`$.

The joint Helstrom bound $`1-kg^2/2`$ is attainable with a qubit. Equality requires that each $`K\otimes I`$ preserve orthogonality between these positive and negative directions, almost everywhere for continuous records. Any overlap forces an error on at least one direction, with no cancellation across records. Conversely, orthogonality lets Bob separate the signs.

For $`T=[z\ v\ r]`$ and $`\mu=z^\dagger Mz`$, the real parts of the two overlap equations give

```math
\frac{\mathrm{Re}(T^\dagger M T)}{\mu}
=\begin{pmatrix}1&d&uy\\d&e&y\\uy&y&f\end{pmatrix},
\qquad u=k/g,\qquad d=g(1+Ae+Bf)/J.
```

A zero central weight forces the whole effect to vanish by positivity and the first overlap equation. Real parts preserve erasure likelihoods and positivity, although the rank may increase. Thus this relaxation includes complex instruments. With weights $`\mu`$, completeness fixes the means of $`e,f`$ to $`A,B`$. The normalized likelihoods on $`z,p,m`$ are $`1,e+f+2y,e+f-2y`$. Positivity implies

```math
e\ge d^2,\qquad y^2\le ef,\qquad
(1-2ud+u^2e)y^2\le f(e-d^2).
```

The sharp proof uses these inequalities to bound the largest eigenvalue of $`2L_K/\mu`$ by an affine function of $`e,f`$. A polynomial certificate covers the feasible region, including the point where the last multiplier vanishes. The mean of the affine bound is fixed. Equality occurs at three types of effects. Splitting one type into opposite signs of $`y`$ yields four effects with ranks $`1,2,2,2`$ that sum to the identity. The associated Kraus maps preserve orthogonality of the sign spaces. This attains the bound within the physical memory budget.

## Giving up a little survival accuracy

At $`\eta=0.9`$ take the following isometry, with rows grouped as $`1\mid 23\mid 4\mid 5`$.

```math
D=\begin{pmatrix}
18&-8&0\\6&10&0\\0&0&16\\4&11&9\\4&11&-9
\end{pmatrix},\qquad Q=D(D^T D)^{-1/2}.
```

Each group is one map. The second group outputs a coherent qubit. Recording the row inside this group would destroy the required coherence. The other groups can send a fixed qubit state. Because $`Q^TQ=I`$, every trial is included.

| Telescope instrument | Survival | Erasure | Total at 90% |
| --- | ---: | ---: | ---: |
| Best fallback at optimal survival | 0.875485178 | 0.843142646 | 0.872250925 |
| Five rows as given | 0.874850276 | 0.855404476 | 0.872905696 |
| Replace $`\pm9`$ by $`\pm37/4`$ before normalization | 0.874838260 | 0.855572637 | 0.872911697 |

The five original rows beat both benchmarks at $`\eta=0.81`$ and $`0.95`$, hence throughout that interval by affinity. To reach arbitrarily high survival, start from the four attaining records. The first two may be written

```math
K_0T=\sqrt{\mu_0}(1,t_0,0),\qquad
K_1T=\sqrt{\mu_1}\begin{pmatrix}1&t_1&0\\0&0&\sqrt{f_1}\end{pmatrix}.
```

Here $`t_i=\sqrt{e_i}`$. The rounded values are $`t_0=0.60336656`$, $`t_1=1.24745408`$, $`\mu_0=0.78859765`$ and $`\mu_1=0.16995100`$. Since $`d_1=t_1`$, the overlap condition gives $`f_1=(Jt_1/g-1-At_1^2)/B`$.

Before recording, replace their first rows $`x,y`$ by $`x\cos\theta+y\sin\theta`$ and $`y\cos\theta-x\sin\theta`$, respectively. This leaves completeness and output dimensions unchanged. With the original survival decoder fixed, its score is smooth and maximal at zero, so the survival cost is at most quadratic. On either changed record, let $`a`$ be its probability on $`z`$ and $`b`$ its common probability on $`p,m`$. Its erasure gain is

```math
\frac{a-Ab+\sqrt{(a-Ab)^2+4(A-g^2)ab}}4.
```

At zero angle these probability pairs are $`\mu_0(1,t_0^2)`$ and $`\mu_1(1,t_1^2+f_1)`$. They have velocities $`\pm2\sqrt{\mu_0\mu_1}(1,t_0 t_1)`$. Differentiating gives $`0.10607546\lt F'(0)\lt0.10607547`$. Thus a small positive rotation improves the survival-optimal line for each fixed $`\eta\lt1`$. From $`0.95`$ upward this line already exceeds the classical cap. Together the two constructions beat every benchmark mixture for **each** $`0.81\le\eta\lt1`$.

The exact noisy optimum and onset of strict improvement over both benchmarks remain open here. These statements concern one flagged erasure between the two limiting halves. They assume arbitrary processing inside each half and give no finite-photon or repeated-loss guarantee.

[Direct numerical checks](../verification/verify_telescope.py) · [Learning example](../learning/WATROUS_BRIDGE.md#when-the-first-record-changes-the-priors)
