# State comparison through an unflagged memory

The [flagged experiment](model.md) tells the receiver whether a stored qudit survives. Here the memory acts on the same qudit with the same retention probability p, and its output is always a qudit. With probability 1 minus p it replaces the stored state by the maximally mixed state. The replacement event is hidden. Alice's noiseless classical outcome is still available, and Bob decides from that outcome, the memory output, and the second input. The source, timing, dimensions, and restrictions on other resources are those of the full-dimensional flagged model.

```math
\mathcal D_p(A)=p A+(1-p)\operatorname{Tr}(A)\frac{I}{d}.
```

The optimal success probability over all encoders and decoders equals the better of two tests in every dimension d at least two. The first measures the first qudit sharply and retains the outcome. The second stores the first qudit untouched and applies the swap measurement after the second arrives.

```math
U(d,p)=B(d,p)=\tfrac12+\max\bigl\{\tfrac{1}{2(d+1)},\tfrac p4\bigr\}.
```

At p of order 1/d this gives

```math
\lim_{d\to\infty}d\bigl[U(d,\alpha/d)-\tfrac12\bigr]
=\tfrac14\max\{2,\alpha\}\qquad(\alpha\ge0\text{ fixed}).
```

At p equal to 2/d the flagged experiment has [limiting scaled bias](threshold-and-scaling.md#survival-probability-inversely-proportional-to-dimension) 5/8, compared with 1/2 under unflagged replacement. These coefficients use equal priors and every trial.

## Exact optimization over all instruments

Remove the factor d² minus one from the Haar contrast, so the unnormalized contrast is swap W minus I/d. Refine the encoder to record a single Kraus operator on every branch, as in the [flagged proof](optimal-instrument.md#reduction-to-one-effect-spectrum). Unitary covariance of depolarization and simultaneous rotational invariance of the contrast allow both sides to use a diagonal representative E of the trace-one effect. Multiplying by the original effect trace restores the branch weight. The unflagged branch matrix is

```math
M_p(E)=
p(\sqrt E\otimes I)(W-I/d)(\sqrt E\otimes I)
+(1-p)\tfrac{I}{d}\otimes(E-I/d).
```

The second term has the same outcome label as the first term. The receiver takes the sign of their sum. Write e for the spectrum of E. In the product eigenbasis, the diagonal singleton indexed by i is

```math
m_i=\bigl[p+(1-2p)/d\bigr]e_i-(1-p)/d^2.
```

The two-dimensional block on the exchanged words indexed by i and j has trace and eigenvalue gap

```math
s_{ij}=(1-2p)(e_i+e_j)/d-2(1-p)/d^2,\qquad
g_{ij}=\sqrt{(e_i-e_j)^2/d^2+4p^2e_ie_j}.
```

Its eigenvalues are half the sum and difference of the trace and the gap. The exact trace-norm score and success probability are

```math
F_p(e)=\sum_i|m_i|+\sum_{i\lt j}\max\{|s_{ij}|,g_{ij}\},\qquad
U(d,p)=\tfrac12+\frac{d}{4(d^2-1)}\max_e F_p(e).
```

The maximum is over nonnegative spectra summing to one. For attainability, use the d cyclic permutations of a maximizing spectrum as the d effects. They sum to identity. Apply their square roots before storage, retain the cyclic label, and perform the sign measurement of the displayed matrix. This construction uses at most the ceiling of log base two of d classical bits. Every attempt produces a decision.

A rank-one effect leaves the stored register in a known state given the classical outcome, so only the conditional contrast on Bob's fresh input matters. Its norm is 2(d−1)/d. With a uniform effect the replacement contrast is zero, and the score is p(d²−1)/d. These are the two branches of B. At p equal to zero the classical endpoint is optimal, since the score is the sum of the absolute deviations of the spectrum from uniform and reaches its maximum at a vertex. At p equal to one the untouched endpoint attains the input Helstrom bound by trace-norm data processing.

## The single crossing

Each spectral score is convex in p because the branch matrix is affine in p. Maximization preserves convexity, so U is convex in p as well. It suffices to show that the baseline is optimal at

```math
p_0=\frac{2}{d+1},
```

where the two affine endpoint performances cross. On either side of this point, interpolate from the corresponding exact endpoint at p equal to zero or one. The baseline is affine on each interval, so the interpolation proves equality throughout.

### Exact answer for a qubit

Let t be the absolute difference of the two effect eigenvalues. The singleton contributions sum to half the larger of p and t. The exchanged block's eigenvalue gap is at least the magnitude of its trace, giving

```math
F_p(t)=\tfrac12\Bigl[\max\{p,t\}+\sqrt{4p^2+(1-4p^2)t^2}\Bigr],\qquad 0\le t\le1.
```

At the crossing p equal to 2/3, the score on the interval up to p decreases with t and attains one at t equal to zero. On the interval from p to one the formula is concave, with left derivative at one equal to 1/9. It increases to one at that endpoint. Thus the maximum score at the crossing is precisely one, and convexity gives

```math
U(2,p)=\tfrac12+\max\{\tfrac16,\tfrac p4\}.
```

### A pair bound in every dimension

At the crossing set x_i equal to d times e_i, and b equal to 2/(d−1). Multiply the matrix by d²(d+1)/(d−1). The scaled singleton is 3x_i−1. For a pair whose scaled entries are x and y, the scaled block is

```math
L(x,y)=
\begin{pmatrix}
y-1-bx &(2+b)\sqrt{xy}\\
(2+b)\sqrt{xy}&x-1-by
\end{pmatrix}.
```

The eigenvalue gap is at least (1+b)(x+y), since its square is

```math
(1+b)^2(x-y)^2+4(2+b)^2xy.
```

Subtracting this lower bound on the gap from the block trace shows the smaller eigenvalue is nonpositive. Let T be the positive part of its larger eigenvalue, so T is the full positive trace contribution. We use the pair bound

```math
T(x,y)\le H(x,y)=x+y+(x-1)h(y)+(y-1)h(x),\qquad h(x)=\tfrac12\min\{x,1\}.
```

For x and y both at least one, H is 3(x+y)/2−1. The gap is at most (2+b)(x+y), giving the claim on this region.

For the other regions put s equal to x+y, z equal to xy, and q equal to H+1−s. The matrix H I minus L has diagonal entries (1+b)x+q and (1+b)y+q. Its determinant is

```math
q^2+s q-3z+b(s q-2z).
```

When x and y are both at most one, q equals 1−s/2+z. Here H and q are nonnegative, s is at most 1+z, and z is at most s/2. The term multiplying b is (2−s)(s/2−z), which is nonnegative. The first three terms are (1+z)^2−s²/4−3z, bounded below by 3(1−z)^2/4.

If x is at least one and y at most one, q equals (1+z)/2 and H is nonnegative. Now s is at least 1+z. The first three terms are again bounded below by 3(1−z)^2/4, and the term multiplying b is at least (1−z)^2/2. The respective diagonal entries are nonnegative in both cases. This proves the pair bound.

### Recovering the diagonal terms

Define the nonnegative pair slack $`H(x,y)-T(x,y)`$ and the diagonal residual

```math
R(x)=(3x-1)_+-2x-(x-1)h(x)-(x-1)/2.
```

The exact identity for the scaled positive trace is

```math
\sum_i(3x_i-1)_++\sum_{i\lt j}T(x_i,x_j)
=d(d+1)+\sum_i R(x_i)-\sum_{i\lt j}\bigl[H(x_i,x_j)-T(x_i,x_j)\bigr].
```

The mixed terms in the sum of H over distinct unordered pairs equal minus the sum of (x_i−1)h(x_i), since the scaled entries sum to d. The additional term (x_i−1)/2 in the residual also sums to zero. For x at least one the residual is zero. For x between 1/3 and one it is −(1−x)^2/2. Below 1/3 it is

```math
k(x)=\tfrac12(1-4x-x^2).
```

Only entries y below $`\sqrt{5}-2`$ have positive residual. For each such y and each x at least one, we show that the pair slack is at least k(y)/2, and at least k(y) if x+y is at least two.

The two assertions again follow by checking positive semidefiniteness of a scalar multiple of identity minus L. For the half-residual bound, replace H by H−k(y)/2. With the same s and z as above, its q is

```math
q=\tfrac14+\tfrac{xy}{2}+y+\tfrac{y^2}{4}.
```

On this mixed region, H is at least 1/2 and both k(y) and its half are at most 1/2. The new scalar bound and both diagonal entries are nonnegative. At x equal to one the two parts of the determinant, shown without the factor b, are

```math
\begin{aligned}
16(q^2+sq-3z)&=5-8y+66y^2+16y^3+y^4,\\
4(sq-2z)&=1-y+7y^2+y^3.
\end{aligned}
```

These polynomials are positive for nonnegative y, since the quadratic in each has a positive leading coefficient and negative discriminant. Both determinant parts are convex in x, since q and s are affine with nonnegative slopes. Their derivatives at x equal to one are respectively (1−3y+9y²+y³)/4 and (1+3y²)/4. Both are positive by the same quadratic test. This proves the half-residual bound for every x at least one.

For the full residual use H−k(y) and q equal to y(s+4)/2. When s is at least two, s q is at least 3s y and hence at least 3xy. Both parts of the determinant are then nonnegative, and so are the diagonal entries.

### Summing the residual bounds

If there are at least two entries x at or above one, fix any two. Pair each positive-residual entry y with both. Those distinct unordered pairs supply at least k(y) in combined slack for that entry. If there is just one entry x at or above one, its excess above one is the sum of all deficits below one. In particular x−1 is at least 1−y, so each pair with a positive-residual y supplies the full k(y). There is always at least one entry at or above one.

The total pair slack therefore covers the positive residuals. The scaled positive trace is at most d(d+1). The original branch contrast has trace zero, so its norm is twice its positive trace. Dividing by the scaling factor gives $`F_{p_0}(e)\le 2(d-1)/d`$ for every spectrum. Both simple strategies attain this value at the crossing. Convexity proves the exact result at every retention probability.

The calculation concerns hidden replacement by the maximally mixed state on a full-dimensional memory, with a persistent classical outcome and no additional coherent register.

[Flagged threshold and scaling](threshold-and-scaling.md) · [Primary comparisons](../references/RELATED_WORK.md) · [Finite checks](../verification/README.md)
