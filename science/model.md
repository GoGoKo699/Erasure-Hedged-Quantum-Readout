# State comparison with a flagged memory

Alice receives a pure state in dimension $`d\ge2`$. Bob receives a second pure state in the same dimension. A source chooses one of two hypotheses with equal probability.

- Under the same-state hypothesis, the source draws a Haar-uniform pure state and sends it to both parties.
- Under the orthogonal-state hypothesis, the source draws a Haar-uniform ordered orthonormal pair and sends its first member to Alice and its second to Bob.

Alice applies a quantum instrument to her single input. She can retain its classical outcome and one quantum system of dimension $`d`$. The quantum system passes through an input-independent erasure channel with survival probability $`p`$. Bob learns the erasure flag and Alice's classical outcome, then uses both inputs available in that branch to report a hypothesis. Every attempt contributes to the success probability.

Alice and Bob use a common basis for their systems. They have no preshared entanglement, additional quantum memory, or second use of the channel. Alice acts before the flag is available and receives no feedback from Bob. Classical randomness and ideal operations are allowed. The model isolates the effect of flagged erasure from other imperfections in state preparation, memory, and detection.

## The averaged hypotheses

Write $`W`$ for the swap operator on the two systems and $`I`$ for the identity on the space indicated by the expression. The averaged state for the same-state hypothesis is the normalized symmetric projector. The conditional average of Bob's state under the orthogonal-state hypothesis, given Alice's pure state $`\psi`$, is $`(I-\psi)/(d-1)`$. Integrating over Alice's state gives

```math
\rho_{\mathrm{same}}=\frac{I+W}{d(d+1)},\qquad
\rho_{\mathrm{orth}}=\frac{dI-W}{d(d^2-1)},\qquad
\rho_{\mathrm{same}}-\rho_{\mathrm{orth}}
=\frac{W-I/d}{d^2-1}.
```

The two states have the same marginals. Alice's outcome or the erasure flag alone therefore gives Bob no evidence about the hypothesis. When the memory is erased, the outcome can still be informative in combination with Bob's state.

The analysis also applies to any pair of distinct, equally likely Werner states. Their difference is a nonzero scalar multiple of $`W-I/d`$, so the optimal instrument has the same form. The scale sets the discrimination bias, and the sign sets which output is assigned to each hypothesis.

## Haar average and minimax performance

The Haar model is also the minimax model when the orientation of the ordered input pair is arbitrary, the overlap is either one or zero, and shared randomness is free. Alice and Bob can apply a common, independently sampled Haar rotation to both input systems before running the protocol. The simultaneous unitary group acts transitively on each of the two sets of input pairs, so the conditional performance of the randomized protocol is constant over each set. Its worst-case equal-prior success then equals the optimal Haar-average success. Conversely, the worst-case performance of any protocol is bounded by its Haar average.

[Exact instrument and decoder](optimal-instrument.md) · [Threshold and large-dimension limit](threshold-and-scaling.md)

In the [unflagged experiment](unflagged-memory.md), the memory always returns a qudit. Its replacement output is maximally mixed, and the receiver learns only the first instrument outcome.

## Device side information

The [reset model](reset-information.md) keeps this source and timing. A side register is supplied by the device alongside the returned memory. It can carry evidence of a reset but cannot serve as an extra register for Alice to encode.
