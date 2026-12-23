# From binary state discrimination to erasure-hedged readout

The educational anchor is John Watrous, *The Theory of Quantum Information* (Cambridge University Press, 2018), Chapter 3, **Similarity and distance among states and channels**, §3.1.1. Read Scenario 3.2 for the binary decision and Theorem 3.4 for the optimal measurement. The opening classical example in the same section gives the corresponding rule when the two states are diagonal. [Chapter 3](https://cs.uwaterloo.ca/~watrous/TQI/TQI.3.pdf) · [Author’s book page](https://cs.uwaterloo.ca/~watrous/TQI/)

## What enters the discrimination problem

| Watrous, §3.1.1 | This project |
| --- | --- |
| The hidden label chooses $`\rho_0`$ or $`\rho_1`$. | The labels are **same** and **orthogonal**. Their density operators average over a common unknown Haar orientation. |
| The receiver measures a supplied quantum register. | The receiver measures the accessible systems after learning the first instrument outcome and whether the stored qudit survived. The second qudit is always available. |
| The weighted difference is $`\lambda\rho_0-(1-\lambda)\rho_1`$. | The initial priors are equal. Each branch difference carries its channel output and its probability weight, so the branch trace must be kept. |
| The positive spectral subspace determines one decision. | Each outcome and flag selects the corresponding sign test. The surviving branch may require a joint measurement. |

For normalized states $`\rho_{\mathrm{s}}`$ and $`\rho_{\mathrm{o}}`$ with equal priors, write their difference as $`D=\rho_{\mathrm{s}}-\rho_{\mathrm{o}}`$. The optimal success probability is

```math
P_{\mathrm{succ}}=\frac12+\frac14\lVert D\rVert_1.
```

For a Hermitian operator, the trace norm is the sum of the absolute values of its eigenvalues. Its positive subspace is evidence for the same-state hypothesis. Here the orientation average gives $`D=(W-I/d)/(d^2-1)`$, where the swap $`W`$ exchanges the two input registers. The swap has eigenvalues $`+1`$ on symmetric vectors and $`-1`$ on antisymmetric vectors. Those signs give the optimal joint test with intact inputs. [Model and Haar average](../science/model.md)

## Apply the rule after the flag

Outputs with different classical labels and flags occupy separate blocks of one density operator. The full trace norm adds the trace norms of those blocks. Within each block the two operators are generally subnormalized, meaning their traces carry the probabilities of reaching it under the respective hypotheses. The memory survival probability $`p`$ and erasure probability $`1-p`$ multiply the corresponding blocks. The optimal readout uses the sign of the branch difference for each accessible block. [Branch objective](../science/optimal-instrument.md)

For a concrete example, take $`d=2`$. With untouched storage, the joint swap test succeeds with probability $`3/4`$ when the memory survives. On an erasure, the second qudit alone has state $`I/2`$ under both hypotheses, giving success $`1/2`$. The average success is therefore $`1/2+p/4`$.

Now measure the first qubit in a fixed basis and save the label. Conditional on first outcome $`0`$, measuring the second qubit in the same basis gives outcome $`0`$ with probability $`2/3`$ for the same-state hypothesis and $`1/3`$ for the orthogonal-state hypothesis. The priors remain equal because the first outcome has probability $`1/2`$ under either hypothesis. Guessing same when the two labels agree succeeds with probability $`2/3`$, and this calculation uses only the saved classical label and the second qubit. Comparing the two tests identifies their endpoint tradeoff. To find the best intermediate instrument, the objective must also count the information left in the quantum output. [Exact threshold and examples](../science/threshold-and-scaling.md)

## Where the project’s derivation begins

Watrous supplies the optimal readout once the two accessible states are specified. The research problem starts one stage earlier, with the choice of instrument that produces those states. The proof refines the instrument into single-Kraus outcomes, reduces each branch pair to a function of the eigenvalues of its effect, and uses symmetry to realize a maximizing spectrum as a complete instrument. Grouping eigenvalues into two values then gives the exact threshold $`p_c=2/(3d-1)`$ and the large-$`d`$ gain at $`p=2/d`$. These steps use the particular Haar input promise, independent flagged erasure and memory dimension. [Spectral reduction](../science/optimal-instrument.md) · [Threshold and scaling](../science/threshold-and-scaling.md) · [Smaller memories](../science/bounded-memory.md)

## If the memory supplies no flag

The same Helstrom rule applies when no replacement flag is accessible. For each encoder outcome, add the retained and replaced weighted differences first, then take the trace norm. In the flagged problem, taking the two norms first gives the decoder a separate sign decision after each flag.

For the qubit example at $`p=2/3`$, both simple strategies score $`2/3`$ with either memory. The [unflagged proof](../science/unflagged-memory.md#exact-answer-for-a-qubit) shows that this value is optimal when the replacement output is maximally mixed and its event is hidden. The [flagged formula](../science/threshold-and-scaling.md#closed-form-for-a-qubit-memory) gives strictly higher success from a weak measurement at the same retention probability. Compare where the sign measurement is chosen in the two experiments.

## Two uses of a binary measurement

Apply Theorem 3.4 first to a maximally mixed qudit and a known pure reset. Projection onto the reset state makes no error on a reset and accepts a surviving maximally mixed state with probability $`1/d`$. At equal priors its average error is $`1/(2d)`$. For joint outputs on two qudits the analogous projection onto a maximally entangled reset gives average error $`1/(2d^2)`$ against the maximally mixed pair. Tracing out either qudit would make the two states identical.

Now Bob needs to compare the actual specimens. His preliminary test can disturb the stored specimen. Follow the [receiver proof](../science/reset-information.md#an-explicit-receiver) to see where the disturbance enters. For the converse, average a successful comparison projector over a fresh register in the low eigenspace of the effect. Why does a spectral threshold of that average distinguish reset from survival? This implication uses the structure of near-optimal effects in addition to the textbook discrimination rule.

## When the first record changes the priors

Use Watrous’s Theorem 3.4 on the [two-half telescope](../science/telescope.md). One source prepares $`zz`$ with probability $`1/2`$. The other prepares $`pp`$ or $`mm`$, each with unconditional probability $`1/4`$. Suppose Alice projects her first qutrit onto $`z`$ and records a hit. The hit has probability one on narrow and $`g^2`$ on wide. The posterior probability of narrow is now $`1/(1+g^2)`$. For Haar comparison both reduced states were maximally mixed and the posterior stayed at one half.

If the memory is erased after this hit, Bob can still measure his second qutrit. His prior-weighted difference on this record is

```math
\tfrac12 zz^\dagger-\tfrac14 g^2(pp^\dagger+mm^\dagger).
```

Using this matrix directly counts the hit probability once. Alternatively divide it by $`(1+g^2)/2`$, solve the conditional test, and multiply the answer by that same probability. A miss rules out narrow altogether. What changes if Alice rotates the first projector away from $`z`$? The eigenvalues of the projector stay fixed, but its likelihoods can change. Compare the [two bases](../science/telescope.md#where-symmetry-enters) before following the proof that a small loss risk changes the optimal encoder.
