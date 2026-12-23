# Erasure-Hedged Quantum Readout

Can a weak measurement make a quantum memory more useful when it may lose the entire stored state? Two unknown qudits arrive in sequence. The second is either identical to the first or orthogonal to it, with equal prior probabilities and a Haar-distributed orientation. Before the second arrival, the receiver can store one qudit in a memory that survives with probability $`p`$ and retain a noiseless classical outcome.

When the receiver learns whether the qudit survived, a sharp measurement with a classical record is optimal through survival probability $`2/(3d-1)`$ in dimension $`d`$. Above that threshold and below perfect survival, a measurement with full-rank, nonuniform effects strictly outperforms every random mixture of projective measurements and untouched storage. Its classical outcome gives a comparison test after erasure, and its residual quantum state enables a joint test after survival.

```math
p_{\mathrm{c}}=\frac{2}{3d-1},
\qquad
\lim_{d\to\infty}d\bigl(P_{\mathrm{opt}}(d,2/d)-1/2\bigr)=\frac{5}{8}.
```

At survival probability $`2/d`$, the best projective or storage-only strategy has limiting scaled bias $`1/2`$. The weak measurement increases the leading bias by 25%. Each trial uses two input states, one lossy memory use, and at most $`\lceil\log_2 d\rceil`$ classical outcome bits. Every trial produces a decision.

## Does a small erasure risk change the best qubit encoder?

For [two Haar-distributed qutrits](science/bounded-memory.md#one-qubit-memory), an encoder optimal on survival stays optimal down to survival probability $`73/121`$. The [two-half telescope test](science/telescope.md) from [Quantum-Superresolution-Memory](https://github.com/GoGoKo699/Quantum-Superresolution-Memory) uses the same qubit, classical record and flag timing. Its fixed input directions make the orientation of the measurement matter. Any positive erasure risk favors changing the survival-optimal encoder. At 90% survival a four-outcome instrument scores **0.872905696**, above **0.872250925** for the best mixture of classical readout and survival-optimal strategies.

## What changes when the memory gives no flag?

In the [unflagged experiment](science/unflagged-memory.md), replacement sends the memory to the maximally mixed state without a signal. In every dimension the optimum is exactly the higher success probability from a sharp first measurement and untouched storage. At $`p=2/d`$ the leading scaled bias is $`1/2`$ without the flag, compared with $`5/8`$ with it.

## Can the output reveal a reset?

Suppose a surviving qudit arrives with a known side state $`\sigma`$, while a reset produces a fixed joint output $`\Omega`$. The receiver gets no additional flag. For $`p=\alpha/d`$ with fixed $`\alpha\gt1`$, the [reset theorem](science/reset-information.md) relates the loss of success probability to a simpler binary test.

```math
d(P_F-P_M)=\Theta_\alpha\!\left(
1-\tfrac12\lVert I_d/d\otimes\sigma-\Omega\rVert_1
\right).
```

Here $`P_F`$ is the optimum with a perfect flag and $`P_M`$ uses only the device output and the same classical record. The expression on the right measures how often a test confuses a surviving maximally mixed input with a reset, adding the two conditional errors. A pure reset preserves the leading flagged advantage. So does a reset to a maximally entangled pair even when neither marginal alone signals a reset.

## Read the science

- [Model and charged resources](science/model.md)
- [Exact optimum and attaining measurement](science/optimal-instrument.md)
- [Threshold, qubit formula, and large-dimension limit](science/threshold-and-scaling.md)
- [Smaller quantum memories](science/bounded-memory.md)
- [Haar and telescope tests with the same qubit budget](science/telescope.md)
- [Unflagged depolarizing memory](science/unflagged-memory.md)
- [Imperfect flags and correlated resets](science/reset-information.md)
- [Related work](references/RELATED_WORK.md)

The receiver must finish encoding before the independent erasure flag can arrive. The bound assumes an inaccessible loss environment and a single persistent quantum register. The final readout may act jointly on a surviving memory and the second state.

## Learn the project

The educational anchor is John Watrous, *The Theory of Quantum Information* (2018). The [Watrous bridge](learning/WATROUS_BRIDGE.md) develops the connection from trace-norm discrimination to the flagged receiver. The [30-milestone map](learning/MILESTONES.md) gives a route from preliminaries through the proof and its resource consequences. The [reading guide](llms.txt) indexes the main results and assumptions.

## Reproduce the finite checks

Run from the repository root with Python 3 and NumPy:

```bash
python3 verification/verify.py
python3 verification/verify_unflagged.py
python3 verification/verify_telescope.py
python3 verification/verify_reset.py
```

The [verification guide](verification/README.md) describes the tested cases and numerical tolerances. The reset comparison holds for sufficiently large dimensions at fixed survival coefficient.

## Purpose and contact

This repository serves as a record of the work and a guide for the author’s self-directed learning. For discussion or potential collaboration, please contact Ruge Lin at [gogoko699@gmail.com](mailto:gogoko699@gmail.com).
