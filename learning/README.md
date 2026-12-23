# Learning route

Alice and Bob receive one pure qudit each. The states share an unknown orientation and are either identical or orthogonal. Alice can leave Bob a classical record and a qudit carried by a memory that may erase. A measurement before storage can leave a classical clue for the erased runs while preserving some of the joint-test advantage on the surviving runs. The learning route follows that tradeoff from the two input states through the optimal instrument.

Start with John Watrous, *The Theory of Quantum Information* (Cambridge University Press, 2018), Chapter 3, §3.1.1, especially Scenario 3.2 and Theorem 3.4. That section develops binary state discrimination and its trace-norm objective. [Chapter 3](https://cs.uwaterloo.ca/~watrous/TQI/TQI.3.pdf) · [Publisher](https://www.cambridge.org/core/books/abs/theory-of-quantum-information/similarity-and-distance-among-states-and-channels/8D0D00CE7A0FF05E2475FE9468211132)

The main prerequisites are eigenvalues and projectors, tensor products, and conditional probability. The [Watrous bridge](WATROUS_BRIDGE.md) introduces the quantum notation and works through a two-dimensional example. The [30-milestone map](MILESTONES.md) then tracks the model, exact optimization and large-dimension example, including the effect of hiding the memory flag. For direct access to the theorems and proofs, open the [scientific account](../science/README.md). The [verification guide](../verification/README.md) identifies the calculations that can be reproduced.

At milestone 27, keep the qubit memory fixed and change the source. In the [telescope example](WATROUS_BRIDGE.md#when-the-first-record-changes-the-priors) the sign test still works, but the first record can change the odds before Bob looks at his qutrit.

For the last step, compare two ways to learn about a reset. A detector can supply a flag, or the memory output itself can carry the evidence. The [reset theorem](../science/reset-information.md) shows how to turn these alternatives into two binary discrimination problems.
