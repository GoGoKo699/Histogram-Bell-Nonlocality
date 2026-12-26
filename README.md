# Histogram Bell Nonlocality

**How much must a detector remember to see a Bell violation after all pair labels are lost?** For any fixed finite quantum Bell experiment, each laboratory can keep its outcome counts modulo a fixed integer. As the batch grows, these small counters retain the entire distance of the exact histograms from Bell locality, up to a vanishing error.

If the probability of a miss falls as the batch grows, the answer can change. In the magic square, **five detector states per side suffice, and four can lose a strictly positive part of the violation**. A single bit recording whether the detector ever missed a shot can preserve information that every fixed set of modular counts loses.

## A detector test

In the magic square, Alice reports a row of three bits with even parity and Bob a column with odd parity. Quantum measurements make their shared bit agree. Repeat the same settings independently $`n`$ times. Each side keeps only the counts of its four possible triples and a no-click count when needed.

| Detection on each emitted pair | Limiting distance, even batches | Limiting distance, odd batches |
|---|---:|---:|
| Both sides always detect | 0 | 1/9 |
| Both sides share one detection flag | 1/18 | 1/18 |
| Each side has an independent flag | 0 | 0 |

The last two rows have the same fixed single-site efficiency $`0\lt\eta\lt1`$. Flags are independent of the outcomes and fresh on each pair. Every trial counts. Shared loss leaves a random number of intact pairs, whose parity both sides know. Independent loss breaks the exact equality of their counts.

## When only a few words go missing

Each side updates two running parity bits using the first two entries of every detected word. The first miss locks that detector in a fifth state until the next batch. There is no need to identify which shots went together. Every incomplete batch still enters the Bell test.

Measure Bell nonlocality by the smallest worst-setting total variation distance to a local model. For independent detection with per-shot efficiencies $`\eta_A,\eta_B`$, let $`x=\eta_A^n`$ and $`y=\eta_B^n`$ be the chances of finishing without a miss. Allow the independent word replacements described below, with $`q=(1-(1-p)^n)/2`$. On **odd** batches the five-symbol distance is exactly

```math
\frac{\max\{0,(5-9q)xy-2x-2y\}}9.
```

On even batches it is zero. The [full histogram distance](science/independent-loss.md) exceeds this by at most $`O(n^{-1/2})`$, uniformly in the efficiencies and replacement rate.

Without replacements, set each imperfect detector's efficiency to $`1-\lambda/n`$. A positive odd-batch limiting distance survives precisely in these ranges.

| Imperfect detectors | Expected misses per imperfect side |
|---|---|
| Both, independently | $`\lambda\lt\ln(5/4)`$ |
| Alice alone | $`\lambda\lt\ln(3/2)`$ |

For fixed positive $`\lambda`$ inside the first range, [each side needs all five reports](science/detector-memory.md) to retain the full limiting distance, even if the other side keeps its complete histogram. In the second range with positive $`\lambda`$, [every fixed modulus loses distance](science/detector-memory.md#why-a-fixed-modulus-can-fail). Here the one-shot law varies with batch size.

## What the counters preserve

Let $`\Delta_n`$ be the smallest worst-setting total variation distance to a local hidden-variable model, and $`\Delta_n^{(M)}`$ the corresponding distance after reducing the counts modulo $`M`$. For a fixed quantum behavior $`P`$ there is a support-dependent integer $`M`$ such that

```math
0\le \Delta_n-\Delta_n^{(M)}\le C_P/\sqrt n .
```

The limiting values repeat with a period dividing $`M`$. For the ideal and shared-loss magic squares, parity counters suffice. The bound concerns distance to the entire local set. A zero limit can coexist with small finite-batch violations.

With $`a`$ possible local outcomes and known batch size, one needs $`a-1`$ counters of $`\lceil\log_2 M\rceil`$ bits. Increment the appropriate counter on each readout, omitting one reference outcome. The bound is on streaming memory. Choosing the modulus and optimizing a Bell test offline can be expensive.

## A noise threshold

With perfect detection, on each shot replace the pair of words with probability $`p`$ by two independent uniform legal words. On odd batches with $`np\to\lambda`$ finite, the gap tends to

```math
\max\{0,1/9-(1-e^{-\lambda})/2\}.
```

It vanishes at $`\lambda=\log(9/7)`$ expected replacements. The [uniform bound](science/tilt.md) controls the difference between the full-data distance and the parity prediction even when the noise changes with batch size.

## Reading routes

- [Experiment and theorem](science/model.md) gives the precise operational question and its quantifiers.
- [Simultaneous lattice lift](science/scalar-lift.md) proves why fixed counters suffice even with forbidden outcomes.
- [Magic square](science/magic-square.md) derives the table. [Rare replacements](science/replacements.md) finds the scale at which parity ceases to help.
- [Independent loss](science/independent-loss.md) derives the joint loss and replacement threshold. [Detector memory](science/detector-memory.md) proves the five-symbol requirement and the failure of fixed modular counting.
- [What the limit decides](science/interpretation.md) explains the support criterion and a boundary outside quantum theory.
- [Background and attribution](references/RELATED_WORK.md) connects the result to macroscopic locality, parity tests and integer consistency.
- [Learning map](learning/MILESTONES.md) and [reading bridge](learning/BELL_BRIDGE.md) develop the argument from elementary Bell experiments. [Retrieval guide](llms.txt) lists the authoritative sources.

## Reproduce the examples

Run the following from the repository root with the [listed dependencies](verification/README.md).

```bash
python3 verification/run_all.py
```

The calculation constructs the count lattices, solves both reduced and full finite local-model programs and checks the quantum and parity ingredients independently. The [verification guide](verification/README.md) separates exact checks from numerical evidence.

## Purpose and contact

This repository serves as a record of the work and a guide for the author’s self-directed learning. For discussion or potential collaboration, please contact Ruge Lin at [gogoko699@gmail.com](mailto:gogoko699@gmail.com).
