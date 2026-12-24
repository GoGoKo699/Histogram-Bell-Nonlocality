# Histogram Bell Nonlocality

**How much must a detector remember to see a Bell violation after all pair labels are lost?** For any fixed finite quantum Bell experiment, each laboratory can keep its outcome counts modulo a fixed integer. As the batch grows, these small counters retain the entire distance of the exact histograms from Bell locality, up to a vanishing error.

## A detector test

In the magic square, Alice reports a row of three bits with even parity and Bob a column with odd parity. Quantum measurements make their shared bit agree. Repeat the same settings independently $`n`$ times. Each side keeps only the counts of its four possible triples and a no-click count when needed.

| Detection on each emitted pair | Limiting distance, even batches | Limiting distance, odd batches |
|---|---:|---:|
| Both sides always detect | 0 | 1/9 |
| Both sides share one detection flag | 1/18 | 1/18 |
| Each side has an independent flag | 0 | 0 |

The last two rows have the same fixed single-site efficiency $`0\lt\eta\lt1`$. Flags are independent of the outcomes and fresh on each pair. Every trial counts. Shared loss leaves a random number of intact pairs, whose parity both sides know. Independent loss breaks the exact equality of their counts.

## What the counters preserve

Let $`\Delta_n`$ be the smallest worst-setting total variation distance to a local hidden-variable model, and $`\Delta_n^{(M)}`$ the corresponding distance after reducing the counts modulo $`M`$. For a fixed quantum behavior $`P`$ there is a support-dependent integer $`M`$ such that

```math
0\le \Delta_n-\Delta_n^{(M)}\le C_P/\sqrt n .
```

The limiting values repeat with a period dividing $`M`$. For the ideal and shared-loss magic squares, parity counters suffice. The bound concerns distance to the entire local set. A zero limit can coexist with small finite-batch violations.

With $`a`$ possible local outcomes and known batch size, one needs $`a-1`$ counters of $`\lceil\log_2 M\rceil`$ bits. Increment the appropriate counter on each readout, omitting one reference outcome. The bound is on streaming memory. Choosing the modulus and optimizing a Bell test offline can be expensive.

## A noise threshold

On each shot, replace the pair of words with probability $`p`$ by two independent uniform legal words. On odd batches with $`np\to\lambda`$ finite, the gap tends to

```math
\max\{0,1/9-(1-e^{-\lambda})/2\}.
```

It vanishes at $`\lambda=\log(9/7)`$ expected replacements. The [uniform bound](science/tilt.md) controls the difference between the full-data distance and the parity prediction even when the noise changes with batch size.

## Reading routes

- [Experiment and theorem](science/model.md) gives the precise operational question and its quantifiers.
- [Simultaneous lattice lift](science/scalar-lift.md) proves why fixed counters suffice even with forbidden outcomes.
- [Magic square](science/magic-square.md) derives the table. [Rare replacements](science/replacements.md) finds the scale at which parity ceases to help.
- [What the limit decides](science/interpretation.md) explains the support criterion and a boundary outside quantum theory.
- [Background and attribution](references/RELATED_WORK.md) connects the result to macroscopic locality, parity tests and integer consistency.
- [Learning map](learning/MILESTONES.md) and [reading bridge](learning/BELL_BRIDGE.md) develop the argument from elementary Bell experiments. [Retrieval guide](llms.txt) lists the authoritative sources.

## Reproduce the examples

Run the following from the repository root with the [listed dependencies](verification/README.md).

```bash
python3 verification/run_all.py
```

The calculation constructs the count lattices, solves the reduced finite local-model programs and checks the quantum and parity ingredients independently. The [verification guide](verification/README.md) separates exact checks from numerical evidence.

## Purpose and contact

This repository serves as a record of the work and a guide for the author’s self-directed learning. For discussion or potential collaboration, please contact Ruge Lin at [gogoko699@gmail.com](mailto:gogoko699@gmail.com).
