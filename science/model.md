# Bell experiments without pair labels

[Overview](../README.md) · [Proof](scalar-lift.md) · [Detector comparison](magic-square.md) · [Computation](../code/README.md)

## What reaches a laboratory

Choose a tuple $`c`$ of local settings, called a context. Each of $`n`$ independent sources produces one joint outcome with the same conditional law $`P_c`$. Each laboratory uses its own selected setting throughout the batch. Only the local number of occurrences of each possible outcome survives. Labels identifying which shots went together are lost. If a detector can miss a shot, the no-click symbol counts as an outcome. The total number of emissions is known.

For example, two observers can each record one zero and one one. These two histograms cannot say whether the individual bits agreed on both shots or disagreed on both. The question is whether the **distribution** of such reports, collected across different batches and settings, can have a local explanation.

We fix a finite number of laboratories, settings and outcomes. The number of copies grows. The state and measurements defining the one-shot behavior $`P`$ stay fixed except in the [replacement](replacements.md) and [independent detection](independent-loss.md) experiments with variable noise. There is no communication during a trial, selection of favorable trials or joint quantum operation across copies. We consider population probabilities. Estimating them from finitely many batches entails further statistical error.

## The classical comparison

A deterministic table assigns one valid local report to every setting in every laboratory. The reports for a chosen tuple are read from that same table. A local box draws a table using shared randomness independent of the settings. This includes local randomization by sampling all potential local random choices in advance. The comparison allows arbitrary correlation across the entries of a table, even though the physical source is independent across shots.

Let $`P_{n,c}`$ be the joint law of the observed histograms. If $`Q`$ ranges over those local mixtures, set

```math
\begin{aligned}
d_{\mathrm{TV}}(p,q)&=\tfrac12\sum_z |p(z)-q(z)|,\\
\Delta_n&=\min_{Q\ \mathrm{local}}\ \max_c d_{\mathrm{TV}}(P_{n,c},Q_c).
\end{aligned}
```

The minimum exists by compactness of a finite polytope. A score in the unit interval changes in expectation by at most the total variation distance. Thus every average score advantage over all local tables lower-bounds $`\Delta_n`$, for any fixed setting distribution. Conversely a simultaneous local simulation to error $`t`$ bounds all such advantages by $`t`$.

In fact the best advantage equals the distance. For a fixed $`Q`$, optimize a unit-interval score in each context by selecting events where the target has larger mass. Maximize over the setting distribution to select the worst context. To exchange this maximization with minimization over $`Q`$, absorb the setting weights $`w_c`$ into the score coefficients $`s_{c,z}`$. The constraints $`0\le s_{c,z}\le w_c`$ and $`\sum_c w_c=1`$ define a compact convex polytope. The payoff $`\sum_{c,z}s_{c,z}(P_{n,c}(z)-Q_c(z))`$ is bilinear, so finite minimax applies. This normalization explains why the metric tests all bounded scores without arbitrary rescaling.

## Counters and the theorem

Delete impossible marginal symbols and omit one reference count per setting. Both operations preserve the distance since one can restore those data locally and redirect impossible reports to valid ones. Each shot adds the corresponding unit vector, or zero for the reference outcome. Update coordinates modulo a positive integer $`M`$, giving the experiment $`P_n^{(M)}`$ and distance $`\Delta_n^{(M)}`$. Arbitrary residue vectors may be allowed in the local comparison. Locally impossible reports can again be redirected to valid reports. Use $`M=1`$ for a constant output.

For each fixed finite quantum behavior, the [finite-counter theorem](scalar-lift.md) gives a constructive $`M`$ using only the sets of allowed joint outcomes and a constant $`C_P`$ such that

```math
0\le \Delta_n-\Delta_n^{(M)}\le C_P/\sqrt n .
```

For each remainder of $`n`$ the distance approaches a limit given by a finite linear program with rational data. A modulus that works for one behavior works for all quantum behaviors with identical supports. Convergence can slow near a support change. The example of a single forbidden event becoming possible with probability proportional to $`1/n`$ illustrates why the constant is allowed to depend on the box.

**Resource accounting.** With $`a`$ outcomes, the counter state costs $`(a-1)\lceil\log_2 M\rceil`$ bits per laboratory for the chosen setting. The batch boundary is supplied externally. Each outcome needs at most one modular increment. The count state does not include a clock, a list of measured shots, or storage for learning the support from samples. The support and the test are specified in advance. Enumerating lattice presentations and local strategies can cost exponentially much in the scenario size. See the [implementation](../code/README.md).

## Why two steps are needed

The real covariance matrices of quantum counts admit one joint Gaussian model. That model captures fluctuations on the scale $`\sqrt n`$. Exact counts still have to lie on translated integer lattices, and projecting a global integer table can skip some locally allowed points. The proof first solves those compatibility conditions for each set of contexts a given table fits. It then rounds a common Gaussian while preserving the correct probability on each feasible class. The distinction matters even when each context in isolation has no congruence obstruction.

The theorem preserves one operational quantity. It does not reconstruct the full histogram from a residue or assert that every preassigned test can be performed using the same small memory. A positive limiting distance witnesses persistent nonlocality. A limit of zero leaves exact finite-batch membership open.

The [five-state result](detector-memory.md) concerns changing efficiencies. There the best four-symbol compression can lose a positive amount of distance, even when applied to an entire histogram offline. An extra absorbing state suffices for the magic square. This distinction depends on the output channel and the scaling of the probabilities.
