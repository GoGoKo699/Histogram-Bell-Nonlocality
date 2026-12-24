# Which nonlocality survives?

[Overview](../README.md) · [Model](model.md) · [Lattice theorem](scalar-lift.md) · [Related work](../references/RELATED_WORK.md)

## Testing for a vanishing gap

Fix the hypotheses and notation of the [theorem](scalar-lift.md). A one-shot joint outcome is represented by a vector $`y`$ of reduced one-hot entries at its context $`c`$. Consider this test for each supported $`y`$.

**Can we assign integer counts at all settings, allowing negative entries, so that the observed context is exactly $`y`$ and every other context lies in its one-shot affine lattice?**

Formally, look for $`h\in\mathbb Z^d`$ with

```math
\pi_c h=y,\qquad \pi_e h\in b_e+L_e\quad\text{for every }e.
```

The omitted count at each setting is one minus the sum of the retained counts. The integers are algebraic witnesses. A physical local strategy always has nonnegative counts.

**Criterion.** The full sequence $`\Delta_n`$ tends to zero if and only if every supported event passes this test. It suffices to check the limiting box at remainder $`1\bmod M`$.

*Necessity.* If that limiting box is local, choose a deterministic table of positive mixture weight realizing $`y\bmod M`$ at $`c`$. Every projection is supported, since each forbidden event has probability zero. Section 2 of the proof lifts the table to the correct affine classes for $`n=1`$. At $`c`$ its projection differs from $`y`$ by a vector in $`D_c=\pi_c H`$. Subtract a preimage in $`H`$ to obtain equality at that context while preserving every lattice constraint.

*Sufficiency.* Choose any one feasible table $`h_*`$. Differences of tables lifting two events of the same context belong to $`H`$. Every generator of $`L_c`$ therefore belongs to $`D_c`$, and $`D_c=L_c`$ for every context. For any remainder $`r`$, draw uniformly from the finite subgroup obtained by reducing $`H`$ modulo $`M`$, then add $`r h_*`$ modulo $`M`$. Each projection is uniform on the required translate, so this is an exact local simulation of $`B_r`$. Apply the periodic limit. If some test fails, the remainder-one distance is strictly positive by compactness.

For the [shared-loss square](magic-square.md) a global integer table exists for the all-miss event. That alone is insufficient. A clicked event pins an odd number of detections, which is incompatible with the line parities. The projected sublattices have index two, as the [calculation](../code/README.md) confirms.

## Relation to signed extensions

For a bipartite experiment, the condition at a context is equivalent to having a signed integer combination of its supported events, of total coefficient one, giving the proposed marginal counts. This follows by writing a point as $`b_e`$ plus integer combinations of $`y-b_e`$. In the distinguished context take the single event itself. Two distinct bipartite contexts overlap on at most one setting. Their signed assignments therefore agree on all overlaps precisely when they induce the common marginal table. Empty overlaps just compare the total mass.

This identifies the test with vanishing of the integral obstruction of [Abramsky, Mansfield and Barbosa, Proposition 4.2](https://arxiv.org/abs/1111.3620) for that event. Under the covariance hypothesis, vanishing for **all** events thus characterizes decay of the histogram distance. The inference concerns repeated marginal counts. Signed extensions need not describe local probabilities in the original experiment. With more parties a shared set of settings can contain several parties, and agreement of their individual marginals need not imply agreement on their joint overlap.

## Two useful consequences

**Full support.** Every single-site unit vector is a difference of two supported outcomes. Thus all context lattices are full, $`H=\mathbb Z^d`$, and $`M=1`$ works. A fixed arbitrarily small admixture of independent full-support noise can remove a strictly positive limiting gap. This conclusion gives no uniform convergence time.

**Bipartite binary outputs.** Every fixed finite quantum box with at most two outputs per setting has $`\Delta_n=O_P(n^{-1/2})`$. To see this, remove deterministic settings from the constraints. A joint binary support with both margins nonconstant either contains at least three points, giving the full integer lattice, or enforces equality or complementation. The latter lattices have primitive directions $`(1,1)`$ or $`(1,-1)`$ respectively. A setting with a deterministic partner has no extra constraint after its constant is supplied.

Connect settings forced equal or complementary. The corresponding centered Gaussian variables are equal or opposite almost surely and have positive variance. No inconsistent cycle is possible. A path between two jointly observed endpoints forces their covariance to have correlation of magnitude one. Equality in Cauchy–Schwarz makes the binary variables deterministically equal or complementary with the prescribed sign. Thus any supported pair extends along all the paths, choosing a free bit on each remaining component. This passes the integer test for every event, and the theorem gives the rate. It settles an approximate question for fixed boxes. Exact finite-copy locality and sequences of changing measurement directions are separate questions.

## Why the quantum condition matters

Consider the nonsignaling Popescu–Rohrlich box with fair binary outputs satisfying $`a+b=xy\bmod 2`$. Its four histogram contexts demand three equalities of counts and one complementation $`k\mapsto n-k`$. A common Gaussian would have a nonzero centered coordinate equal to its own negative around this cycle.

Let $`u`$ be the probability that a fair binomial count is fixed by complementation. For the modular experiment use the fixed points and probability modulo $`M`$ instead. In either case the distance is exactly

```math
\frac{1-u}{4}.
```

Score an edge one for a correct nonfixed pair, three quarters for a correct fixed pair and zero otherwise. A deterministic table satisfying all four edges must be fixed throughout, scoring three in total. With even one error its score is at most three as well. The target scores $`4-u`$, giving the lower bound. Conversely omit one uniformly random edge, draw the count at one vertex from its target marginal and propagate around the remaining path. The marginal is invariant under complementation. Each retained edge is exact, while the omitted one loses only the nonfixed mass.

Along multiples of $`2M`$, the full fixed-point mass tends to zero. Modulo $`M`$ the binomial becomes uniform and $`2k=0\bmod M`$ has $`\gcd(2,M)`$ solutions. Every fixed modulus therefore misses a positive gap of $`\gcd(2,M)/(4M)`$. Nonsignaling alone cannot replace the common covariance assumption.
