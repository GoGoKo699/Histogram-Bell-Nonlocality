# Where the integer constraint enters

[Overview](../README.md) · [Model](../science/model.md) · [Bibliography](references.bib)

## From fluctuations to exact counts

[Navascués and Wunderlich](https://arxiv.org/abs/0907.0372), Eqs. (4)–(6) and Appendix A, study macroscopic locality. Their covariance completion supplies a simultaneous Gaussian model for the fluctuations of a quantum source. A Gaussian describes counts after rescaling. It does not specify whether a particular lattice point has zero probability. We use their real covariance mechanism and supply an integer lift that fits multiple settings at once.

[Zhou, Cai, Bancal, Gao and Scarani](https://arxiv.org/abs/1708.03067), Section III.A and Definition 1, formalize many-box locality. Their binary count experiment uses the same input for every copy at a site. They ask for membership in a local polytope and analyze special families, including unbiased marginals. Our output can be a histogram on any fixed finite alphabet. Our question is how close the whole behavior is to that polytope. The [binary corollary](../science/interpretation.md) gives a quantitative approximation for fixed quantum boxes, without deciding eventual exact membership.

[Poh and colleagues](https://arxiv.org/abs/1704.00969), Section II.C, give a parity test for many pairs with an angle that scales with batch size. [Patrick and Cabello](https://arxiv.org/abs/2004.13443) study Bell tests with intensity information and finite flux. A successful binning gives a lower bound. Matching that lower bound for the entire data requires a single classical model that approximates all joint histograms. Changing the measurement with the batch size can change the rate or even the limit. [Barbosa](https://arxiv.org/abs/1412.8541) studies macroscopic averages, which do not retain the law of the separate counts.

## Two mathematical ingredients

[Abramsky, Mansfield and Barbosa](https://arxiv.org/abs/1111.3620), Proposition 4.2, characterize when a local event extends to a compatible family of integral formal sums. We use that characterization to [identify the bipartite zero-gap test](../science/interpretation.md). The asymptotic interpretation uses an additional covariance hypothesis, a finite quotient and a probabilistic lifting argument.

[Ouimet](https://arxiv.org/abs/2001.08512), especially Lemma 3.1, treats multinomial probabilities and Gaussian approximation after adding independent uniform noise. The [lattice proof](../science/scalar-lift.md) derives its estimate directly from Stirling's formula, chooses coordinates adapted to the count map and rounds a single common Gaussian using the integer kernels of the context projections. This last step handles singularity of the global Gaussian.

## Magic square and losses

[Adamson and Wallden](https://arxiv.org/abs/2008.02370) review the Mermin–Peres square and analyze its rectangular extensions. We use the established single-shot parity contradiction and perfect strategy. The [square calculation](../science/magic-square.md) gives the full-count distances, including a score that tolerates setting-dependent click counts in the competing local table. The [replacement analysis](../science/replacements.md) treats a different, unflagged noise model and the [signed correction](../science/tilt.md) controls its error uniformly. These estimates concern a particular output channel. They do not characterize arbitrary detector models.

For the local-polytope definitions and the Popescu–Rohrlich behavior, see [Brunner and colleagues](https://arxiv.org/abs/1303.2849v3), Sections II.A–C. The [reading bridge](../learning/BELL_BRIDGE.md) uses this review as its starting point.

## Retaining a miss

[Xu et al.](https://arxiv.org/pdf/2206.12042v2), Supplemental Material III, Eqs. (33)–(37), analyze a magic-square test with a perfect source and equal efficiencies. On a miss the player uses a classical word. Two misses give the classical win probability $`8/9`$, and one miss gives $`1/2`$. That average game score exceeds $`8/9`$ at efficiency above $`7/8`$.

Here a miss has its own outcome. For one shot the [incomplete-line score](../science/independent-loss.md#a-score-for-incomplete-lines) and a matching local model give the symmetric threshold $`4/5`$ for the full flagged behavior of the ideal source. These thresholds refer to different reports and tests. Neither calibrates the experimental apparatus of Xu et al. The broader result here is the uniform comparison to full histograms with asymmetric detection and replacements, together with the [memory requirement](../science/detector-memory.md) when efficiencies vary. Section VII.B.1 of [Brunner et al.](https://arxiv.org/pdf/1303.2849v3) gives the background on detection and the role of retaining inconclusive outcomes.
