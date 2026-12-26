# How many missed words erase the Bell gap?

[Experiment](model.md) · [Magic square](magic-square.md) · [Detector memory](detector-memory.md) · [Checks](../verification/README.md)

A single missed word breaks the perfect correlation between two counts. It also leaves a visible trace in a laboratory's own histogram. A receiver can exploit both facts. It needs to remember whether **any** miss occurred, even when recording pairs is impossible.

## A detector with five states

Use the [magic-square source](magic-square.md#realization-on-two-bell-pairs) with fixed settings within a batch of $`n\ge1`$ shots. Independently on each shot, replace the two words with probability $`p`$ by independent uniform legal words. Next, Alice and Bob detect their respective words with probabilities $`\eta_A,\eta_B`$, independently of everything else and of each other, with fresh flags each shot. A miss contributes a no-click count. All three parameters may vary with the batch size. There is no postselection.

A laboratory starts with two zero bits. On each click it adds the first two bits of its word modulo two. Its first miss sends it to a fifth, absorbing state. If it finishes without a miss, the two bits determine the triple of bit-count parities. Their sum modulo two is zero for Alice and $`n\bmod 2`$ for Bob. The known batch boundary and setting are supplied as in the [count model](model.md). This detector needs three bits of streaming state and a five-symbol report. It is also a function of the full local histogram.

Write $`a,b`$ for the probabilities of at least one miss in the respective laboratories. Define

```math
\begin{aligned}
a&=1-\eta_A^n,\qquad b=1-\eta_B^n,\\
C&=(1-a)(1-b),\qquad q=\frac{1-(1-p)^n}{2},\\
F&=1-3a-3b+5ab .
\end{aligned}
```

Here $`C`$ is the probability of two complete reports. Conditional on two complete reports, their intersection parities disagree with probability $`q`$ by the [replacement calculation](replacements.md#the-bit-that-matters). We use the same formula if $`C=0`$.

**Theorem.** Let $`\Delta_n^{\mathrm{flag}}`$ and $`\Delta_n`$ be the minimum worst-setting total variation distances to locality for these five-symbol reports and the full histograms respectively. Then

```math
\begin{aligned}
\Delta_n^{\mathrm{flag}}&=
\max\left\{0,\frac{\mathbf 1_{\{n\text{ odd}\}}F}{9}-Cq\right\},\\
0\le\Delta_n-\Delta_n^{\mathrm{flag}}&\le K_0/\sqrt n
\end{aligned}
```

for an absolute constant $`K_0`$, uniformly in all three probabilities. The five-state map is local, which gives the left inequality. The first identity is exact at every size. The second concerns additive error. A vanishing right-hand prediction for the distance need not give exact locality of finite histograms.

For odd batches write $`x=\eta_A^n`$ and $`y=\eta_B^n`$. A positive five-symbol distance requires and suffices that

```math
(5-9q)xy\gt 2x+2y.
```

Without replacements the symmetric threshold is $`x=y=4/5`$. With a perfect Bob the threshold is $`x=2/3`$. Thus for efficiencies $`1-\lambda/n`$ on the imperfect sides the odd-batch limiting gap disappears at $`\ln(5/4)`$ expected misses per side in the symmetric case and $`\ln(3/2)`$ in the one-sided case. For $`n=1`$ the five reports already describe the entire observation. The [one-shot comparison](../references/RELATED_WORK.md#retaining-a-miss) explains how assigning words to misses changes the threshold of a particular game score.

## A score for incomplete lines

Call each row or column complete if it has no misses. On odd batches assign a loss between zero and one to each observed context.

| Observation | Loss |
|---|---:|
| Two complete lines with agreeing intersection parities | 0 |
| Two complete lines with disagreeing intersection parities | 1 |
| Exactly one incomplete line | 1/3 |
| Two incomplete lines | 1/9 |

A deterministic local table may declare different settings incomplete. Suppose it has $`K`$ incomplete rows and $`L`$ incomplete columns. The sum of losses on cells touching those lines is

```math
\frac{K(3-L)+L(3-K)}3+\frac{KL}9
=K+L-\frac{5KL}9.
```

This is at least one whenever either count is positive. With just one side positive it is immediate. For both positive, check the corners of $`[1,3]^2`$ by separate affinity. If every line is complete, the [odd parity obstruction](magic-square.md#ideal-readout) forces at least one disagreement. Every local mixture therefore has mean loss at least $`1/9`$ under uniform settings. The experiment has mean loss $`Cq+(a+b)/3-5ab/9`$. Their difference gives the lower bound by [score duality](model.md#the-classical-comparison). For even batches zero suffices.

## How to hide a parity disagreement

A classical model can correlate the six potential detection records while giving each observed pair exactly the independent flag probabilities. We construct such a coupling with

```math
\begin{aligned}
\mathbb E K=3a,\quad \mathbb E L=3b,\quad \mathbb E KL=9ab,\\
\Pr(K=L=0)=w=\max\{0,F\}.
\end{aligned}
```

The score calculation gives the last expression as a lower bound on the probability of a complete table. Choose the two sets of incomplete lines independently and uniformly given their respective sizes. Then the three moments fix all four probabilities for each cell.

If $`a\ge1/3`$ or $`b\ge1/3`$, use independent counts of the given means, each supported on its two nearest bracketing integers. At least one count is always positive. On either of these rectangles $`F\le0`$, as seen at their corners. Otherwise begin with the following masses.

| $`(K,L)`$ | $`(3,3)`$ | $`(1,0)`$ | $`(0,1)`$ | $`(0,0)`$ |
|---|---:|---:|---:|---:|
| Mass | $`ab`$ | $`3a(1-b)`$ | $`3b(1-a)`$ | $`F`$ |

They have the required moments. If $`F\lt0`$, interpolate this signed array with independent Bernoulli counts of means $`3a,3b`$ until the empty entry first reaches zero. All other entries are nonnegative throughout. Finally draw each line's click string independently conditional on its assigned status, using the physical law. A given row and column now have the correct joint mask distribution.

Write $`D_{ij}`$ for a binary discrepancy in cell $`(i,j)`$. Its grid must have total parity equal to the parity of the sum of the three column click counts, since Alice's row sums are even. There are two ways to fill the grid.

- If any line is incomplete, put zeros on the complete-complete cells and choose all remaining entries uniformly subject to this total parity. At least three entries remain, so each is fair.
- If all lines are complete, use a single uniform discrepancy for odd $`n`$ and no discrepancies for even $`n`$.

At this minimum, a fixed cell is complete on both sides and discrepant with probability $`\mathbf 1_{\{n\text{ odd}\}}w/9`$. At the other extreme take a uniform grid of the required parity on every table. The corresponding joint probability is $`C/2`$. Mixing the two constructions gives whichever is larger of the minimum and $`Cq`$. A cell touched by an incomplete line still has a fair discrepancy conditional on all the masks.

Given $`D`$, fill a uniform binary grid with even row sums and column sums equal modulo two to Bob's click counts minus the column sums of $`D`$. This is Alice's parity grid. Add $`D`$ modulo two to obtain Bob's. The prescribed totals agree. As in the [nine-setting construction](replacements.md#simulating-all-nine-settings-together), fixing an admissible visible row and column leaves two completions. In particular the corner bit is fair, and conditional on both corner bits the two outside pairs on the visible lines are independently uniform subject to their line sums.

A complete line opposite an incomplete one therefore has the correct uniform word of parities. On two complete lines only the mass of the two disjoint discrepancy classes changes. The change is exactly $`\Delta_n^{\mathrm{flag}}`$ as claimed. This gives one local table distribution for all nine settings.

## Restoring the full histogram

We show why counts beyond this five-symbol detector can change the distance by at most $`O(n^{-1/2})`$. First take both efficiencies at least one half. For a cell fix its two masks and let $`s`$ be the number of shared clicks. Call a cell exceptional if $`s\lt n/8`$, or if the two masks agree but are incomplete. The first event has exponentially small probability because $`s`$ is binomial of mean at least $`n/4`$. Conditional on equal sizes $`1\le k\lt n`$ the independent masks coincide with probability $`1/\binom nk\le1/n`$. Two empty masks already fall into the first event. The union over nine cells still costs $`O(1/n)`$. On such a table allow arbitrary legal reports. In comparisons below charge this probability once, using the original unconditioned mask distribution.

### The effect of an exclusive click

At each common click generate a fair intersection bit for Alice and flip it for Bob with independent probability $`p/2`$. At an exclusive click use an independent fair bit at the detecting site. The two remaining bits of each detected word are filled uniformly subject to legality, independently across laboratories given these intersection strings. This generates precisely the desired data, including on replacement shots.

Write $`X,Y`$ for the two corner counts, and $`B_m`$ for the fair binomial distribution on $`m`$ bits. On complete cells the discrepancy is independent of either count separately. On any other nonexceptional cell, there is at least one exclusive click. Its bit makes the discrepancy fair. A common bit makes the first corner parity fair even conditional on the discrepancy, so the two corner parities are jointly uniform.

On these latter cells, conditional on both parities, each count is within $`O(s^{-1/2})`$ in total variation of its own binomial conditioned on its own parity. To see this choose one exclusive bit. The count on the opposite side is independent of the discrepancy because that exclusive bit is fair. On the side containing the bit, fix the other exclusive bits and the common flips. Conditioning on the discrepancy leaves their distribution unchanged but fixes the chosen bit. The common count on that side is still $`B_s`$. Its distance from its unit translate is its largest atom by unimodality, of order $`s^{-1/2}`$. Hence fixing the bit has at most that effect. Further conditioning on the count parity costs at most a factor two because that parity stays fair.

This estimate needs an error term. If Alice misses exactly one of five shots and Bob detects all of them with $`p=0`$, even discrepancy forces Bob's exclusive bit to be zero. His count law is $`B_4`$, at distance $`3/16`$ from $`B_5`$.

### Filling the nine count pairs

Given the two parity grids and all masks, independently sample each pair of corner counts from its true conditional law at the specified parities. For an impossible discrepancy introduced on a complete cell use independent $`B_n`$ counts conditioned on their prescribed parities. For a given visible row and column, retain the sampled corner. Each of the four other visible counts comes from a different cell. Replacing their conditional marginal laws by the corresponding parity-conditioned binomials costs $`O(n^{-1/2})`$ in total. Given the discrepancy grid and corner parities, the corner draw is independent of all other parity choices. Thus the two-completion calculation produces exactly the two $`H`$ kernels in the [conditional line estimate](magic-square.md#a-conditional-approximation-for-one-line) after this replacement.

In the physical data the exterior pairs have the corresponding true $`C_{m,p_{\mathrm{line}}}`$ kernels, with line parity zero or one. Indeed the conditional law given both full intersection strings depends only on each side's own count. Each corner marginal is binomial at that side's number of clicks. Replacing both kernels in the physical distribution by $`H`$ costs $`O(n^{-1/2})`$ by the averaged estimate. This step uses the **physical** corner weights before changing any discrepancy probabilities.

The remaining comparison is between corner laws followed by identical kernels. Cells with misses have their true parity weights and conditional counts. For complete cells the conditional counts at fixed parities match on the physical support. Only the discrepancy weights changed. Upon averaging the masks this costs the same $`\Delta_n^{\mathrm{flag}}`$ as above, since all complete pairs have identical masks and therefore identical conditional count kernels. Equivalently, for this intermediate comparison extend the corner prescription on exceptional tables with complete visible cells before charging their probability. Convert invalid count triples to legal local histograms by the [inverse formula](magic-square.md#what-a-histogram-retains) and a fixed legal fallback. This local operation fixes the target and contracts total variation.

Finally, raise any smaller efficiency to one half for the construction. If a parameter changed, both the original and raised five-symbol distances vanish because one complete probability is at most one half. Independently thin each word count of the raised histogram by the ratio of the original to the raised efficiency, adding the removed counts to the miss bin. This local randomization reproduces the original physical histogram law and preserves the error bound. It proves uniformity down to zero efficiency.

[Which detectors retain all of this distance?](detector-memory.md)
