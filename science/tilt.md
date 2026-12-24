# A uniform error bound for the magic square

[Overview](../README.md) · [Magic square](magic-square.md) · [Replacement model](replacements.md)

Suppose each shot independently replaces the agreeing words by independent uniform legal words with probability $`p\in[0,1]`$. Write $`q`$ for the probability of different parities at the intersection and $`d`$ for the parity lower bound,

```math
q=\frac{1-(1-p)^n}{2},
\qquad
d=\max\left\{0,\frac{\mathbf 1_{\{n\text{ odd}\}}}{9}-q\right\}.
```

**Claim.** There are absolute constants $`C,c>0`$ such that for every $`n\ge1`$ and every $`p`$,

```math
d\le \Delta_n(p)\le d+C\exp(-c n^{1/3}).
```

In particular $`p`$ may depend arbitrarily on $`n`$. The proof corrects the conditional count laws in the parity construction exactly with a signed measure. Only its negative mass costs an approximation.

## The proposal at fixed parity labels

In a deterministic table, the number of intersection parity mismatches is congruent to $`n`$ modulo two by summing the six line parities. For odd $`n`$ its average across cells is at least $`1/9`$. The target mismatch probability is $`q`$ at every cell. This gives the lower bound.

Use the [replacement construction](replacements.md) with binary mismatch mask $`E`$ of weight congruent to $`n`$ modulo two and cell marginal $`q'=q+d`$. For instance, mix uniform masks of weights one and nine for odd $`n`$, or zero and eight for even $`n`$, to give expected weight $`9q'`$. Given $`E`$, take $`A`$ uniform among binary matrices with even rows and column sums $`n-\sum_i E_{ij}`$ modulo two. Set $`B=A+E`$ modulo two. Thus $`B`$ has column sums congruent to $`n`$.

Conditional on these labels let $`Q`$ draw the nine pairs of counts $`(X_{ij},Y_{ij})`$ independently, each from the true intersection law conditioned on its two prescribed parities $`A_{ij},B_{ij}`$. If $`p=0`$ and a mismatch is prescribed, use independent fair binomials conditioned on their respective parities. All other prescribed pairs have positive probability in the true law.

The key property of $`Q`$ is that each endpoint has exactly the fair binomial law conditioned on **its own parity**, even with the full label matrices fixed. Indeed the intersection on Bob's side is obtained from Alice's fair bit by a flip of probability $`p/2`$ independent of her bit. The flip string is independent of either side's entire bit string taken separately. Its parity is the mismatch indicator, giving the formula for $`q`$ and the asserted conditional marginals. The fallback at $`p=0`$ has these same marginals.

## A correction with zero conditional mean

For a line of word parity $`s\in\{0,1\}`$, write $`T_s(t)`$ for the true triple mass at counts $`t=(t_1,t_2,t_3)`$. Use $`B_n(k)=2^{-n}\binom nk`$ for the binomial mass. On triples in $`\{0,\ldots,n\}^3`$ with sum congruent to $`ns`$ define

```math
S_s(t)=2\prod_{k=1}^3 B_n(t_k),
\qquad
w_s(t)=\frac{T_s(t)}{S_s(t)},
\qquad R_s(t)=w_s(t)-1.
```

Here $`T_s`$ vanishes on infeasible histograms. Each pair of coordinates under $`T_s`$ is independent with marginal $`B_n`$, since two positions of a uniform legal word are independent fair bits. If $`t_1,t_2`$ are fixed and $`b\equiv ns-t_1-t_2\pmod2`$, then

```math
\sum_{t_3\equiv b\pmod 2}2B_n(t_3)\,w_s(t_1,t_2,t_3)
=\frac{\sum_{t_3}T_s(t_1,t_2,t_3)}{B_n(t_1)B_n(t_2)}=1.
```

The same holds for each choice of the summed coordinate. Consequently $`R_s`$ averages to zero when a single cell pair on its line is integrated out under $`Q`$, provided the rest of the integrand does not use that pair. In this step both counts of the cell must be unobserved. Conditioning on the opposite count could change the law.

Write $`R_i^A`$ for $`R_0`$ on row $`i`$ of $`X`$ and $`R_j^B`$ for $`R_1`$ on column $`j`$ of $`Y`$. Let $`w_i^A=1+R_i^A`$ and $`w_j^B=1+R_j^B`$. Define a signed measure by weighting $`Q`$ with

```math
W=\left(1+\sum_i R_i^A\right)\left(1+\sum_j R_j^B\right).
```

## Projection onto an observed row and column

Fix context $`(i,j)`$ and expose the full pairs in row $`i`$ and column $`j`$. Denote this information by $`\mathcal F_{ij}`$. We claim

```math
\mathbb E_Q[W\mid\mathcal F_{ij}]=w_i^A w_j^B.
```

Expand $`W`$. A term involving a row $`h\ne i`$ contains at most one column factor, say from column $`k`$. Choose a column different from $`j`$ and also from $`k`$ if present. The cell in row $`h`$ of that column is unexposed and used only by the row factor. Integrating out its pair kills the term. The symmetric argument kills all terms involving a column other than $`j`$. The four remaining terms sum to the displayed product. Given the pair at $`(i,j)`$, the two factors use disjoint sets of other cells and each averages to one. Thus $`WQ`$ has total mass one, and every observed projection is a probability measure with unchanged corner law.

Now average over the labels. At fixed $`E`$, any assignment of the five visible $`A`$ parities satisfying the visible row and column sums has exactly two completions in the remaining two-by-two block. Adding $`E`$ to the column changes its required sum to $`n`$ modulo two. Hence the corner parity on Alice's side is fair. Given it, the two remaining row parities and the two remaining Bob column parities are independent across sides, each pair uniform subject to its line sum. The corner pair law given its labels depends only on those labels. The other observed counts under $`Q`$ depend only on their own parities.

It follows that before weighting, conditional on the corner counts $`x,y`$ and mask $`E`$, the other observed counts have the product of the two kernels $`H_{n,0}(\cdot\mid x)`$ and $`H_{n,1}(\cdot\mid y)`$ from the [one-line approximation](magic-square.md#a-conditional-approximation-for-one-line). The projection identity multiplies each kernel by its own $`w_s`$. For example,

```math
w_s(x,u,v)\, H_{n,s}(u,v\mid x)
=\frac{T_s(x,u,v)}{B_n(x)}=C_{n,s}(u,v\mid x)
```

on the allowed parity class, with both sides zero off it. These are exactly the desired conditional kernels. Indeed, even under replacement the two sides choose their remaining bits independently given the two intersection bit strings, and each count law depends only on its own intersection count.

The resulting observed law therefore differs from the target only in the mismatch weight $`q'`$ in place of $`q`$. The two parity events are disjoint, so its distance is $`q'-q=d`$, including the case where the target assigns zero mass to mismatches.

## Cost of removing the negative part

We bound the negative mass at **each fixed choice of labels**. The Stirling expansion in the [one-line proof](magic-square.md#a-conditional-approximation-for-one-line) gives, with $`z_k=(t_k-n/2)/\sqrt n`$,

```math
|\log w_s(t)|\le C_0\frac{1+\lVert z\rVert_2^3}{\sqrt n}
\quad\text{when}\quad
\max_k |t_k-n/2|\le \epsilon n^{2/3}
```

for all sufficiently large $`n`$ and $`0\lt\epsilon\le1`$. For clarity, the log estimate extends to this larger cube because the four inverse multiplicities differ from $`n/4`$ by at most $`3\epsilon n^{2/3}/2`$. They are at least $`n/8`$ for large $`n`$, so the Taylor remainders for the factorial entropy terms are bounded by an absolute constant times the cubed deviations divided by $`n^2`$. The log prefactors contribute $`O((1+\lVert z\rVert_2)/\sqrt n)`$ and the constant and quadratic terms cancel in the log ratio. No smallness of the remainder is needed to derive this inequality.

Choose an absolute $`\epsilon>0`$ small enough that for all large $`n`$ the bound implies $`|R_s|\le1/4`$ throughout the cube. This is possible since $`\lVert z\rVert_2^3/\sqrt n\le3^{3/2}\epsilon^3`$. Let $`D`$ be the event that at least one of the eighteen counts lies outside its interval. Off $`D`$ both factors of $`W`$ are positive. Everywhere,

```math
|W|\le \left(2+\sum_i w_i^A\right)\left(2+\sum_j w_j^B\right).
```

Every density $`1`$, $`w_i^A`$, $`w_j^B`$ or $`w_i^A w_j^B`$ on the right preserves the marginal of **every full cell pair** under $`Q`$. To see this, fix any one pair and expand the density using $`w=1+R`$. For a term with both a row and a column correction, choose a cell of that row outside the given pair and outside the correction column. At least one such cell exists. Integrating its pair kills the term. Single corrections vanish by the same argument with just the fixed pair excluded. This proves conditional mean one for each density, even for a fixed pair lying off both lines.

Thus under all these probability measures each individual count still has law $`B_n`$ conditioned on its own prescribed parity. Conditioning costs at most a factor two in the binomial tail bound. A union bound gives probability at most $`72\exp(-2\epsilon^2 n^{1/3})`$ for $`D`$ under every such measure. The coefficients on the right of the bound for $`|W|`$ sum to $`25`$. Consequently

```math
r=\mathbb E_Q[\max\{-W,0\}]
\le \mathbb E_Q[|W|\mathbf 1_D]
\le 1800\exp(-2\epsilon^2 n^{1/3}).
```

Replace $`WQ`$ by the probability law $`\max\{W,0\}Q/(1+r)`$. The change has half its $`\ell^1`$ norm equal to $`r`$, since removing the negative part and normalizing the positive part each costs mass $`r`$ on disjoint supports. Sample the labels with their original probabilities and use this corrected law to draw the whole table. Convert infeasible lines locally to fixed legal histograms as in the ideal construction. Projection, mixing and this conversion cannot increase the half-norm error, and the signed law's observed projections were already supported on feasible lines. The triangle inequality gives the claim for large $`n`$. Increasing $`C`$ covers the remaining finitely many sizes uniformly in $`p`$.
