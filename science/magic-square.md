# The magic square under histogram readout

[Overview](../README.md) · [Observation model](model.md)

Alice chooses a row and Bob a column of a $`3\times3`$ square. A shot returns an even-parity bit triple to Alice and an odd-parity bit triple to Bob. At their intersection the two bits agree. The eight legal agreeing pairs have equal probability. Each party repeats the same setting on $`n`$ independent copies and reports the four word counts. Neither report identifies the pairing of shots.

Let $`\Delta_n`$ be the infimum, over local models, of the largest total variation distance across the nine contexts. A local model is a distribution over tables of three Alice reports and three Bob reports. Each context reveals one report from each side. We use $`\lVert P-Q\rVert_{\rm TV}=\tfrac12\sum_z|P(z)-Q(z)|`$.

## Results

A click retains the whole triple. A no-click adds one count to a separate bin. Flags are independent of the underlying words and independent across shots. In the shared case the two flags on a shot coincide. In the independent case the two flags are independent. Both sides have fixed efficiency $`0 \lt \eta \lt 1`$. All shots enter the comparison.

| Readout | Lower bound | Upper bound | Limit along odd $`n`$ | Limit along even $`n`$ |
|---|---|---|---|---|
| Ideal | $`d_n`$ | $`d_n+O(n^{-1/2})`$ | $`1/9`$ | $`0`$ |
| Shared flags | $`p_n/9`$ | $`p_n/9+O_\eta(n^{-1/2})`$ | $`1/18`$ | $`1/18`$ |
| Independent flags | $`0`$ | $`O_\eta(n^{-1/2})`$ | $`0`$ | $`0`$ |

Here $`d_n=\mathbf 1_{\{n\text{ odd}\}}/9`$ and $`p_n=(1-(1-2\eta)^n)/2`$. The latter is the probability of an odd number of clicks on either one side. When the two counts agree, their parity can be tested jointly.

## Realization on two Bell pairs

Write $`ZX=Z\otimes X`$ and similarly for the other two-qubit Pauli strings, with $`I`$ the one-qubit identity. Use the square

```math
M=\begin{pmatrix}
-ZI & -IZ & ZZ \\
 IX & XI & XX \\
 ZX & XZ & YY
\end{pmatrix}.
```

The entries commute within each line. Multiplication gives $`+I_4`$ along every row and $`-I_4`$ down every column. Alice jointly measures a row of $`M`$, Bob a column of the entrywise transposed observables $`M_{ij}^{\mathsf T}`$, and bit $`b`$ encodes eigenvalue $`(-1)^b`$. Their state is $`\tfrac12\sum_{r=0}^3 |r\rangle |r\rangle`$.

For legal words $`a,b`$ at settings $`i,j`$, the line projectors before Bob's transpose are

```math
P=\tfrac14\left(I_4+\sum_k(-1)^{a_k} M_{ik}\right),
\qquad
Q=\tfrac14\left(I_4+\sum_h(-1)^{b_h} M_{hj}\right).
```

These formulas follow by expanding the product of the first two spectral projectors on each line. The line product fixes the third sign. The nine strings are traceless and mutually orthogonal under the trace inner product. The state gives expectation $`\mathrm{Tr}(AB)/4`$ for $`A\otimes B^{\mathsf T}`$ by expanding in the computational basis. Only the intersection contributes besides the identity, so the joint probability is

```math
\tfrac14\mathrm{Tr}(PQ)=\frac{1+(-1)^{a_j+b_i}}{16}.
```

Thus agreement is certain and the eight agreeing pairs are uniform.

## What a histogram retains

For a line of word parity $`p\in\{0,1\}`$ with $`m`$ clicks, let $`t=(t_1,t_2,t_3)`$ count ones at its three positions. For each legal word $`w`$ the inverse map gives its multiplicity

```math
N_w=\frac{m+\sum_{k=1}^3(-1)^{w_k}(m-2t_k)}{4}.
```

Indeed the four vectors $`(1,(-1)^{w_1},(-1)^{w_2},(-1)^{w_3})`$ are orthogonal. The numerators are divisible by four exactly when

```math
t_1+t_2+t_3\equiv mp\pmod 2.
```

To see this, divide the numerator by two and reduce modulo two, using that $`w`$ has parity $`p`$. Nonnegativity of all four multiplicities is the only remaining requirement. In a simulator we convert every infeasible triple to a fixed legal histogram of size $`m`$ on that line. This local map fixes true reports and cannot increase total variation.

## A conditional approximation for one line

Let $`B_m(t)=2^{-m}\binom mt`$ denote the fair binomial mass, extended by zero. Pick one position as the corner. For $`m\ge1`$, let $`C_{m,p}(u,v\mid x)`$ be the true law of the two other counts given corner count $`x`$ for independent uniform legal words. For zero clicks take the point mass on the all-zero counts. For positive $`m`$ define

```math
H_{m,p}(u,v\mid x)
=2B_m(u)B_m(v)\,\mathbf 1_{\{x+u+v\equiv mp\pmod 2\}}.
```

Both parities of a fair binomial are equiprobable, so this is a probability kernel. For an absolute constant $`c`$,

```math
\sum_x B_m(x)\,\lVert C_{m,p}(\cdot\mid x)-H_{m,p}(\cdot\mid x)\rVert_{\rm TV}
\le c m^{-1/2}.
```

The conditional distance tends to zero uniformly for $`|x-m/2|\le R\sqrt m`$ at any fixed $`R`$.

**Proof.** The two joint masses on the parity lattice are the multinomial mass $`T=4^{-m}m!/\prod_w N_w!`$ on feasible triples (zero elsewhere) and $`S=2\prod_k B_m(t_k)`$. They have the same corner marginal $`B_m`$. Put $`z_k=(t_k-m/2)/\sqrt m`$. In the cube $`\lVert z\rVert_\infty\le m^{1/12}`$, all $`N_w`$ are positive for large $`m`$, and

```math
\sum_w(N_w-m/4)^2=\sum_k(t_k-m/2)^2.
```

Stirling's formula gives, for both $`L=T`$ and $`L=S`$,

```math
\log L=\log\frac{16}{(2\pi m)^{3/2}}
-2\lVert z\rVert_2^2
+O\left(\frac{1+\lVert z\rVert_2^3}{\sqrt m}\right).
```

For $`T`$, Taylor expansion of $`s\log s`$ at $`m/4`$ gives the quadratic term via the displayed identity. Each cubic remainder is bounded by a constant times $`|N_w-m/4|^3/m^2`$. For $`S`$ the expansion is at $`m/2`$ for each binomial. The factor two in $`S`$ makes the prefactors agree. The log error tends uniformly to zero on the cube. Hence $`|T-S|\le C S(1+\lVert z\rVert_2^3)/\sqrt m`$ there. Each coordinate under either law is fair binomial, so its standardized third absolute moment is bounded and the probability outside the cube is exponentially small in $`m^{1/6}`$ by the binomial tail bound. Summation proves the averaged estimate. For a fixed central $`x`$, the other two coordinates still each have marginal $`B_m`$ under both conditional laws by pairwise independence. Dividing by $`B_m(x)`$ and summing over those two coordinates proves the uniform assertion.

**Use at a context.** Fix the two click strings, with sizes $`m_A,m_B`$, and denote the intersection counts by $`X,Y`$. Given $`X=x,Y=y`$, the other counts have product law

```math
C_{m_A,0}(\cdot\mid x)\otimes C_{m_B,1}(\cdot\mid y).
```

Indeed, condition first on the entire string of shared intersection bits. The two parties' remaining choices are independent, each using one fresh fair bit per click. Permuting the clicked shots on a side shows that its conditional count law depends only on its own corner count. This proves the product formula after removing the extra conditioning. Each corner marginal is $`B_{m_A}`$ or $`B_{m_B}`$ respectively. Keeping the exact corner law and replacing both kernels by $`H`$ therefore costs at most $`c(m_A^{-1/2}+m_B^{-1/2})`$ in total variation when both sizes are positive.

## Ideal readout

**Lower bound.** In a deterministic local table, mark a cell if its two intersection counts disagree. With no marks the two sides describe a single grid. Summing the grid modulo two by rows gives zero, while summing by columns gives $`3n\equiv n\pmod2`$. Odd $`n`$ forces at least one mark. The target never produces a mark, so averaging over the nine contexts bounds the maximum distance from below by $`d_n`$.

**Upper bound.** For even $`n`$ designate no cell. For odd $`n`$ designate one cell uniformly. Write $`E_{ij}`$ for the indicator of designation. Draw a uniform binary grid $`R`$ with row sums zero modulo two and column sums $`n-\sum_i E_{ij}`$ modulo two. The totals agree modulo two, which suffices for existence. Fill the upper left four entries freely and use the line sums to complete the last row and column.

Independently given $`R`$, draw nine counts $`X_{ij}`$ from $`B_n`$ conditioned on their respective parities $`R_{ij}`$. Alice uses the rows. Bob uses the columns with $`Y_{ij}=X_{ij}`$ off the designated cell and $`Y_{ij}=n-X_{ij}`$ there. The complement flips parity for odd $`n`$ and preserves the fair binomial law with the corresponding change of parity.

Fix the designation and any undesignated context. Its observed row and column have five distinct positions. Every assignment of their parities consistent with the two line sums has exactly two completions to the full grid. In the remaining two-by-two block one bit is free and the sums force the other three. Bob's possible complement simply changes the known column sum to the required odd-word count parity. Thus the corner parity is fair and, given it, the two pairs of remaining parities are independent and uniform subject to their line sums. Drawing the counts gives precisely the common corner $`X=Y\sim B_n`$ and the two $`H`$ kernels.

After local conversion to histograms, each undesignated context costs at most $`2c/\sqrt n`$. Charge distance one for a designated context. Each fixed context is designated with probability $`d_n`$, proving the maximum-distance upper bound.

## Shared flags

Write $`K\sim\mathrm{Bin}(n,\eta)`$ for the common number of clicks. The binomial generating function at $`-1`$ gives $`\Pr(K\text{ odd})=p_n`$. Drawing one common $`K`$ in the local model and applying the ideal construction at that size costs at most

```math
\frac{p_n}{9}+2c\sum_{k=1}^n\frac{\Pr(K=k)}{\sqrt k}.
```

Zero clicks are simulated exactly. Splitting the sum at $`n\eta/2`$ and applying the binomial lower-tail bound gives the claimed error.

For the converse, a local table may assign different click counts to different settings. Call a cell valid if its click counts agree and its intersection counts agree. Score it zero if invalid, one if valid with even count and $`9/8`$ if valid with odd count. With an invalid cell the total score is at most $`8\cdot9/8=9`$. If all cells are valid, the six sizes coincide and the ideal parity argument forces that size to be even. The total is again nine.

The target mean score per cell is $`1+p_n/8`$. For a model within distance $`\delta`$ at each context, this mean changes by at most $`9\delta/8`$ since the score ranges from zero to $`9/8`$. The local mean is at most one, so $`\delta\ge p_n/9`$.

## Independent flags

Sample the two independent click strings once for the local table, using each side's string across its three settings. Let $`s`$ count double clicks, $`a`$ Alice-only clicks and $`b`$ Bob-only clicks. Thus $`m_A=s+a`$ and $`m_B=s+b`$. Given the strings, a true corner has law

```math
(X,Y)=(U+V,U+W),
\qquad U\sim B_s,\quad V\sim B_a,\quad W\sim B_b
```

with independent summands. Suppose $`a,b\ge1`$. The parities of $`X,Y`$ are independent fair bits even given $`U`$. Draw nine independent pairs with this corner law, conditioned on all three Alice row sums being even and all three Bob column sums being $`m_B`$ modulo two. This event has probability $`2^{-6}`$.

To check a context, initially expose the pair at its corner and the four other observed counts in its row and column. The two visible parity constraints each hold with probability one half given the corner pair, independently. The four remaining constraints each involve two unexposed positions in the complementary two-by-two block. Their eight parity bits are mutually independent and fair, independent also of the exposed counts and their hidden partners outside the block. Consequently these four constraints contribute the same factor $`2^{-4}`$ for every exposed configuration, even after fixing those hidden partners. The corner law is unchanged, and the two remaining observed pairs have exactly the $`H`$ kernels. This is a local construction for all nine contexts at once.

If either exclusive count vanishes, use arbitrary legal reports with the sampled sizes. The probability of this event is at most $`2(1-\eta(1-\eta))^n`$. On the other strings apply the conditional estimate and average as in the shared case, using each side's binomial size marginal. This proves the independent-flags upper bound.

### When the efficiencies approach one

The exception probability in the preceding construction can stay large when each laboratory misses only a bounded number of shots. A [different coupling](independent-loss.md#how-to-hide-a-parity-disagreement) lets a classical simulator concentrate its discrepancies in incomplete rows or columns. It gives the exact five-symbol distance and a uniform approximation for the full histograms, including asymmetric detection and replacements. The [memory converse](detector-memory.md) explains the role of an absorbing flag.

## A parity control

Change one Bob column to even word parity and retain the uniform agreeing law. Now a uniform grid of bits with the prescribed line sums exists already at one shot. Each legal agreeing pair fixes five positions and has exactly two completions, so its probability is $`2/16=1/8`$. Drawing independent grids and applying either flag mechanism gives exact locality at every batch size.
