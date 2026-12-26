# Why the fifth detector state matters

[Experiment](model.md) · [Independent loss law](independent-loss.md) · [Finite counters](scalar-lift.md)

Suppose the laboratory can report four symbols. It has enough room to retain a triple of parities of known sum. Could a different use of those symbols also signal a missed detection, without sacrificing any of the Bell gap? Even giving the other laboratory its full histogram leaves a strict loss. A separate issue is whether more counters, each wrapping at a fixed modulus, could recover the gap. We give an example where every such choice fails.

## Scope of the memory result

Use the [independent loss experiment](independent-loss.md#a-detector-with-five-states) on **odd batches without replacements**. The probabilities $`a,b`$ of at least one miss per side may vary with $`n`$. Suppose

```math
a\to a_*,\qquad b\to b_*,\qquad
F_*=1-3a_*-3b_*+5a_*b_*\gt0 .
```

In particular $`a_*,b_*\lt 1/3`$. Let $`D_n(4,\infty)`$ be the largest distance to locality attainable if Alice sends at most four possible reports for each setting and Bob reports his whole histogram. Alice may use any function of her setting, the batch size and her entire local histogram, with arbitrary local randomization.

**Five reports are necessary on a lossy side.** If $`a_*\gt0`$, then

```math
\limsup_{n\to\infty} D_n(4,\infty)\lt F_*/9
=\lim_{n\to\infty}\Delta_n .
```

The analogous claim holds for Bob if $`b_*\gt0`$. The [absorbing detector](independent-loss.md) attains the full limiting distance with five reports. Thus when both limits are positive, five output symbols on each side are necessary and sufficient. A streaming implementation whose state is the sole source of the final report needs at least three binary bits per side in this regime if it operates on the stated histogram information. The two parity bits and one miss flag suffice.

The comparison concerns retention of the **whole distance**. Four symbols may still witness a violation. This question does not allow observations of shot order, pair identities, extra side information or real-time communication. Local random choices independent of the settings can be presampled for each possible argument of a map. Mixtures of maps cannot beat the best deterministic pair because the distance to the convex local set is convex. The same applies to input-independent shared randomness. Subsequent local processing of Bob's full report can only decrease the distance.

## What equality would require

Assume for contradiction that a subsequence of deterministic four-symbol maps attains the limit $`F_*/9`$. All estimates below are on this subsequence. Write $`F=1-3a-3b+5ab`$, positive for sufficiently large $`n`$. By [finite minimax](model.md#the-classical-comparison), there are context probabilities $`\mu_{ij}`$ and costs $`0\le f_{ij}\le1`$ on the observed report pairs witnessing the compressed distance as

```math
\min_{Q\ \mathrm{local}}\mathbb E_Q f-\mathbb E_{\mathrm{target}} f ,
```

where the setting averages use $`\mu`$. Use the complement of a reward to get this cost convention.

For a fixed cell let $`P_{ij}`$ be the true law on two complete lines after compression. Define $`V_{ij}`$ by drawing two independent fair binomial counts of size $`n`$ conditioned on **opposite** parities, followed by the true independent conditional line completions and the same compression. This is a possible artificial disagreement law in the [full lift](independent-loss.md#filling-the-nine-count-pairs). Indeed each count separately is binomial because conditioning on a parity mismatch is equally likely at every value of that count. Given both parities each marginal has its own parity-conditioned law. The averaged line approximation thus applies also to this artificial law.

The coupling of incomplete lines has complete tables of probability $`F`$. In that branch place the single discrepancy at **any chosen cell** $`(i,j)`$ instead of spreading it uniformly. This changes the comparison with the physical data only at this cell, up to the vanishing lift error. At the chosen cell the signed difference is $`F(V_{ij}-P_{ij})`$ up to that error. Consequently for **each** cell,

```math
F_*/9+o(1)\le
F\mu_{ij}\big(\mathbb E_{V_{ij}} f_{ij}
-\mathbb E_{P_{ij}} f_{ij}\big)+o(1).
```

The expectation difference is at most one. Since the nine weights sum to one they all tend to $`1/9`$. Every cost tends in mean to zero on $`P_{ij}`$ and to one on $`V_{ij}`$. In particular the overlap, the sum of the pointwise minima of these two laws, vanishes.

## All four symbols are already occupied

Fix a row and one of its coordinates. For $`r=0,1`$ write $`G_r`$ for the Alice message distribution on a complete row conditional on corner parity $`r`$. The clean Bob histogram has the same law under $`P_{ij}`$ and $`V_{ij}`$. Given that histogram with corner count $`Y`$, the true Alice message has the law of the message at count $`Y`$. The artificial message has law $`G_{1-r}`$ with $`r=Y\bmod 2`$. This follows from the independence of line completions given corner counts.

The pointwise minimum of two probabilities is at least their product. Average the resulting overlap bound first over Bob at fixed parity. The mean true message law at that parity is $`G_r`$, so

```math
\sum_z \min\{P_{ij}(z),V_{ij}(z)\}
\ \ge\ \sum_m G_0(m)G_1(m).
```

Thus the two message distributions have disjoint supports in any subsequential limit. This holds for all three coordinates. To use it simultaneously, extract a further subsequence on which the finite conditional message laws given each entire clean parity word converge for every setting. Each of the four words occurs with probability $`1/4`$ because the sum of independent uniform even words is uniform on the even subgroup. Any two different words differ on a coordinate, so their limiting message supports must be disjoint. Four nonempty disjoint subsets of a four-symbol alphabet are singletons. Up to a fixed relabeling on each row, Alice therefore gives her true clean parity word with probability $`1-o(1)`$.

Let $`R_{ij}`$ be the product of a uniform four-symbol message and Bob's true complete histogram law. Then

```math
d_{\mathrm{TV}}\left(
\tfrac12(P_{ij}+V_{ij}),R_{ij}\right)=o(1).
```

Indeed the relabeling error vanishes in both laws since Alice has the same full marginal in each. Given Bob, the true Alice word is uniform on the two compatible words up to vanishing **averaged** error by the [one-line estimate](magic-square.md#a-conditional-approximation-for-one-line). The artificial law fills the opposite two uniformly. The mixture fills all four.

Write $`g_{ij}`$ for the disagreement indicator comparing the relabeled message with Bob's intersection parity. On the true complete pair it tends to zero in mean, and on the artificial pair it tends to one. The costs have exactly these limits too. The last display therefore implies

```math
\mathbb E_{R_{ij}} |f_{ij}-g_{ij}|=o(1).
```

## A competing local model

On a pair with Alice alone incomplete, the conditional message and histogram law is bounded pointwise by $`4R_{ij}`$, since Bob still has his true complete marginal. At least one of Bob's intersection bits is fresh and fair even given the click masks and every Alice observation. Consequently $`g_{ij}`$ has mean one half, so the actual cost on this class tends to one half.

Let $`u`$ denote the setting-averaged target cost when Bob alone is incomplete, taking zero if its weight vanishes. The local model can now simulate only Bob's misses. Give Bob per-setting incomplete probability $`b(1-a)`$ with at most one incomplete column in the table, and Alice none. When a column is incomplete draw its mask from the original distribution conditional on a miss. This couples the original Bob-only class with its original weight. All complete tables use a single uniformly placed discrepancy. The [lift](independent-loss.md#restoring-the-full-histogram) still applies. In this model both complete and incomplete masks occur with weights bounded by the corresponding original one-side weights up to a constant, so the same exceptional-event estimates suffice. The local comparison permits any such table distribution.

The local cost is at most $`[1-3b(1-a)]/9+b(1-a)u+o(1)`$. The target cost is at least $`a(1-b)/2+b(1-a)u+o(1)`$, since the two-incomplete class has nonnegative cost. Subtracting gives an upper bound on the witnessed distance,

```math
\frac{F}{9}+\frac{a(5b-3)}{18}+o(1).
```

Its limit is strictly smaller than $`F_*/9`$. This contradicts equality. Interchanging laboratories works with the odd column coset in place of the even row subgroup. Its four clean words are uniform on odd batches, and the grid construction allows either prescribed parity for the incomplete lines. This proves the result for either side.

## Why a fixed modulus can fail

Take Bob perfect and $`\eta_A=1-\lambda/n`$ with $`0\lt\lambda\lt\ln(3/2)`$. Keep odd $`n`$ and no replacements. Then for **each fixed modulus** $`M`$,

```math
\liminf_{n\to\infty}
\left(\Delta_n-\Delta_n^{(M)}\right)\gt0 .
```

Here every reported outcome count, including no-clicks, is reduced modulo $`M`$. One common multiple also covers any fixed finite collection of modular counters on these bins. The separation need not be uniform in $`M`$. The [fixed-behavior theorem](model.md#counters-and-the-theorem) holds the detector law constant while taking the limit. Here the probability of a miss changes on every batch size.

### Two records that look the same after wraparound

It suffices to prove the claim for even $`M\ge2`$ because residues at any odd modulus follow from those at twice that modulus. Work at $`n\gt M`$. In a fixed context let $`P`$ be the full clean law, and let $`U_0,U_1`$ be the full laws conditional on exactly $`M`$ Alice misses and on equal or unequal corner parities respectively. These two classes are equally likely given the number of misses.

For the artificial disagreement on complete tables, take $`U_1`$ and replace the $`M`$ misses by $`M`$ copies of Alice's legal word 000. Denote this full law by $`V`$. It is a legitimate complete report with opposite intersection parities, and **its projection equals the projection of** $`U_1`$.

To use $`V`$ in the [lift](independent-loss.md#filling-the-nine-count-pairs), sample its corner conditionally on prescribed opposite parities. Given discrepancy, Alice's count has law $`B_{n-M}`$ and Bob's is within $`O_M(n^{-1/2})`$ of $`B_n`$ by the exclusive-click estimate. Alice's count is also this close to $`B_n`$, by summing the unit-translation bound over at most $`M`$ extra successes. Conditioning further on parity costs at most a factor two. Both parities are fair. The exterior counts of Alice under $`V`$ come from $`n-M`$ detected words, with zeros added. Their true kernel is close in averaged distance to $`H_{n-M,0}`$, which differs from $`H_{n,0}`$ by $`O_M(n^{-1/2})`$ by the same translation argument on its two binomials. Bob's ordinary averaged kernel estimate transfers by his marginal bound. These observations justify using $`V`$ both at the designated corner and when only one of its counts appears elsewhere in the table.

### Moving discrepancy mass

For large $`n`$ let $`d=(1-3a)/9\gt0`$. The coupling uses one incomplete row with probability $`3a`$ and otherwise a complete table. With uniform designation the local law minus the target at each context is $`d(V-P)`$ up to vanishing total variation error.

When the incomplete row has exactly $`M`$ misses, its three discrepancies have odd total because Bob is complete. Replace a fraction of the uniform odd masks on that row by uniform single discrepancies. The marginal discrepancy probability drops from $`1/2`$ toward $`1/3`$. Other rows still have zero discrepancies and the two-completion property is unchanged. The same conditional sampling proof adds $`t(U_0-U_1)`$ to the signed error, where we choose

```math
t=\min\left\{\frac d2,\frac{\Pr(\text{Alice misses exactly }M)}6\right\}.
```

Indeed a fixed row is the incomplete one with exactly $`M`$ misses with the physical probability in this expression. On that row the two conditional corner marginals remain within the stated binomial error for either discrepancy. The other cells therefore cost only the existing vanishing error.

Now use bars for projection modulo $`M`$. The signed difference becomes

```math
(d-t)\overline U_1+t\overline U_0-d\overline P
```

up to vanishing error. Both $`\overline U_0`$ and $`\overline P`$ contain a common component, the projected clean law at size $`n-M`$. Under $`U_0`$ ask that the $`M`$ extra Bob words all equal one specified legal word with zero intersection bit. This event has conditional probability $`2\cdot4^{-M}`$ and leaves the shared shots untouched. Under $`P`$ ask that $`M`$ designated shots all equal one particular agreeing pair of words, with probability $`8^{-M}`$. In each case those extra bins disappear under projection. Thus the distance of this local model from the projected target is at most

```math
d-\min\{2t\,4^{-M},\,d\,8^{-M}\}+o(1).
```

Both $`d`$ and $`t`$ have positive limits, the latter because the miss probability at exactly $`M`$ tends to $`e^{-\lambda}\lambda^M/M!`$. The full distance is at least $`d`$. This proves a strict loss for every fixed modulus. An absorbing flag keeps precisely the distinction that wraparound can erase.
