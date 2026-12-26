# How many independent replacements erase the odd-batch gap?

[Overview](../README.md) · [Square and notation](magic-square.md) · [Sharper error bound](tilt.md)

Keep the magic-square settings. On each shot, with probability $`p`$ discard the pair of words and substitute two independent uniform words of the correct respective parities. The substitution is unflagged. All random choices are independent across shots. This is a convex mixture of a quantum behavior and a product behavior. The parameter $`p`$ can change with the batch size.

## Uniform bound

Put $`q=(1-(1-p)^n)/2`$. Define $`[z]_+=\max(0,z)`$ and

```math
d_n(p)=\left[\frac{\mathbf 1_{\{n\text{ odd}\}}}{9}-q\right]_+ .
```

The distance $`\Delta_n(p)`$ to the local set obeys

```math
d_n(p)\le\Delta_n(p)\le d_n(p)+2c/\sqrt n
```

with the absolute constant from the [one-line estimate](magic-square.md#a-conditional-approximation-for-one-line). The [signed correction](tilt.md) further bounds the excess by $`C\exp(-c' n^{1/3})`$ uniformly in $`p`$. The proof here already gives the limit.

On odd batches with $`np\to\lambda`$ finite, the limit is

```math
\left[\tfrac19-\tfrac12(1-e^{-\lambda})\right]_+ .
```

It reaches zero at $`\lambda=\log(9/7)`$. On even batches it is always zero in the limit. If $`np\to\infty`$ both limits vanish. The replacement probability at which the lower bound disappears in a finite odd batch is $`1-(7/9)^{1/n}`$. The bound alone does not establish a threshold for exact histogram locality.

With [independent losses as well](independent-loss.md), this discrepancy probability applies on pairs of complete reports. An exclusive click makes the discrepancy fair on the other typical pairs. The detector must then distinguish a complete batch from an incomplete one.

## The bit that matters

At the intersection of the selected row and column, the second bit equals the first plus a random flip modulo two. The flip probability is $`p/2`$ because the independent replacement still agrees half the time. The whole flip string is independent of either side's bit string separately. Consequently the two intersection counts $`X,Y`$ each have the fair binomial law $`B_n`$, and the indicator

```math
E=(X+Y)\bmod 2
```

is independent of each count separately, with probability $`q`$ of being one. This follows by multiplying the $`n`$ single-shot expectations of the flip sign. Given both corner counts the other counts have the two independent kernels $`C_{n,0}`$ and $`C_{n,1}`$ from the square calculation. Indeed, conditional on the two corner bit strings, each side still has an independent fair choice of legal completion at each shot.

In every deterministic histogram table the nine discrepancy bits sum modulo two to $`n\bmod 2`$. Thus for odd $`n`$ the average discrepancy probability is at least $`1/9`$. The discrepancy event alone gives the lower bound.

## Simulating all nine settings together

Write $`q'=q+d_n(p)`$. Draw a binary matrix $`E`$ with the required total parity and each entry equal to one with probability $`q'`$. For odd $`n`$ mix uniform masks of weights one and nine. For even $`n`$ use weights zero and eight. Choose the mixture to have mean weight $`9q'`$, which lies between the two weights in each case.

Given this mask, choose uniformly a parity matrix $`A`$ with all row sums even and column sums $`n-\sum_i E_{ij}`$ modulo two. Set $`B=A+E`$ modulo two. Its columns have the correct parity for Bob. In each cell independently given the parities, draw integer counts $`(X_{ij},Y_{ij})`$ from the true corner law conditioned on their two parity bits $`(A_{ij},B_{ij})`$. When $`p=0`$ and a mismatch is required, use independent fair binomials conditioned on those parities. This case has no mass in the target.

At a fixed cell the conditional marginal of each count is $`B_n`$ restricted to its own parity. This follows from independence of the discrepancy and each count. For any fixed mask, all admissible patterns on one observed row of $`A`$ and one observed column of $`B`$ have exactly two completions. Given the corner parities, the other two parities on either visible line are therefore independently uniform subject to that line sum. After filling counts, the outside pairs have the independent $`H_{n,0}`$ and $`H_{n,1}`$ kernels. This conclusion is independent of which mask produced the corner.

Only the weight of the two disjoint discrepancy classes at the corner has changed, costing $`|q'-q|`$ in total variation. At the true weights, replacing the two conditional kernels by $`H`$ costs at most $`2c/\sqrt n`$. Converting invalid counts locally to legal reports is contractive. This constructs a simultaneous local table and proves the bound.

**A smaller observation.** If each laboratory returns just the three parities of the counts of ones in its three positions, the distance equals $`d_n(p)`$ exactly at every size. The same mismatch event proves necessity. The two matrices in the construction already reproduce the uniform admissible line parities at a given discrepancy, so the upper bound needs no count filling. These three bits satisfy one fixed relation. They can be stored in two bits per laboratory, even though four word counts reduced modulo two would leave three independent storage positions.

The scale $`p\sim 1/n`$ cannot be extracted by inserting a changing box into a theorem with a box-dependent constant. The argument here counts flips directly.
