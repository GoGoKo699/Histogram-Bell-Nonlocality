# How much locality distance survives reduction modulo an integer?

[Overview](../README.md) · [Model and definitions](model.md)

## Fixed-box theorem

Fix a finite Bell experiment and a single box $`P`$. At each context $`c`$, take $`n`$ independent samples from $`P_c`$ and return each party's local histogram. Write $`P_n`$ for this box and $`P_n^{(M)}`$ for its reduction modulo $`M`$. One count per setting is redundant because the total is $`n`$, so we omit it throughout. Write $`\Delta_n`$ and $`\Delta_n^{(M)}`$ for the respective distances to locality, minimizing over local boxes the maximum, over contexts, of the total variation distance.

**Theorem.** Suppose the one-shot means agree on shared settings and the one-shot count covariances admit a common positive semidefinite completion. Every quantum box satisfies these hypotheses. There is a positive integer $`M`$, computable from the supports alone, such that

```math
0\le \Delta_n-\Delta_n^{(M)}\le C_P n^{-1/2}.
```

For each $`r\in\mathbb Z/M\mathbb Z`$ there is a finite box $`B_r`$ determined by the supports, with

```math
\big|\Delta_n-\Delta(B_{n\bmod M})\big|\le C'_P n^{-1/2}.
```

Here $`\Delta(B)`$ uses the same maximum over contexts. Throughout, $`O_P`$ denotes a deterministic bound whose constant may depend on the fixed box, including its nonzero probabilities. The theorem concerns the optimized distance. It gives no such approximation for the value of an arbitrarily prescribed Bell functional.

The proof has two distinct lifting steps. First we lift one deterministic residue table to integer counts near their means, matching a coarser label at every compatible context. Then we add a single random fluctuation whose projections approximate the correct conditional laws. Only the second step uses a quantitative central limit estimate.

## 1. Support lattices and the common Gaussian

Use one block of reduced count coordinates for each party-setting pair. Write $`\mathbb Z^d`$ for the resulting table lattice, $`\pi_c`$ for extraction of the blocks measured at $`c`$, and $`d_c`$ for the target dimension. Let $`Y_c`$ be the concatenation of the reduced one-hot vectors from a single sample at $`c`$. An omitted outcome contributes the zero vector in its block. Write $`\mu`$ for the table of means, so $`\mu_c=\pi_c\mu=\mathbb E Y_c`$, and let $`\Sigma_c`$ be the covariance of $`Y_c`$.

Choose $`b_c`$ in the support of $`Y_c`$ and put

```math
\begin{aligned}
L_c&=\sum_{y\in\mathrm{supp}(Y_c)}\mathbb Z(y-b_c),
\\ V_c&=\mathrm{span}_{\mathbb R} L_c,\\
H&=\{h\in\mathbb Z^d:\pi_c h\in L_c\ \text{for all }c\},
\\ W&=\mathrm{span}_{\mathbb R}H,\qquad D_c=\pi_cH .
\end{aligned}
```

In particular $`P_{n,c}`$ is supported on $`nb_c+L_c`$. Also

```math
W=\{w\in\mathbb R^d:\pi_c w\in V_c\ \text{for all }c\}.
```

Indeed, the right side has a rational basis by elimination over the rationals. For each basis vector, express every projection as a rational linear combination of the generators of $`L_c`$. A common denominator for these coefficients and the vector itself gives a multiple in $`H`$. The reverse inclusion follows from the definition.

A completion is a real symmetric matrix $`\Sigma\succeq 0`$ with $`\pi_c\Sigma\pi_c^{\mathsf T}=\Sigma_c`$ for every $`c`$. To see why one exists in the quantum case, first represent all measurements by projectors on a common extension. For a local POVM $`(E_a)_a`$, the map

```math
v\longmapsto\sum_a \sqrt{E_a}\,v\otimes |a\rangle
```

is an isometry. Use one ancilla per party, initialized in the same blank state for every local setting. Each setting has its own unitary taking the blank subspace to this isometry, obtained by extending orthonormal bases. Allow a separate blank level and enough outcome levels for every setting, so both orthogonal complements have the same dimension even in infinite dimension. Conjugating the outcome projections by that unitary gives a projective measurement with the desired compression, assigning unused levels to any outcome. The extensions act locally, so all context probabilities are preserved.

Let $`\psi`$ purify the extended state, and denote the retained outcome projectors by $`F_i`$ in global coordinate order. Take the real Gram matrix of

```math
(F_i-\mu_i I)\psi.
```

Within one setting the projectors are mutually orthogonal and idempotent. Between parties their products give the joint probabilities. Taking real parts of the inner products therefore gives precisely the required blocks. The same argument works for a commuting-operator realization by using separate party ancillas and local unitary dilations. For example, if $`J`$ is the isometry above, the block matrix

```math
\begin{pmatrix}0&J^*\\ J&I-JJ^*\end{pmatrix}
```

on the blank summand plus the outcome summands is a self-adjoint unitary, with entries in the algebra of that party. One can equivalently use the real part of the state's expectation of products of centered projectors in place of vector inner products.

We return to an arbitrary box with a completion. Let $`G`$ be a centered Gaussian with covariance $`\Sigma`$. For any vector $`u`$, the variance of $`u^{\mathsf T}Y_c`$ vanishes exactly when $`u`$ annihilates $`L_c`$. Thus $`\pi_c G`$ has support exactly $`V_c`$. Simultaneously $`G\in W`$ almost surely, so $`\pi_c W=V_c`$. Consequently $`D_c`$ has full rank in $`L_c`$ and

```math
q_c=[L_c:D_c]\lt\infty .
```

We will use nonsingularity only on the individual spaces $`V_c`$. The Gaussian on $`W`$ can be singular.

## 2. A modulus that allows simultaneous lifting

For a subset $`S`$ of contexts let $`\pi_S`$ stack the projections, retaining repeated coordinates. Set

```math
E_S=\bigoplus_{c\in S}\mathbb Z^{d_c},
\qquad
A_S=\pi_S\mathbb Z^d+\bigoplus_{c\in S}D_c\ \subseteq E_S .
```

Take $`M`$ divisible by the exponents of the torsion subgroups of every $`\mathbb Z^{d_c}/D_c`$ and every $`E_S/A_S`$. Use exponent one for trivial torsion. These integers are finite and can be read from Smith normal forms. All the lattices used to choose $`M`$ are specified by supports.

Here is the elementary fact behind both uses of $`M`$. For any one of these sublattices $`F`$ in its ambient lattice $`E`$, the torsion subgroup of $`E/F`$ is $`(E\cap\mathrm{span}_{\mathbb R}F)/F`$, by rational elimination. It follows that

```math
(\mathrm{span}_{\mathbb R}F)\cap ME\ \subseteq\ F .
```

Fix a deterministic table $`a\in(\mathbb Z/M\mathbb Z)^d`$. Call $`c`$ good if $`\pi_c a`$ belongs to the reduction of $`nb_c+L_c`$. At such a context choose a representative $`t_c\in nb_c+L_c`$ of $`\pi_c a`$. Its label $`t_c+D_c`$ is unique since the difference of any two choices lies in $`V_c\cap M\mathbb Z^{d_c}\subseteq D_c`$.

Let $`S`$ be the set of good contexts and stack the $`t_c`$ into $`t`$. We have

```math
t\in \pi_S(n\mu)+\bigoplus_{c\in S}V_c
\ \subseteq\ \mathrm{span}_{\mathbb R} A_S,
\qquad t\in \pi_S\mathbb Z^d+ME_S .
```

The first membership uses $`\mu_c-b_c\in V_c`$. For the second, lift $`a`$ arbitrarily to an integer table. Subtracting its stacked projection leaves a vector in $`(\mathrm{span}_{\mathbb R} A_S)\cap ME_S`$, hence in $`A_S`$. Thus $`t\in A_S`$, which provides an integer table $`h_0`$ satisfying $`\pi_c h_0\in t_c+D_c`$ for all $`c\in S`$.

Moreover, $`h_0-n\mu`$ lies in the space

```math
W_S=\{w:\pi_c w\in V_c\ \text{for }c\in S\}.
```

The group $`H_S=\{v\in\mathbb Z^d:\pi_c v\in D_c\ \text{for }c\in S\}`$ is a full lattice there, by the same rational basis argument as for $`W`$. Subtract an element of $`H_S`$ to place $`h_0-n\mu`$ in a bounded fundamental cell. Since there are finitely many $`S`$, the resulting table $`h`$ satisfies, uniformly in $`n,a`$,

```math
\|h-n\mu\|\le C,\qquad \pi_c h\in t_c+D_c\quad(c\in S).
```

Only the labels must be preserved. Insisting that the lift reproduce every original residue would impose stronger arithmetic conditions.

## 3. A lattice estimate in total variation

On the real span of any lattice $`\Lambda`$ use Lebesgue measure normalized to give its fundamental cell volume one. Use the translated measure on affine copies. For a rank-zero lattice use unit point mass. A basis cell is the half-open parallelotope of a lattice basis with coefficients in $`[-1/2,1/2)`$. Rounding to a lattice means taking the unique point whose translated cell contains the argument.

We first record a bound for sampling a Gaussian density $`g_n`$ with mean $`m`$ and covariance $`nQ`$ on such a space of dimension $`k`$, with $`Q`$ fixed and positive definite there. For any fixed $`R`$ and any translate $`T`$ of the lattice in that space,

```math
\sum_{y\in T}\sup_{\|v\|\le R}
|g_n(y+v)-g_n(y)|\le C_R n^{-1/2}.
\qquad(1)
```

Indeed, the gradient throughout the ball about $`y`$ is bounded by $`C_R n^{-(k+1)/2}\exp(-a\|y-m\|^2/n)`$ for some $`a>0`$. This follows by differentiating the Gaussian and absorbing the linear factor in a wider Gaussian. The exponential sums to $`O(n^{k/2})`$ uniformly in translations, by integrating a wider Gaussian on the bounded cells about the lattice points. Apply the mean value bound. In dimension zero the left side vanishes. In particular the law of a rounded Gaussian differs in $`\ell^1`$ from the sampled density by $`O(n^{-1/2})`$, by integrating (1) over the cell. Sampled densities below need not have total mass exactly one.

**Local limit estimate.** For a fixed context suppress the subscript $`c`$. Let $`g_{n,L}`$ denote the Gaussian density with mean $`n\mu_c`$ and covariance $`n\Sigma_c`$ on $`nb+V`$, normalized using $`L`$. Then

```math
\sum_{y\in nb+L}|P_{n,c}(y)-g_{n,L}(y)|=O_P(n^{-1/2}).
\qquad(2)
```

Here is a proof accounting for arbitrary holes in the one-shot support. List the distinct supported vectors as $`y_0=b,y_1,\ldots,y_s`$ with positive probabilities $`p_i`$. The case $`s=0`$ is deterministic. Let $`K=(K_1,\ldots,K_s)`$ count occurrences of the last $`s`$ categories, with $`K_0=n-\sum_{i=1}^s K_i`$. Put $`p=(p_1,\ldots,p_s)^{\mathsf T}`$ and $`Q=\mathrm{diag}(p)-pp^{\mathsf T}`$. We first approximate the mass of $`K`$ on $`\mathbb Z^s`$ by the sampled density $`f_n`$ of $`N(np,nQ)`$.

For an integer vector $`k`$, use the same convention for $`k_0`$ and put $`u_i=k_i/n`$, $`z_i=(k_i-np_i)/\sqrt n`$ including $`i=0`$. When $`\max_i|u_i-p_i|\le \frac12\min_i p_i`$, Stirling's formula with remainder $`O(1/k_i)`$ in the logarithm gives, for large $`n`$,

```math
\begin{aligned}
\Pr(K=k)
 &= (2\pi n)^{-s/2}\left(\prod_{i=0}^s u_i\right)^{-1/2}
 e^{-n\sum_i u_i\log(u_i/p_i)}(1+O_P(n^{-1})),\\
f_n(k)
 &= (2\pi n)^{-s/2}\left(\prod_{i=0}^s p_i\right)^{-1/2}
 e^{-\frac12\sum_i z_i^2/p_i}.
\end{aligned}
```

The second identity follows from $`\det Q=\prod_{i=0}^s p_i`$ and $`Q^{-1}=\mathrm{diag}(1/p_i)_{i=1}^s+\mathbf 1\mathbf 1^{\mathsf T}/p_0`$. Both nonnegative quantities in the exponents are at least $`a\|z\|^2`$ for some $`a>0`$, by the positive second derivative of $`u\log u`$ on this region and $`\sum_i z_i=0`$. Taylor expansion with bounded third derivatives bounds their difference by $`C\|z\|^3/\sqrt n`$. The product prefactors after removing $`(2\pi n)^{-s/2}`$ differ by at most $`C\|z\|/\sqrt n`$. Applying the mean value theorem to the exponential gives

```math
|\Pr(K=k)-f_n(k)|
\le C n^{-(s+1)/2}(1+\|z\|^3)e^{-a\|z\|^2}.
```

Summing costs $`O_P(n^{-1/2})`$ by the Gaussian sum bound used in (1). Outside this region the multinomial mass is $`O_P(n^{-1})`$ by Chebyshev's inequality for each count. The sampled Gaussian tail is exponentially small by the same sum bound after reserving half the exponent. This proves the claimed $`\ell^1`$ approximation for $`K`$.

The map $`T k=\sum_{i=1}^s k_i(y_i-b)`$ takes $`\mathbb Z^s`$ onto $`L`$. Lift a basis of $`L`$ to $`\mathbb Z^s`$ and append a basis of the integer kernel. Together these are a lattice basis, since subtracting the lift of the image leaves a unique kernel element. In this basis rounding commutes exactly with $`T`$ using the chosen basis of $`L`$. By (1) the mass of $`K`$ is within $`O_P(n^{-1/2})`$ in $`\ell^1`$ of this rounded Gaussian. Push forward by $`k\mapsto nb+Tk`$, which contracts $`\ell^1`$. The continuous image has the required mean and covariance. Applying (1) to the image proves (2).

On a label $`J=t+D_c\subseteq nb_c+L_c`$ write $`g_{n,D_c}=q_c g_{n,L_c}`$ for the same Gaussian density in the measure normalized using $`D_c`$. The factor is $`q_c`$ because a $`D_c`$ cell has $`L_c`$-volume $`q_c`$. Equations (1) and (2) give, uniformly over labels,

```math
\begin{aligned}
P_{n,c}(J)&=q_c^{-1}+O_P(n^{-1/2}),\\
\sum_{y\in J}\big|P_{n,c}(y\mid J)-g_{n,D_c}(y)\big|
 &= O_P(n^{-1/2}).
\end{aligned}
\qquad(3)
```

Indeed, the sampled $`D_c`$ density sums to $`1+O_P(n^{-1/2})`$ on $`J`$, and the first line bounds the conditioning denominator away from zero for all sufficiently large $`n`$.

## 4. One rounding rule for all contexts

Choose a basis cell $`E`$ of $`H`$ in $`W`$ and denote its rounding map by $`R_H`$. For each context let

```math
N_c=W\cap\ker\pi_c,\qquad K_c=H\cap N_c .
```

A basis of $`D_c`$ lifted to $`H`$, together with a basis of $`K_c`$, gives a basis of $`H`$ as in the proof of (2). Thus $`K_c`$ spans $`N_c`$. In these coordinates the measure on $`W`$ normalized using $`H`$ factors as the corresponding measures on $`N_c`$ and $`V_c`$ normalized using $`K_c`$ and $`D_c`$. In particular there is no extra volume factor in fiber integration.

Independently for every $`c`$, draw $`U_c`$ uniformly in a basis cell of $`K_c`$, independently of $`G`$. Define the single random table

```math
Z=R_H\left(\sqrt n\,G+\sum_c U_c\right).
```

Fix $`c`$ and condition on $`X=\sqrt n\,G+\sum_{j\ne c} U_j`$. For $`y\in D_c`$ choose $`z_0\in H`$ with $`\pi_c z_0=y`$. If $`E_c`$ is the cell used for $`U_c`$, then

```math
\begin{aligned}
\Pr(\pi_c Z=y\mid X)
&=\sum_{k\in K_c}\int_{E_c}\mathbf 1_E(X+u-z_0-k)\,du\\
&=\int_{N_c}\mathbf 1_E(X-z_0+v)\,dv\\
&=F_c(\pi_c X-y).
\end{aligned}
```

The second equality uses the tiling of $`N_c`$ by $`E_c-k`$. The integral depends on $`X-z_0`$ only through its projection, defining $`F_c`$ on $`V_c`$. This function is nonnegative, supported on the bounded set $`\pi_c E`$ up to its boundary, and has integral one by the measure factorization.

For a good context of the lifted table $`h`$ put $`J=\pi_c h+D_c`$ and $`s=\pi_c(h-n\mu)+\sum_{j\ne c}\pi_c U_j`$. Then $`s\in V_c`$ is bounded uniformly and independent of $`G`$. Integrating the last display over the projected Gaussian gives, for $`y\in J`$,

```math
\Pr(\pi_c(h+Z)=y)
=\mathbb E_s\int_{V_c}F_c(v)\,g_{n,D_c}(y+v-s)\,dv .
```

All shifts $`v-s`$ in the integral are bounded. Equations (1) and (3) therefore give

```math
d_{\mathrm{TV}}\big(\mathcal L(\pi_c(h+Z)),P_{n,c}(\cdot\mid J)\big)
=O_P(n^{-1/2}).
\qquad(4)
```

The bound is uniform over tables and their good contexts. It includes rank zero, where the projection is deterministic. Fiber integration took place before averaging over $`G`$, so no density on the whole of $`W`$ was required.

Finally, replace any invalid local count block by a fixed valid histogram of total $`n`$ for that setting. This deterministic blockwise map leaves the true conditional laws unchanged and contracts total variation. Thus (4) continues to hold after correction.

## 5. Comparing the two local polytopes

Local processing by reduction modulo $`M`$ gives $`\Delta_n^{(M)}\le\Delta_n`$. For the other direction take an optimal local residue box $`Q`$, realized as a probability distribution on deterministic tables $`a`$. Such an optimum exists by compactness. Apply the lift, rounding and correction above to each table. This produces a distribution on valid deterministic histogram tables and hence a local box $`\widehat Q`$.

Fix a context. Coarsen the residue outputs by sending good outputs to their label $`J`$ and bad ones to a single extra symbol. The resulting true and local masses on the labels are $`p_J=P_{n,c}(J)`$ and $`w_J`$, respectively. The true mass at the extra symbol is zero. For sufficiently large $`n`$, replace the laws of all lifted good tables in this context by $`P_{n,c}(\cdot\mid J)`$ and leave the bad ones alone. This auxiliary context law differs from $`\widehat Q_c`$ by at most $`C_P n^{-1/2}`$ by (4) and convexity. Its overlap with $`P_{n,c}`$ is at least $`\sum_J\min(p_J,w_J)`$, because the true conditional laws occupy disjoint labels. The latter sum is exactly the overlap after coarsening, hence at least the original residue overlap. Since total variation is one minus overlap,

```math
d_{\mathrm{TV}}(P_{n,c},\widehat Q_c)
\le d_{\mathrm{TV}}(P_{n,c}^{(M)},Q_c)+C_P n^{-1/2}.
```

The auxiliary laws only serve to bound each marginal. The same local box $`\widehat Q`$ works for every context. Taking the maximum proves the first assertion, increasing the constant to cover finitely many small $`n`$.

## 6. The periodic limit

Let $`\overline L_c`$ be the image of $`L_c`$ modulo $`M`$. Define $`B_{r,c}`$ as the uniform distribution on $`rb_c+\overline L_c`$ in the residue group. This is independent of the chosen support point $`b_c`$. The step $`Y_c-b_c`$ modulo $`M`$ has positive probability at zero and generates $`\overline L_c`$. Every nontrivial character of this subgroup therefore has expectation of modulus strictly below one. Indeed, equality would force it to equal its value at zero throughout the generating support.

Fourier inversion on the finite subgroup now bounds the total variation distance from uniform after $`n`$ steps by $`C_P\rho^n`$ with $`0\le\rho\lt 1`$, simultaneously over the finitely many contexts. A trivial subgroup contributes zero error. Translating by $`nb_c`$ gives exactly the comparison of $`P_n^{(M)}`$ with $`B_{n\bmod M}`$. Distance to the local polytope is 1-Lipschitz in maximum-context total variation by the triangle inequality. Combining this with the first assertion proves the periodic estimate.
