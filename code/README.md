# Computing the counters and the limiting gap

[Overview](../README.md) · [Lattice proof](../science/scalar-lift.md) · [Magic square](../science/magic-square.md)

Run the following commands from the project root. The tested environment used Python 3.12.16, SymPy 1.14.0, NumPy 2.3.5 and SciPy 1.17.0.

```sh
python3 -m pip install sympy==1.14.0 numpy==2.3.5 scipy==1.17.0
python3 -B code/residue.py
python3 -B -m unittest discover -s code -p test_residue.py -v
```

[The solver](residue.py) constructs the integer lattices from the single-shot support. It then solves a finite linear program with floating-point HiGHS. [The tests](test_residue.py) compare these values with separate parity arguments to absolute tolerance 1e-9. The fractions below are analytical predictions. Residue zero refers to a sequence of increasing batch sizes divisible by the modulus.

| Square | Modulus | Index of each projected lattice in its context lattice | Table orbits | Limit at residue 0 | Limit at residue 1 |
|---|---|---|---|---|---|
| Ideal | 2 | 1 | 512 | 0 | 1/9 |
| Shared loss | 2 | 2 | 16,384 | 1/18 | 1/18 |
| Independent loss | 1 | 1 | 1 | 0 | — |

## Supply a support

In a Python session in this directory, give each party and setting pair its own integer index. List the number of outcomes for each index. A context selects the measurements made together. Its allowed output tuples follow the same order. Labels run from zero to one below the alphabet size. Remove unused marginal outcomes consistently first.

```python
from residue import analyse, count_stream, limit_distance, magic_square

sizes, support = magic_square("none")
assert sizes == [4] * 6
assert len(support[0, 3]) == 8
result = analyse(sizes, support)
print(result.modulus, limit_distance(result, 1))
print(count_stream(sizes[0], result.modulus, iter([0, 1, 1, 3, 2])))
```

The last line returns `(1, 0, 1)`. Each laboratory can discard the final bin because the batch size is known. For the ideal square this leaves three parity bits. A unit modulus can discard every bin when only the limiting distance matters.

The input must come from a fixed quantum experiment or otherwise satisfy the covariance hypothesis of the theorem. The rank test detects some inconsistent inputs. Passing it does not establish quantum realizability. The calculation does not give a finite-batch error estimate or cover probabilities that vary with batch size.

## Why the smaller linear program works

The code intersects the simultaneous lattice constraints one at a time. Free columns of the right Smith transformation generate the integral kernel. Column Hermite form then removes redundant generators. To compute the exponent for a subset of contexts, the code first changes the coordinates of each projected lattice to Smith form. A unit relation removes its entire row. Every remaining row retains both its transformed global projection and its own diagonal relation. These operations preserve the torsion of the presented quotient.

Write the global reduced dimension as $`d`$. Average a deterministic table over uniform translations by $`H`$ modulo $`M`$. This randomization is local because the parties can draw the translation before receiving their settings. The target limit is invariant in every context, so averaging cannot increase any total variation distance. It therefore suffices to enumerate the quotient

```math
\mathbb Z^d/(H+M\mathbb Z^d).
```

A translated table gives a uniform law on one orbit in each context. The orbit is a coset of $`D_c+M\mathbb Z^{d_c}`$. The corresponding target is uniform across its supported orbits because all have equal size. The code enumerates those labels from the base point and the context difference generators. Labels outside the support contribute zero overlap. Tables with identical lists of supported labels and misses can be merged.

For a mixture of tables, give each supported orbit an overlap variable bounded above by both its target mass and its mass under the mixture. Requiring the overlaps in every context to sum to at least $`1-t`$ and minimizing $`t`$ gives the largest context distance at the optimum.

The number of subset presentations can grow exponentially in the number of contexts. The table count before grouping can reach $`M^d`$. The default `max_tables=100_000` limits explicit orbit enumeration and can be changed in `limit_distance`. These offline costs are separate from the one counter update per recorded shot.
