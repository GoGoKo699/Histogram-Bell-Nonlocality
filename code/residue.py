"""Exact integer counters and a numerical local-distance LP for finite supports.

The caller supplies the support of a fixed quantum behavior. Rank checks
alone do not certify this physical promise. See README.md for the interface.
"""

from dataclasses import dataclass
from itertools import combinations, product
from math import lcm, prod

from sympy import Matrix, ZZ, eye, zeros
from sympy.matrices.normalforms import (
    hermite_normal_form as hnf,
    invariant_factors,
    smith_normal_decomp,
)


@dataclass
class Cell:
    coords: tuple        # indices of this context's reduced count coordinates
    base: tuple          # b_c
    differences: Matrix  # column basis of L_c
    projected: Matrix    # column basis of D_c
    index: int           # [L_c : D_c]


@dataclass
class Analysis:
    H: Matrix
    cells: dict
    modulus: int


def _factors(matrix):
    return [abs(int(s)) for s in invariant_factors(matrix, domain=ZZ) if s]


def _constraint(H, coords, L):
    """Intersect H with the inverse image of L, without saturating L."""
    block = H[list(coords), :].row_join(-L)
    diag, _, right = smith_normal_decomp(block, domain=ZZ)
    rank = sum(1 for i in range(min(diag.shape)) if diag[i, i])
    # The free columns of the right change of basis span the *integer* kernel.
    return hnf(H * right[:H.cols, rank:])


def _quotient_rows(d, coords, D):
    """Eliminate unit Smith rows from the presentation of Z^d_c / D."""
    diag, left, _ = smith_normal_decomp(D, domain=ZZ)
    rows = []
    for j in range(D.rows):
        s = abs(int(diag[j, j])) if j < D.cols else 0
        if s == 1:
            continue
        row = [0] * d
        for i, k in enumerate(coords):
            row[k] = int(left[j, i])
        rows.append((row, s))
    return rows


def _subset_exponent(rows, d):
    # Each nonunit Smith relation lives in its own context coordinate.
    matrix = zeros(len(rows), d + len(rows))
    for j, (row, s) in enumerate(rows):
        for k, v in enumerate(row):
            matrix[j, k] = v
        matrix[j, d+j] = s
    return lcm(*_factors(matrix))


def analyse(sizes, supports):
    """Compute an admissible M, not necessarily the smallest.

    sizes lists output counts by setting. Use a separate setting index for
    each party and input. supports maps a tuple of jointly used settings
    to an iterable of their allowed output tuples, with labels starting at 0.
    """
    if not sizes or not supports or any(type(a) is not int or a < 1 for a in sizes):
        raise ValueError("Provide positive alphabet sizes and nonempty contexts")
    d = sum(a-1 for a in sizes)
    locations = iter(range(d))
    blocks = [tuple(next(locations) for _ in range(a-1)) for a in sizes]
    H = eye(d)
    data = {}
    for context, outcomes in supports.items():
        if (not context or len(set(context)) != len(context)
                or any(i not in range(len(sizes)) for i in context)):
            raise ValueError("Invalid measurement indices")
        outcomes = sorted(set(map(tuple, outcomes)))
        if not outcomes or any(len(x) != len(context) for x in outcomes):
            raise ValueError("Missing or malformed joint outputs")
        for j, i in enumerate(context):
            if {x[j] for x in outcomes} != set(range(sizes[i])):
                raise ValueError("Trim unused marginal outcomes and relabel from zero")
        coords = tuple(k for i in context for k in blocks[i])
        steps = [tuple(int(x[j] == k) for j, i in enumerate(context)
                       for k in range(sizes[i]-1)) for x in outcomes]
        base = steps[0]
        L = hnf(Matrix(len(base), len(steps)-1,
                       lambda i, j: steps[j+1][i] - base[i]))
        H = _constraint(H, coords, L)
        data[context] = coords, base, L

    M, cells, relations = 1, {}, []
    for context, (coords, base, L) in data.items():
        D = hnf(H[list(coords), :])
        if D.cols != L.cols:
            raise ValueError("Projected rank defect violates the covariance premise")
        factors = _factors(D)
        index = prod(factors) // prod(_factors(L))
        cells[context] = Cell(coords, base, L, D, index)
        M = lcm(M, *factors)
        rows = _quotient_rows(d, coords, D)
        if rows:
            relations.append(rows)
    for size in range(1, len(relations)+1):
        for subset in combinations(relations, size):
            M = lcm(M, _subset_exponent([r for group in subset for r in group], d))
    return Analysis(H, cells, M)


def _quotient(basis, M):
    """Represent Z^r / (basis + M Z^r) by an upper triangular HNF box."""
    Q = hnf(basis.row_join(M * eye(basis.rows)))
    diag = [int(Q[i, i]) for i in range(Q.rows)]
    columns = [[(k, int(Q[k, i])) for k in range(i) if Q[k, i]]
               for i in range(Q.rows)]

    def reduce(values):
        v = list(values)
        for i in reversed(range(len(v))):
            scale, v[i] = divmod(v[i], diag[i])
            if scale:
                for k, entry in columns[i]:
                    v[k] -= scale * entry
        return tuple(v)

    return diag, reduce


def _labels(cell, n, M):
    """Enumerate the target cosets by the action of the support generators."""
    _, reduce = _quotient(cell.projected, M)
    start = reduce(n*x for x in cell.base)
    generators = [tuple(map(int, col)) for col in cell.differences.T.tolist()]
    reached, queue = {start}, [start]
    while queue:
        current = queue.pop()
        for g in generators:
            y = reduce(a+b for a, b in zip(current, g))
            if y not in reached:
                reached.add(y)
                queue.append(y)
    return reduce, {x: i for i, x in enumerate(sorted(reached))}


def limit_distance(analysis, n, *, max_tables=100_000):
    """Numerically solve the limiting LP for the residue class n mod M."""
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix

    M = analysis.modulus
    diag, _ = _quotient(analysis.H, M)
    if prod(diag) > max_tables:
        raise ValueError(f"{prod(diag)} table orbits exceed max_tables")
    # Average each table over H mod M. Orbit labels outside the target
    # support never contribute to the overlap, so one sentinel suffices.
    targets = [(c.coords, *_labels(c, n % M, M)) for c in analysis.cells.values()]
    signatures = sorted({
        tuple(labels.get(reduce(x[i] for i in coords), -1)
              for coords, reduce, labels in targets)
        for x in product(*(range(k) for k in diag))
    })
    # Variables are table weights, overlaps (one per good label), and t.
    # Each context has TV <= t iff its total overlap is at least 1-t.
    count = len(signatures)
    bounds = [(0, 1)] * count
    entries, rhs = [], []
    for c, (_, _, labels) in enumerate(targets):
        offset, first = len(bounds), len(rhs)
        for i, signature in enumerate(signatures):
            if signature[c] >= 0:
                entries.append((first + signature[c], i, -1))
        for j in range(len(labels)):
            entries.append((first+j, offset+j, 1))
            entries.append((first+len(labels), offset+j, -1))
            bounds.append((0, 1 / len(labels)))
            rhs.append(0)
        entries.append((len(rhs), -1, -1))
        rhs.append(-1)
    t = len(bounds)
    bounds.append((0, 1))
    rows, cols, vals = zip(*entries)
    matrix = coo_matrix((vals, (rows, [t if k == -1 else k for k in cols])),
                        shape=(len(rhs), t+1)).tocsr()
    objective = np.zeros(t+1)
    objective[t] = 1
    normalize = np.zeros((1, t+1))
    normalize[0, :count] = 1
    result = linprog(objective, A_ub=matrix, b_ub=rhs, A_eq=normalize,
                     b_eq=[1], bounds=bounds, method="highs")
    if not result.success:
        raise RuntimeError(result.message)
    return float(result.fun)


def count_stream(alphabet_size, modulus, observations):
    """One laboratory, one setting. The known batch size fixes the last bin."""
    if alphabet_size < 1 or modulus < 1:
        raise ValueError("Alphabet size and modulus must be positive")
    counts = [0] * (alphabet_size - 1)
    for value in observations:
        if value not in range(alphabet_size):
            raise ValueError("Output outside the measurement alphabet")
        if value != alphabet_size - 1:
            counts[value] = (counts[value] + 1) % modulus
    return tuple(counts)


def magic_square(loss="none"):
    """Ideal square or its support at any common efficiency strictly in (0,1)."""
    if loss not in {"none", "shared", "independent"}:
        raise ValueError("Unknown loss model")
    words = list(product(range(2), repeat=3))
    even, odd = [[w for w in words if sum(w) % 2 == p] for p in (0, 1)]
    contexts = {}
    for i, j in product(range(3), repeat=2):
        pairs = {(a, b) for a, b in product(range(4), repeat=2)
                 if even[a][j] == odd[b][i]}
        if loss != "none":
            pairs.add((4, 4))
        if loss == "independent":
            pairs.update((k, 4) for k in range(4))
            pairs.update((4, k) for k in range(4))
        contexts[i, 3+j] = pairs
    return [4 if loss == "none" else 5] * 6, contexts


if __name__ == "__main__":
    for model in ("none", "shared", "independent"):
        result = analyse(*magic_square(model))
        print(model, "M =", result.modulus, "indices =",
              sorted({c.index for c in result.cells.values()}))
        print("limiting distances from residue 0 onwards",
              [limit_distance(result, r) for r in range(result.modulus)])
