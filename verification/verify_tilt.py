"""Exact finite check of the signed correction at n=2, replacement p=1/2.

Run with Python and NumPy. The check covers the proposed mask mixture,
every completion of its labels and all nine observed contexts.
"""

from fractions import Fraction
from itertools import product

import numpy as np


BITS = tuple(product(range(2), repeat=3))
WORDS = [[w for w in BITS if sum(w) % 2 == s] for s in (0, 1)]
B = np.array([1, 2, 1], dtype=np.int64)  # four times the binomial masses
T = np.zeros((2, 3, 3, 3), dtype=np.int64)  # sixteen times the line laws
W_LINE = np.zeros_like(T)
DEN = 20**9  # each conditional cell distribution uses denominator 20


def true_law():
    """Raw two-shot probabilities in units of 1/1024, corner first."""
    for s in (0, 1):
        for a, b in product(WORDS[s], repeat=2):
            T[(s,) + tuple(x+y for x, y in zip(a, b))] += 1
        for u, v, w in product(range(3), repeat=3):
            if (u+v+w) % 2 == 0:
                weight, remainder = divmod(2*T[s, u, v, w], B[u]*B[v]*B[w])
                assert remainder == 0
                W_LINE[s, u, v, w] = weight
        # Sum out any coordinate of the correction at fixed other counts.
        for k in range(3):
            assert np.all(np.tensordot(B, W_LINE[s], axes=(0, k)) == 2)

    # The agreeing pairs have weight 3/32 and disagreeing pairs 1/32.
    shots = [(a+b, 3 if a[0] == b[0] else 1) for a, b in product(*WORDS)]
    raw = np.zeros((3,)*6, dtype=np.int64)
    for (a, r), (b, t) in product(shots, repeat=2):
        raw[tuple(x+y for x, y in zip(a, b))] += r*t
    assert raw.sum() == 1024
    corner = raw.sum(axis=(1, 2, 4, 5))
    # Given both counts, the desired law is a product of two line kernels.
    for x, y in product(range(3), repeat=2):
        lhs = raw[x, :, :, y] * T[0, x].sum() * T[1, y].sum()
        rhs = corner[x, y] * np.multiply.outer(T[0, x], T[1, y])
        assert np.array_equal(lhs, rhs)
    return raw, corner


def cell_laws(corner):
    laws = {}
    for a, b in product(range(2), repeat=2):
        x, y = np.nonzero(corner)
        keep = (x % 2 == a) & (y % 2 == b)
        x, y = x[keep], y[keep]
        raw = corner[x, y]
        w, rem = np.divmod(20*raw, raw.sum())
        assert not np.any(rem)
        for values, parity in ((x, a), (y, b)):
            for k in range(parity, 3, 2):
                assert w[values == k].sum() == 10*B[k]
        laws[a, b] = (x, y, w)
    assert laws[0, 0][2].tolist() == [9, 1, 1, 9]
    return laws


def grouped(indices, weights, size):
    out = np.zeros(size, dtype=np.int64)
    np.add.at(out, indices, weights)
    return out


def verify_labels(laws, a, b):
    cells = [laws[u, v] for u, v in zip(a.flat, b.flat)]
    slots = np.indices([len(w) for _, _, w in cells], dtype=np.int8).reshape(9, -1)
    X, Y, masses = (np.array([cell[k][i] for cell, i in zip(cells, slots)])
                    for k in range(3))
    Q = masses.prod(axis=0)
    assert Q.sum() == DEN
    wa = np.array([W_LINE[0][tuple(X[3*i:3*i+3])] for i in range(3)])
    wb = np.array([W_LINE[1][tuple(Y[j::3])] for j in range(3)])
    W = (wa.sum(axis=0)-2) * (wb.sum(axis=0)-2)
    signed = W * Q
    assert signed.sum() == DEN
    negative = int(-signed[signed < 0].sum())
    assert int(signed[signed > 0].sum()) == DEN + negative
    # Use Python integers for products of denominators in the clipping check.
    change = sum(abs(max(0, int(w))*DEN - int(w)*(DEN+negative))
                 * int(Q[W == w].sum()) for w in np.unique(W))
    assert change == 2 * negative * (DEN+negative)

    observed = np.zeros((9, 3**6), dtype=np.int64)
    for i, j in product(range(3), repeat=2):
        row = [3*i+k for k in range(3) if k != j]
        col = [3*k+j for k in range(3) if k != i]
        c = 3*i+j
        # Group by the entire five exposed pairs, not just by line outcomes.
        label = slots[c].astype(np.int64)
        for k in row+col:
            label = 4*label + slots[k]
        error = signed - Q * wa[i] * wb[j]
        assert not np.any(grouped(label, error, 4**5))
        # Check the full pair marginals for all densities in the tail bound.
        for u in [np.ones_like(Q), *wa]:
            for v in [np.ones_like(Q), *wb]:
                assert not np.any(grouped(slots[c], Q * (u*v-1), 4))
        outcome = X[c].copy()
        for value in (X[row[0]], X[row[1]], Y[c], Y[col[0]], Y[col[1]]):
            outcome = 3*outcome + value
        observed[c] = grouped(outcome, signed, 3**6)
    assert observed.min() >= 0
    return observed, negative, len(Q)


def main():
    raw, corner = true_law()
    laws = cell_laws(corner)
    masks = [np.zeros(9, dtype=int)] + list(1 - np.eye(9, dtype=int))
    mixed = np.zeros((9, 3**6), dtype=np.int64)
    mismatch = (np.arange(3)[:, None] + np.arange(3)) % 2
    conditional = [(raw * (mismatch == bit)[:, None, None, :, None, None]).ravel()
                   for bit in (0, 1)]
    assert [x.sum() for x in conditional] == [640, 384]
    negatives, atoms = [], 0
    for mask in masks:
        total = np.zeros_like(mixed)
        count = 0
        for rows in product(WORDS[0], repeat=3):
            a = np.array(rows)
            b = a ^ mask.reshape(3, 3)
            if np.any(b.sum(axis=0) % 2):
                continue
            visible, r, n = verify_labels(laws, a, b)
            total += visible
            negatives.append(r)
            atoms += n
            count += 1
        assert count == 16
        for c, bit in enumerate(mask):
            target = conditional[bit]
            assert np.array_equal(total[c]*target.sum(), target*(16*DEN))
        # Mismatch marginal 3/8 at each cell under this mask mixture.
        mixed += (37 if mask.sum() == 0 else 3) * total
    assert np.all(mixed * 1024 == raw.ravel() * (64*16*DEN))
    assert max(negatives) > 0
    print(f"{len(negatives)} label tables, {atoms} joint atoms, all 9 contexts exact")
    print("Largest negative mass", Fraction(max(negatives), DEN))
    print("All conditional laws, projections and clipping identities passed.")


if __name__ == "__main__":
    main()
