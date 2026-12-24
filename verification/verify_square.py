"""Check the two-pair realization, integer inverse and mask projections."""
from itertools import product
from collections import Counter
import numpy as np

bits = list(product(range(2), repeat=3))
even, odd = [[w for w in bits if sum(w) % 2 == p] for p in range(2)]
I, X, Y, Z = (np.eye(2), np.array([[0, 1], [1, 0]]),
              np.array([[0, -1j], [1j, 0]]), np.diag([1, -1]))
k = np.kron
M = np.array([[-k(Z, I), -k(I, Z), k(Z, Z)],
              [k(I, X), k(X, I), k(X, X)],
              [k(Z, X), k(X, Z), k(Y, Y)]])
e = np.eye(4)
psi = e.reshape(-1) / 2


def projectors(line, words, sign):
    a, b, c = line
    assert np.array_equal(a @ b @ c, sign*e)
    for u, v in product(line, repeat=2):
        assert np.array_equal(u @ v, v @ u)
    for w in words:
        P = e.copy()
        for t, u in zip(w, line):
            P = P @ (e + (-1)**t * u) / 2
        assert np.array_equal(P @ P, P) and np.trace(P) == 1
        yield P


for i, j in product(range(3), repeat=2):
    rows = list(projectors(M[i], even, 1))
    cols = list(projectors(M[:, j], odd, -1))
    for a, b in product(range(4), repeat=2):
        prob = psi.conj() @ k(rows[a], cols[b].T) @ psi
        assert prob == int(even[a][j] == odd[b][i]) / 8
print("144 two-pair probabilities checked")

for n in range(1, 9):
    for words in (even, odd):
        for hist in product(range(n+1), repeat=4):
            if sum(hist) != n:
                continue
            t = np.array(hist) @ np.array(words)
            numerators = n + (1 - 2*np.array(words)) @ (n - 2*t)
            assert np.array_equal(numerators, 4*np.array(hist))
print("Histogram inverse checked through eight clicks")

for parity in (0, 1):
    masks = Counter(tuple(r[i][j] ^ c[j][i] for i, j in product(range(3), repeat=2))
                    for r in product(even, repeat=3)
                    for c in product((even, odd)[parity], repeat=3))
    assert len(masks) == 256 and set(masks.values()) == {16}
    for mask in masks:
        assert sum(mask) % 2 == parity
        grids = []
        for r in product(even, repeat=3):
            c = tuple(tuple(r[i][j] ^ mask[3*i+j] for i in range(3))
                      for j in range(3))
            if all(sum(col) % 2 == parity for col in c):
                grids.append((r, c))
        for i, j in product(range(3), repeat=2):
            counts = Counter((r[i], c[j]) for r, c in grids)
            assert len(counts) == 8 and set(counts.values()) == {2}
            assert all((a[j] ^ b[i]) == mask[3*i+j] for a, b in counts)
print("512 masks checked across all nine row and column choices")
