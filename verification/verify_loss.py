"""Independent checks of incomplete-line detection, compression and wraparound."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix, csr_matrix, eye, hstack, vstack

BITS = list(product(range(2), repeat=3))
EVEN, ODD = [[w for w in BITS if sum(w) % 2 == p] for p in range(2)]
CELLS = list(product(range(3), repeat=2))
MISSING = 4


def table_program():
    """Use every deterministic strategy, with no symmetry or flag restrictions."""
    tables = np.array(list(product(range(5), repeat=6)))
    size = len(tables)
    assert size == 15625
    rows = np.concatenate([25*(3*i+j) + 5*tables[:, i] + tables[:, 3+j]
                           for i, j in CELLS])
    cols = np.tile(np.arange(size), 9)
    vertices = coo_matrix((np.ones(len(rows)), (rows, cols)),
                          shape=(225, size)).tocsr()
    # Variables are table weights, positive deviations and the worst context.
    # Since each context is normalized, the sum of positive deviations is TV.
    totals = csr_matrix(np.kron(np.eye(9), np.ones((1, 25))))
    constraints = vstack([
        hstack([vertices, -eye(225), csr_matrix((225, 1))]),
        hstack([csr_matrix((9, size)), totals, -np.ones((9, 1))]),
    ])
    mass = csr_matrix(np.r_[np.ones(size), np.zeros(226)].reshape(1, -1))
    objective = np.r_[np.zeros(size + 225), 1]

    def solve(law):
        np.testing.assert_allclose(law.sum(axis=(2, 3)), 1, atol=1e-13, rtol=0)
        result = linprog(objective, A_ub=constraints,
                         b_ub=np.r_[law.ravel(), np.zeros(9)],
                         A_eq=mass, b_eq=[1], method="highs")
        assert result.success, result.message
        fit = (vertices @ result.x[:size]).reshape(law.shape)
        trial_error = np.abs(fit - law).sum(axis=(2, 3)).max()/2
        assert abs(trial_error-result.fun) < 1e-7
        return result.fun

    # Independent lower-bound check on each original assignment, in ninths.
    score = np.zeros(size, dtype=int)
    for i, j in CELLS:
        x, y = tables[:, i], tables[:, 3+j]
        mismatch = np.array([EVEN[k % 4][j] != ODD[l % 4][i]
                             for k, l in zip(x, y)])
        score += np.select([(x == MISSING) & (y == MISSING),
                            (x == MISSING) | (y == MISSING), mismatch],
                           [1, 3, 9], default=0)
    assert score.min() == 9
    return solve


def physical_report(n, eta_a, eta_b, p):
    """Propagate the five detector states from individual legal word pairs."""
    transitions = np.empty((4, 5), dtype=int)
    for w, state in product(range(4), range(5)):
        transitions[w, state] = MISSING if state == MISSING else w ^ state
    # Both word lists are lexicographic in the first two bits.
    law = np.zeros((3, 3, 5, 5))
    for i, j in CELLS:
        one = np.zeros((5, 5))
        for x, y in product(range(4), repeat=2):
            word_mass = p/16 + (1-p)*(EVEN[x][j] == ODD[y][i])/8
            for r, ar in [(x, eta_a), (MISSING, 1-eta_a)]:
                for s, bs in [(y, eta_b), (MISSING, 1-eta_b)]:
                    one[r, s] += word_mass*ar*bs
        state = np.zeros((5, 5))
        state[0, 0] = 1
        for _ in range(n):
            after = np.zeros_like(state)
            for x, y, r, s in product(range(5), repeat=4):
                u = transitions[r, x] if r != MISSING else MISSING
                v = transitions[s, y] if s != MISSING else MISSING
                after[u, v] += state[x, y]*one[r, s]
            state = after
        law[i, j] = state
    return law


def compare_distances():
    solve = table_program()
    cases = [(1, .83, .83, 0), (1, .8, .8, 0), (1, 1, 1, 0),
             (3, .98, .965, .011), (3, .99, .99, .12), (5, .95, 1, 0),
             (2, .97, .91, .05)]
    for n, ea, eb, p in cases:
        obtained = solve(physical_report(n, ea, eb, p))
        a, b = 1-ea**n, 1-eb**n
        q = (1-(1-p)**n)/2
        expected = max(0, (n % 2)*(1-3*a-3*b+5*a*b)/9 - (1-a)*(1-b)*q)
        assert abs(obtained - expected) < 1e-7
        if (n, ea, eb, p) == (1, .8, .8, 0):
            # A tempting restriction makes the global row and column
            # subsets independent, even though only cell flags must be.
            restricted = (1-3*a)*(1-3*b)/9
            assert restricted - obtained > .017
        print(f"n={n}, efficiencies {ea:g}, {eb:g}, p={p:g}: TV {obtained:.9f}")

    # Check a different readout. Collapse Alice's miss into 000 in a
    # single-shot trial with Bob perfect. The unused symbol in the LP
    # cannot help, since it can always be redirected to a legal reply.
    flagged = physical_report(1, .85, 1, 0)
    merged = flagged.copy()
    merged[:, :, 0, :] += merged[:, :, MISSING, :]
    merged[:, :, MISSING, :] = 0
    before, after = solve(flagged), solve(merged)
    assert abs(before - 11/180) < 1e-7
    assert abs(after - 13/360) < 1e-7
    print(f"One-sided loss, before and after folding a miss: {before:.9f}, {after:.9f}")


def check_rare_loss():
    # The perfect Bob has a fair exclusive bit after a single Alice miss.
    # Conditioning on agreement forces that bit to zero.
    mass = Counter(sum(w) for w in product(range(2), repeat=5) if w[-1] == 0)
    tv = sum(abs(Fraction(mass[j], 16) - Fraction(comb(5, j), 32))
             for j in range(6))/2
    assert tv == Fraction(3, 16)

    # For clean words, a zero overlap for each corner needs distinct labels.
    for words in (EVEN, ODD):
        passing = 0
        for mapping in product(range(4), repeat=4):
            disjoint = all(not ({mapping[i] for i in range(4) if words[i][j]}
                                & {mapping[i] for i in range(4) if not words[i][j]})
                           for j in range(3))
            passing += int(disjoint)
            assert disjoint == (len(set(mapping)) == 4)
        assert passing == 24

    # A row with three affected cells permits either mask distribution
    # used to transfer mass from odd to even discrepancy at one corner.
    for weight in (None, 1):
        choices = [w for w in ODD if weight is None or sum(w) == weight]
        for j in range(3):
            assert Fraction(sum(w[j] for w in choices), len(choices)) == (
                Fraction(1, 2) if weight is None else Fraction(1, 3))

    # Count the overlapping atoms after wraparound from the actual words.
    for i, j in CELLS:
        agreeing = [(u, v) for u in EVEN for v in ODD if u[j] == v[i]]
        zero_word = next(v for v in ODD if v[i] == 0)
        for modulus in (2, 4):
            even = [extra for extra in product(ODD, repeat=modulus)
                    if sum(v[i] for v in extra) % 2 == 0]
            marker = (zero_word,)*modulus
            assert Fraction(even.count(marker), len(even)) == Fraction(2, 4**modulus)
            repeated = (agreeing[0],)*modulus
            assert Fraction(1, len(agreeing)**modulus) == Fraction(1, 8**modulus)
            for additions in [marker, tuple(x for x, _ in repeated),
                              tuple(y for _, y in repeated), (MISSING,)*modulus,
                              ((0, 0, 0),)*modulus]:
                assert all(count % modulus == 0 for count in Counter(additions).values())
    print("Conditional TV 3/16, 24 clean bijections per side and wraparound atoms checked")


if __name__ == "__main__":
    check_rare_loss()
    compare_distances()
