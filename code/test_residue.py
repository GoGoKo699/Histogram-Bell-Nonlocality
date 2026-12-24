"""Run with python3 -B -m unittest discover -s code from the project root."""

import unittest
from itertools import product
from math import prod

from sympy import Matrix, ZZ
from sympy.matrices.normalforms import invariant_factors

from residue import _quotient, analyse, count_stream, limit_distance, magic_square


class ResidueTests(unittest.TestCase):
    def test_ideal_and_flagged_square(self):
        # These predictions come from the row and column parity proof.
        for model, M, index, tables, limits in [
            ("none", 2, 1, 512, [0, 1/9]),
            ("shared", 2, 2, 16384, [1/18, 1/18]),
            ("independent", 1, 1, 1, [0]),
        ]:
            with self.subTest(model=model):
                analysis = analyse(*magic_square(model))
                self.assertEqual(analysis.modulus, M)
                self.assertEqual({c.index for c in analysis.cells.values()}, {index})
                self.assertEqual(prod(_quotient(analysis.H, M)[0]), tables)
                for n, expected in enumerate(limits):
                    self.assertAlmostEqual(limit_distance(analysis, n), expected,
                                           delta=1e-9)
                if model == "none":
                    # Every projected lattice is primitive, yet M=1 fails.
                    for c in analysis.cells.values():
                        self.assertTrue(all(abs(s) == 1 for s in
                                            invariant_factors(c.projected, domain=ZZ)))
                    with self.assertRaisesRegex(ValueError, "table orbits"):
                        limit_distance(analysis, 1, max_tables=500)

    def test_three_party_ghz(self):
        # X,Y measurements on GHZ. Four even-Y contexts have a definite
        # parity. Multiplying their signs forces a classical failure in
        # at least one of four on odd batches. Even batches have no defect.
        outputs = list(product(range(2), repeat=3))
        supports = {}
        for a, b, c in outputs:
            count = a + b + c
            supports[a, 2+b, 4+c] = [
                bits for bits in outputs if count % 2 or sum(bits) % 2 == count//2
            ]
        data = analyse([2]*6, supports)
        self.assertEqual(data.modulus, 2)
        for n in (0, 1, 2, 7):
            self.assertAlmostEqual(limit_distance(data, n), (n % 2)/4, delta=1e-9)

    def test_deterministic_and_varying_alphabets(self):
        single = analyse([1, 1], {(0, 1): [(0, 0)]})
        self.assertEqual(single.H.shape, (0, 0))
        self.assertEqual(limit_distance(single, 42), 0)
        varied = analyse([1, 2, 3], {(0, 1, 2): product(range(1), range(2), range(3))})
        self.assertEqual(varied.modulus, 1)
        self.assertEqual(limit_distance(varied, 5), 0)

    def test_streaming(self):
        outputs = [0, 2, 0, 1, 1, 3, 0, 3]
        for modulus in (1, 2, 4):
            reduced = count_stream(4, modulus, iter(outputs))
            last = (len(outputs) - sum(reduced)) % modulus
            self.assertEqual(reduced + (last,),
                             tuple(outputs.count(i) % modulus for i in range(4)))
        with self.assertRaises(ValueError):
            count_stream(3, 2, [-1])

    def test_composite_modulus(self):
        # This tilted lattice detects a componentwise-remainder bug.
        basis = Matrix([[4, 1], [0, 2]])
        diagonal, reduce = _quotient(basis, 8)
        self.assertEqual(diagonal, [4, 2])
        self.assertEqual(reduce((0, 2)), (3, 0))
        for x, y in product(range(8), repeat=2):
            rep = reduce((x, y))
            for u, v in ((1, 2), (4, 0), (-8, 8)):
                self.assertEqual(reduce((x+u, y+v)), rep)
            self.assertEqual(reduce(rep), rep)

    def test_invalid_support(self):
        with self.assertRaisesRegex(ValueError, "unused"):
            analyse([2, 2], {(0, 1): [(0, 0), (0, 1)]})
        # An impossible binary parity cycle forces zero global rank.
        pr_box = {(x, 2+y): [(a, a ^ (x*y)) for a in (0, 1)]
                  for x, y in product(range(2), repeat=2)}
        with self.assertRaisesRegex(ValueError, "rank defect"):
            analyse([2]*4, pr_box)


if __name__ == "__main__":
    unittest.main()
