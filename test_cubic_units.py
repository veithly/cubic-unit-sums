"""Independent determinant-and-enumeration checks."""

from itertools import product
import unittest
from cubic_units import unit_pairs


def det(t, poly):
    """Determinant of multiplication by t using three columns t, Xt, X²t."""
    def shift(x):
        a, b, c = x
        u, v, w = poly
        return -c*u, a-c*v, b-c*w
    a, b, c = t
    d, e, f = shift(t)
    g, h, i = shift((d, e, f))
    return a*(e*i-f*h)-d*(b*i-c*h)+g*(b*f-e*c)


class CountTest(unittest.TestCase):
    def compare(self, p, exponent, poly, targets=None):
        modulus = p**exponent
        points = list(product(range(modulus), repeat=3))
        units = [t for t in points if det(t, poly) % p]
        if targets is None:
            targets = points
        for t in targets:
            brute = sum(det(tuple(a-b for a, b in zip(t, x)), poly) % p != 0 for x in units)
            self.assertEqual(brute, unit_pairs(p, poly, t, exponent), (p, exponent, poly, t))

    def test_all_small(self):
        for p in (2, 3):
            for poly in product(range(p), repeat=3):
                self.compare(p, 1, poly)

    def test_prime_powers(self):
        for poly in ((0, 0, 0), (3, 1, -5), (-2, 7, 0), (0, -1, 0)):
            self.compare(2, 2, poly)
            self.compare(3, 2, poly, ((1, -4, 2), (2, 3, 5), (0, 0, 0)))
            self.compare(5, 1, poly)

    def test_odd_and_negative(self):
        self.compare(7, 1, (-7, -13, 4), ((-2, 3, 1), (0, 0, 0)))
        self.assertEqual(unit_pairs(5, (0, 0, 0), (0, 4, 3)), 100)

    def test_invalid(self):
        for parameters in ((1,(0,0,0),(1,1,1)),(9,(0,0,0),(0,0,0)),
                           (2,(0,0,0),(0,0,0),0),(2,(0,0),(0,0,0)),
                           (3,(0,0,0),(3.5,0,0))):
            with self.assertRaises(ValueError):
                unit_pairs(*parameters)


if __name__ == '__main__':
    unittest.main()
