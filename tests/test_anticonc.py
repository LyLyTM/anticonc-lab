import math
import unittest
from fractions import Fraction

from anticonclab.core import (
    C_BOUND, argmax_positions, bound_certified, centre_is_integer,
    coeff_inclusion_exclusion, counts, edgeworth_gap, entropy,
    excess_kurtosis, fourier_l1_bound, heterogeneous_census,
    irwin_hall_ratio, is_arithmetic_progression, p_max, p_max_common_shock,
    p_max_set, p_max_sizes, p_max_weighted, r_infinity, ratio,
    ratios_upto, set_census, tv_to_normal,
)


class TestDistribution(unittest.TestCase):
    def test_counts_total_and_symmetry(self):
        for n, l in [(2, 10), (3, 7), (5, 6), (10, 4)]:
            d = counts(n, l)
            self.assertEqual(sum(d), n ** l)
            self.assertEqual(d, d[::-1])
            self.assertEqual(len(d), l * (n - 1) + 1)

    def test_inclusion_exclusion_matches_dp(self):
        for n, l in [(2, 12), (4, 9), (7, 5)]:
            d = counts(n, l)
            for s in range(len(d)):
                self.assertEqual(coeff_inclusion_exclusion(n, l, s), d[s])

    def test_small_l_exact(self):
        for n in range(2, 30):
            self.assertEqual(p_max(n, 1), Fraction(1, n))
            self.assertEqual(p_max(n, 2), Fraction(1, n))
            self.assertAlmostEqual(ratio(n, 2), math.sqrt(2), places=12)

    def test_coin_binomial(self):
        self.assertEqual(p_max(2, 10), Fraction(math.comb(10, 5), 2 ** 10))
        self.assertEqual(p_max(2, 11), Fraction(math.comb(11, 5), 2 ** 11))

    def test_argmax_at_centre(self):
        # l=1: moi vi tri deu la argmax (uniform); tu l=2 argmax o tam
        self.assertEqual(len(argmax_positions(7, 1)), 7)
        for n in range(2, 12):
            for l in range(2, 15):
                pos = argmax_positions(n, l)
                centre = l * (n - 1) / 2
                self.assertTrue(all(abs(s - centre) <= 0.5 for s in pos))
                self.assertEqual(len(pos), 1 if centre_is_integer(n, l) else 2)


class TestBound(unittest.TestCase):
    def test_bound_grid_and_certificate(self):
        for n in range(2, 16):
            for l, r in enumerate(ratios_upto(n, 60), start=1):
                self.assertLessEqual(r, C_BOUND + 1e-12)
                self.assertTrue(bound_certified(n, l))

    def test_sharpness_coin(self):
        rs = [ratio(2, l) for l in (10, 50, 200, 400)]
        self.assertEqual(rs, sorted(rs))
        self.assertLess(C_BOUND - rs[-1], 0.001)
        self.assertAlmostEqual(400 * (C_BOUND - rs[-1]), C_BOUND / 4, delta=0.001)

    def test_r_infinity(self):
        self.assertAlmostEqual(r_infinity(2), C_BOUND, places=12)
        vals = [r_infinity(n) for n in range(2, 50)]
        self.assertEqual(vals, sorted(vals, reverse=True))
        self.assertAlmostEqual(vals[-1], math.sqrt(6 / math.pi), delta=0.001)

    def test_parity_monotonicity(self):
        for n in range(2, 16):
            rs = ratios_upto(n, 120)
            odd = [rs[i] for i in range(2, 120, 2)]
            even = [rs[i] for i in range(3, 120, 2)]
            self.assertTrue(all(odd[i] <= odd[i + 1] + 1e-12
                                for i in range(len(odd) - 1)))
            self.assertTrue(all(even[i] <= even[i + 1] + 1e-12
                                for i in range(len(even) - 1)))
            if n % 2 == 1:  # tam luon nguyen: tang tu l=3
                self.assertTrue(all(rs[i] <= rs[i + 1] + 1e-12
                                    for i in range(2, 119)))

    def test_edgeworth_gap(self):
        for n in (2, 3, 4, 10):
            rs = ratios_upto(n, 400)
            for l in (399, 400):
                self.assertAlmostEqual(l * (r_infinity(n) - rs[l - 1]),
                                       edgeworth_gap(n, l), delta=0.005)

    def test_excess_kurtosis(self):
        self.assertEqual(excess_kurtosis(2), Fraction(-2))
        self.assertEqual(excess_kurtosis(3), Fraction(-3, 2))
        self.assertAlmostEqual(float(excess_kurtosis(1000)), -6 / 5, delta=0.001)

    def test_irwin_hall(self):
        self.assertEqual(irwin_hall_ratio(2)[1], Fraction(1))
        self.assertEqual(irwin_hall_ratio(3)[1], Fraction(3, 4))
        self.assertEqual(irwin_hall_ratio(4)[1], Fraction(2, 3))
        # N lon tien ve Irwin-Hall o l co dinh
        self.assertAlmostEqual(ratio(200, 5), irwin_hall_ratio(5)[0], delta=0.001)


class TestRelaxations(unittest.TestCase):
    def test_heterogeneous_census(self):
        total, res = heterogeneous_census(8, 6)
        self.assertEqual(total, 1715)
        self.assertEqual(res["sqrt(8/pi)/sqrt(sum n_i^2)"][0], 0)
        self.assertEqual(res["sqrt(8/pi)/(mean(n) sqrt(l))"][0], 0)
        # can phuong sai thuan tuy bi pha: (8,8)
        viol, worst, sz = res["sqrt(6/pi)/sqrt(sum(n_i^2-1))"]
        self.assertGreater(viol, 0)
        self.assertEqual(sz, (8, 8))
        self.assertGreater(worst, 1.0)

    def test_sizes_equal_case(self):
        self.assertEqual(p_max_sizes((5, 5, 5)), p_max(5, 3))
        self.assertEqual(p_max_sizes((2, 100)), Fraction(1, 100))

    def test_arbitrary_sets_consecutive_wins(self):
        for n, m, l in [(3, 9, 4), (4, 12, 3), (5, 10, 3)]:
            best, ties = set_census(n, m, l)
            self.assertEqual(best, p_max(n, l))
            self.assertTrue(all(is_arithmetic_progression(t) for t in ties))
            self.assertIn(tuple(range(n)), ties)

    def test_set_ap_invariance(self):
        self.assertEqual(p_max_set((0, 3, 6, 9), 5), p_max(4, 5))
        self.assertLess(p_max_set((0, 1, 3, 4), 5), p_max(4, 5))

    def test_weighted_coefficients_shrink(self):
        base = float(p_max(3, 8))
        self.assertLess(float(p_max_weighted([1, 2, 4, 8, 16, 32, 64, 128], 3)), base)
        self.assertEqual(p_max_weighted([1] * 8, 3), p_max(3, 8))
        # he so luy thua 2, N=2: tong deu tren 0..255
        self.assertEqual(p_max_weighted([2 ** i for i in range(8)], 2),
                         Fraction(1, 256))

    def test_common_shock_breaks_bound(self):
        p = p_max_common_shock(5, 50, Fraction(1, 2))
        self.assertGreater(float(p) * 5 * math.sqrt(50), C_BOUND)
        self.assertEqual(p_max_common_shock(5, 10, Fraction(0)), p_max(5, 10))


class TestFourierEntropy(unittest.TestCase):
    def test_fourier_bound(self):
        for n, l in [(3, 3), (5, 5), (2, 7)]:
            fb = fourier_l1_bound(n, l)
            self.assertGreaterEqual(fb, float(p_max(n, l)) - 1e-9)
        # l chan + tam nguyen: phi^l khong am va pha tam bang 1 -> bang exact
        self.assertAlmostEqual(fourier_l1_bound(5, 4), float(p_max(5, 4)),
                               delta=1e-6)

    def test_entropy_product(self):
        val = math.exp(entropy(2, 100)) * float(p_max(2, 100))
        self.assertAlmostEqual(val, math.sqrt(math.e), delta=0.01)

    def test_tv_decreases(self):
        self.assertLess(tv_to_normal(5, 50), tv_to_normal(5, 5))
        self.assertLess(tv_to_normal(5, 50), 0.02)


if __name__ == "__main__":
    unittest.main()
