import math
import unittest
from fractions import Fraction
from itertools import combinations

from rsquarter.core import (
    antipodal_quotient, bound_rhs, census_n4, check_partition_bitmask,
    check_partition_bruteforce, classes_of, colour_set_entropy, colour_sets,
    cube, degree_variance, disjoint_union, drop_classes, exact_cover_count,
    induced_matching_census, k4_copies, max_t_exact, nonedge_colour_unions,
    class_clique_greedy, sequential_greedy, separating_colours, summary,
)


class ExtremalTest(unittest.TestCase):
    def test_quotient_attains_bound(self):
        for u in (1, 2, 3, 4):
            n, colouring = antipodal_quotient(u)
            self.assertEqual(n, 4 ** u)
            self.assertTrue(check_partition_bruteforce(n, colouring))
            self.assertTrue(check_partition_bitmask(n, colouring))
            s = summary(n, colouring)
            self.assertEqual(s["t"], 4 * u + 2)
            self.assertEqual(s["var"], Fraction(0))
            self.assertEqual(s["degrees"], [2 * u + 1])
            self.assertAlmostEqual(s["lhs"], s["rhs"])
            self.assertAlmostEqual(s["entropy"], math.log2(n))

    def test_colour_sets_all_distinct_at_extremal(self):
        for u in (1, 2, 3):
            n, colouring = antipodal_quotient(u)
            self.assertEqual(len(set(colour_sets(n, colouring))), n)

    def test_cube_slack_two(self):
        for d in (3, 4, 5, 6):
            n, colouring = cube(d)
            self.assertTrue(check_partition_bruteforce(n, colouring))
            s = summary(n, colouring)
            self.assertEqual(s["t"], 2 * d)
            self.assertAlmostEqual(s["rhs"] - s["lhs"], 2.0)

    def test_cube_odd_antipodes_share_colour_set(self):
        n, colouring = cube(5)
        self.assertEqual(len(set(colour_sets(n, colouring))), n // 2)
        self.assertAlmostEqual(colour_set_entropy(n, colouring), 4.0)
        n, colouring = cube(4)
        self.assertEqual(len(set(colour_sets(n, colouring))), n)


class UniquenessTest(unittest.TestCase):
    def test_only_colour_classes_are_quarter_induced_matchings_u2(self):
        n, colouring = antipodal_quotient(2)
        counts, _ = induced_matching_census(n, colouring, n // 4)
        self.assertEqual(counts[n // 4], 10)
        self.assertEqual(counts[n // 4 + 1], 0)

    def test_only_colour_classes_are_quarter_induced_matchings_u3(self):
        n, colouring = antipodal_quotient(3)
        counts, _ = induced_matching_census(n, colouring, n // 4)
        self.assertEqual(counts[n // 4], 14)
        self.assertEqual(counts[n // 4 + 1], 0)

    def test_partition_unique_u2(self):
        n, colouring = antipodal_quotient(2)
        count, matchings, _ = exact_cover_count(n, colouring)
        self.assertEqual(matchings, 10)
        self.assertEqual(count, 1)


class SmallNTest(unittest.TestCase):
    def test_census_n4(self):
        violations, equality, worst = census_n4()
        self.assertEqual(violations, 0)
        self.assertEqual(len(equality), 1)
        self.assertEqual(len(equality[0]), 6)  # K4 only

    def test_n8_max_t_is_6_not_8(self):
        colouring, _ = max_t_exact(8, 7)
        self.assertIsNone(colouring)
        colouring, _ = max_t_exact(8, 6)
        self.assertIsNotNone(colouring)
        self.assertTrue(check_partition_bruteforce(8, colouring))
        self.assertTrue(check_partition_bitmask(8, colouring))

    def test_n12_t7_exists(self):
        colouring, _ = max_t_exact(12, 7)
        self.assertIsNotNone(colouring)
        self.assertTrue(check_partition_bruteforce(12, colouring))
        s = summary(12, colouring)
        self.assertEqual(s["t"], 7)
        self.assertLess(s["lhs"], s["rhs"])

    def test_class_clique_greedy_n12(self):
        colouring = class_clique_greedy(12, seed=7, restarts=50)
        self.assertTrue(check_partition_bruteforce(12, colouring))
        self.assertGreaterEqual(summary(12, colouring)["t"], 6)

    def test_k4_copies_baseline(self):
        for n in (8, 12, 20, 24, 40):
            nn, colouring = k4_copies(n)
            self.assertEqual(nn, n)
            self.assertTrue(check_partition_bruteforce(n, colouring))
            self.assertEqual(summary(n, colouring)["t"], 6)

    def test_disjoint_union_of_extremals(self):
        n, colouring = disjoint_union(
            [antipodal_quotient(2), antipodal_quotient(2)])
        self.assertEqual(n, 32)
        self.assertTrue(check_partition_bruteforce(n, colouring))
        s = summary(n, colouring)
        self.assertEqual(s["t"], 10)
        self.assertAlmostEqual(s["rhs"] - s["lhs"], 2.0)
        self.assertAlmostEqual(s["entropy"], 4.0)


class VarianceEntropyTest(unittest.TestCase):
    def test_drop_one_class_variance(self):
        n, colouring = antipodal_quotient(2)
        colour = next(iter(classes_of(colouring)))
        reduced = drop_classes(n, colouring, {colour})
        self.assertEqual(degree_variance(n, reduced), Fraction(1, 4))
        s = summary(n, reduced)
        self.assertEqual(s["t"], 9)
        self.assertLess(s["lhs"], s["rhs"])

    def test_entropy_form_on_constructions(self):
        # Empirical reconstruction: t + Var/24 <= 2H + 2 on every
        # construction in this lab, with equality for the extremal
        # quotient, odd cubes and disjoint unions of extremals.
        cases = [antipodal_quotient(2), antipodal_quotient(3), cube(5),
                 cube(4), k4_copies(12),
                 disjoint_union([antipodal_quotient(2)] * 2)]
        for n, colouring in cases:
            s = summary(n, colouring)
            self.assertLessEqual(s["lhs"], 2 * s["entropy"] + 2 + 1e-9)

    def test_sequential_greedy_valid_and_below_bound(self):
        for n in (8, 12, 16, 24):
            colouring = sequential_greedy(n, seed=3, tries=30)
            self.assertTrue(check_partition_bruteforce(n, colouring))
            s = summary(n, colouring)
            self.assertLessEqual(s["lhs"], s["rhs"] + 1e-9)


class PerturbationTest(unittest.TestCase):
    def test_nonedge_colour_unions_u2(self):
        n, colouring = antipodal_quotient(2)
        unions = nonedge_colour_unions(n, colouring)
        self.assertEqual(dict(unions), {7: 80})

    def test_separating_colours_u2(self):
        n, colouring = antipodal_quotient(2)
        adjacent, nonadjacent = separating_colours(n, colouring)
        self.assertEqual(sum(adjacent.values()), len(colouring))
        self.assertEqual(sum(nonadjacent.values()),
                         len(list(combinations(range(n), 2))) - len(colouring))
        self.assertTrue(all(size > 0 for size in adjacent))
        self.assertTrue(all(size > 0 for size in nonadjacent))

    def test_checkers_reject_broken_colouring(self):
        n, colouring = antipodal_quotient(2)
        broken = dict(colouring)
        edge = next(iter(broken))
        other = next(c for c in classes_of(colouring) if c != broken[edge])
        broken[edge] = other
        self.assertFalse(check_partition_bruteforce(n, broken))
        self.assertFalse(check_partition_bitmask(n, broken))

    def test_bound_rhs(self):
        self.assertAlmostEqual(bound_rhs(16), 10.0)
        self.assertAlmostEqual(bound_rhs(4), 6.0)


if __name__ == "__main__":
    unittest.main()
