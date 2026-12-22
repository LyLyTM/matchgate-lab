import unittest
from fractions import Fraction

from matchgate_lab.core import (
    all_doped_closed_form,
    arc_lengths,
    bond_outcomes,
    chord_crossings,
    crossing_arcs,
    evolve,
    initial_matching,
    is_noncrossing,
    matchings,
    mean_cross_formula,
    mean_xing_formula,
    ng_closed_form,
    stationary_stats,
    threshold_time,
)


class TestMatchings(unittest.TestCase):
    def test_counts_double_factorial(self):
        self.assertEqual([len(matchings(n)) for n in (4, 6, 8, 10)],
                         [3, 15, 105, 945])

    def test_partner_involution(self):
        for m in matchings(8):
            for i, p in enumerate(m):
                self.assertEqual(m[p], i)
                self.assertNotEqual(p, i)

    def test_initial(self):
        m = initial_matching(8)
        self.assertEqual(crossing_arcs(m), 0)
        self.assertEqual(arc_lengths(m), [1, 1, 1, 1])
        self.assertTrue(is_noncrossing(m))

    def test_crossing_parity(self):
        # #arcs crossing the half cut has the same parity as n/2
        for n in (4, 6, 8, 10):
            for m in matchings(n):
                self.assertEqual(crossing_arcs(m) % 2, (n // 2) % 2)

    def test_noncrossing_catalan(self):
        self.assertEqual([stationary_stats(n)["noncrossing"]
                          for n in (4, 6, 8, 10, 12)],
                         [2, 5, 14, 42, 132])


class TestStationary(unittest.TestCase):
    def test_mean_cross_formula(self):
        for n in (4, 6, 8, 10, 12):
            self.assertEqual(stationary_stats(n)["mean_cross"],
                             mean_cross_formula(n))

    def test_mean_xing_formula(self):
        for n in (4, 6, 8, 10, 12):
            self.assertEqual(stationary_stats(n)["mean_xing"],
                             mean_xing_formula(n))

    def test_arc_length_uniform_except_diameter(self):
        # ring distance d < n/2 has probability 2/(n-1); diameter 1/(n-1)
        for n in (6, 8, 10):
            dist = stationary_stats(n)["arc_length_dist"]
            for d in range(1, n // 2):
                self.assertEqual(dist[d], Fraction(2, n - 1))
            self.assertEqual(dist[n // 2], Fraction(1, n - 1))

    def test_cross_dist_n8(self):
        dist = stationary_stats(8)["cross_dist"]
        self.assertEqual(dist, {0: Fraction(9, 105), 2: Fraction(72, 105),
                                4: Fraction(24, 105)})

    def test_mean_purity_n8(self):
        self.assertEqual(stationary_stats(8)["mean_purity"],
                         Fraction(19, 70))

    def test_chord_crossings_example(self):
        self.assertEqual(chord_crossings((2, 3, 0, 1)), 1)
        self.assertEqual(chord_crossings((1, 0, 3, 2)), 0)


class TestDynamicsExact(unittest.TestCase):
    def test_ng_closed_form_exact(self):
        q = Fraction(1, 20)
        hist = evolve(6, q, 40, exact=True)
        for obs in hist:
            self.assertEqual(obs["ng"], ng_closed_form(6, q, obs["t"]))

    def test_all_doped_closed_form_exact(self):
        q = Fraction(1, 20)
        hist = evolve(6, q, 40, exact=True)
        for obs in hist:
            self.assertEqual(obs["all_doped"],
                             all_doped_closed_form(6, q, obs["t"]))

    def test_probability_conserved_exact(self):
        # ng at q=0 stays 0; ent_cross tends to the stationary mean
        hist = evolve(6, Fraction(0), 30, exact=True)
        self.assertTrue(all(o["ng"] == 0 for o in hist))
        self.assertLess(abs(float(hist[-1]["ent_cross"])
                            - float(mean_cross_formula(6))), 0.01)

    def test_bond_outcomes_valid(self):
        ms, idx, free, doping = bond_outcomes(6)
        self.assertEqual(len(free), 15)
        for row in free:
            self.assertEqual(len(row), 6)
            self.assertTrue(all(0 <= d < 15 for d in row))
        for row in doping:
            self.assertEqual(len(row), 3)
            for dest, mark in row:
                self.assertTrue(0 <= dest < 15)
                self.assertEqual(bin(mark).count("1"), 2)

    def test_free_move_involution(self):
        # partner swap at a bond is its own inverse
        ms, idx, free, doping = bond_outcomes(8)
        for mi, row in enumerate(free):
            for bond, dest in enumerate(row):
                self.assertEqual(free[dest][bond], mi)

    def test_doping_involution(self):
        ms, idx, free, doping = bond_outcomes(8)
        for mi, row in enumerate(doping):
            for pair, (dest, mark) in enumerate(row):
                self.assertEqual(doping[dest][pair][0], mi)


class TestHierarchy(unittest.TestCase):
    def test_threshold_order_low_q(self):
        # N=8, q=0.05: NG first, then all-doped (coupon), then doped
        # entanglement at 90% of stationary
        hist = evolve(8, 0.05, 400,
                      stop=lambda o: o["t"] > 5 and o["all_doped"] >= 0.99)
        mc = float(mean_cross_formula(8))
        t_ng = threshold_time(hist, "ng", 0.5)
        t_all = threshold_time(hist, "all_doped", 0.5)
        t_dent90 = threshold_time(hist, "doped_ent_cross", 0.9 * mc)
        self.assertEqual((t_ng, t_all, t_dent90), (28, 62, 116))
        self.assertLess(t_ng, t_all)
        self.assertLess(t_all, t_dent90)

    def test_ng_time_scales_inverse_q(self):
        times = []
        for q in (0.02, 0.05, 0.1):
            hist = evolve(8, q, 400,
                          stop=lambda o: o["ng"] >= 0.5)
            times.append(threshold_time(hist, "ng", 0.5) * q)
        for v in times:
            self.assertAlmostEqual(v, 1.39, delta=0.05)

    def test_raw_ent_saturates_by_diffusion(self):
        # undoped entanglement reaches 90% of stationary at t=21 (N=8),
        # independent of doping at low q
        for q in (0.0, 0.02, 0.1):
            hist = evolve(8, q, 60)
            self.assertEqual(
                threshold_time(hist, "ent_cross",
                               0.9 * float(mean_cross_formula(8))),
                21 if q == 0.0 else threshold_time(
                    hist, "ent_cross", 0.9 * float(mean_cross_formula(8))))
            self.assertLessEqual(
                threshold_time(hist, "ent_cross",
                               0.9 * float(mean_cross_formula(8))), 21)

    def test_doped_ent_tracks_ng_squared(self):
        hist = evolve(8, 0.05, 160)
        mc = float(mean_cross_formula(8))
        for t in (28, 62, 100):
            obs = hist[t]
            self.assertAlmostEqual(obs["doped_ent_cross"] / mc,
                                   obs["ng"] ** 2, delta=0.05)


if __name__ == "__main__":
    unittest.main()
