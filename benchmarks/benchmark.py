"""Benchmark tables for matchgate-lab (standard library only).

Run: python3 benchmarks/benchmark.py
"""

import math
import os
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from matchgate_lab.core import (  # noqa: E402
    all_doped_closed_form,
    evolve,
    mean_cross_formula,
    ng_closed_form,
    stationary_stats,
    threshold_time,
)
from fractions import Fraction  # noqa: E402


def main():
    t0 = time.time()

    print("== 1. Uniform matching: counts and crossing statistics ==")
    for n in (4, 6, 8, 10, 12):
        s = stationary_stats(n)
        print(f"N={n:2d} matchings={s['count']:6d} noncrossing={s['noncrossing']:4d} "
              f"E[cross]={s['mean_cross']}={float(s['mean_cross']):.4f} "
              f"E[xing]={s['mean_xing']} E[purity]={s['mean_purity']}")

    print("\n== 2. Crossing-arc distribution (exact) ==")
    for n in (6, 8, 10):
        s = stationary_stats(n)
        print(f"N={n}: " + ", ".join(f"{k}:{v}" for k, v in s["cross_dist"].items()))

    print("\n== 3. Arc-length distribution (exact, uniform except diameter) ==")
    for n in (8, 10):
        s = stationary_stats(n)
        print(f"N={n}: " + ", ".join(f"d={k}:{v}" for k, v in s["arc_length_dist"].items()))

    print("\n== 4. Closed forms vs exact DP (N=6, q=1/20) ==")
    q = Fraction(1, 20)
    hist = evolve(6, q, 40, exact=True)
    print("ng matches closed form:", all(
        o["ng"] == ng_closed_form(6, q, o["t"]) for o in hist))
    print("all_doped matches inclusion-exclusion:", all(
        o["all_doped"] == all_doped_closed_form(6, q, o["t"]) for o in hist))

    print("\n== 5. Threshold times N=8 vs doping rate q ==")
    mc8 = float(mean_cross_formula(8))
    print("q      tNG.5  tAll.5  tDEnt50  tDEnt90  tEnt90raw  tH.9  tNG*q  tAll/tNG")
    for qf in (0.01, 0.02, 0.05, 0.1, 0.2):
        h = evolve(8, qf, 3000, stop=lambda o: o["t"] > 10 and o["all_doped"] >= 0.99)
        t_ng = threshold_time(h, "ng", 0.5)
        t_all = threshold_time(h, "all_doped", 0.5)
        print(f"{qf:<6} {t_ng:5d}  {t_all:6d}  "
              f"{threshold_time(h, 'doped_ent_cross', 0.5 * mc8):7d}  "
              f"{threshold_time(h, 'doped_ent_cross', 0.9 * mc8):7d}  "
              f"{threshold_time(h, 'ent_cross', 0.9 * mc8):9d}  "
              f"{threshold_time(h, 'entropy_frac', 0.9):4d}  "
              f"{t_ng * qf:.3f}  {t_all / t_ng:.3f}")

    print("\n== 6. Threshold times vs N (q=0.05) ==")
    for n in (6, 8, 10):
        mc = float(mean_cross_formula(n))
        h = evolve(n, 0.05, 3000, stop=lambda o: o["t"] > 10 and o["all_doped"] >= 0.99)
        t_ng = threshold_time(h, "ng", 0.5)
        t_all = threshold_time(h, "all_doped", 0.5)
        print(f"N={n:2d} tNG.5={t_ng} tAll.5={t_all} ratio={t_all / t_ng:.3f} "
              f"lnN={math.log(n):.3f} tDEnt90={threshold_time(h, 'doped_ent_cross', 0.9 * mc)} "
              f"tEnt90raw={threshold_time(h, 'ent_cross', 0.9 * mc)} states={h[-1]['states']}")

    print("\n== 7. Doped entanglement vs ng^2 (N=8, q=0.05) ==")
    h = evolve(8, 0.05, 160)
    for t in (10, 20, 28, 40, 62, 100, 150):
        o = h[t]
        print(f"t={t:4d} ng={o['ng']:.3f} ng^2={o['ng'] ** 2:.3f} "
              f"doped_ent/stat={o['doped_ent_cross'] / mc8:.3f} "
              f"ent={o['ent_cross']:.3f} purity={o['purity']:.3f}")

    print("\n== 8. Undoped entanglement growth (diffusive saturation) ==")
    for n in (8, 10):
        h = evolve(n, 0.0, 120)
        print(f"N={n} stat={float(mean_cross_formula(n)):.3f} " +
              " ".join(f"t{t}:{h[t]['ent_cross']:.3f}" for t in (0, 5, 10, 20, 40, 80, 120)))

    print("\n== 9. Ensemble entropy / TV to uniform (N=8) ==")
    for qf in (0.0, 0.05, 0.2):
        h = evolve(8, qf, 120)
        print(f"q={qf} tH.9={threshold_time(h, 'entropy_frac', 0.9)} "
              f"tTV<0.1={next((o['t'] for o in h if o['tv_uniform'] < 0.1), None)}")

    print(f"\nTotal benchmark time: {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
