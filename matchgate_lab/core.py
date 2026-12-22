"""Exact small-system model of doped Clifford matchgate arc dynamics.

Reconstruction (explicit, from the abstract of arXiv:2612.28837 only):
N Majorana sites on a ring, grouped into N/2 qubits (2i, 2i+1).  A Gaussian
stabilizer state is represented by a perfect matching ("arc pairing") of the
sites plus a set of doped qubits.  One step:

* with probability 1-q a free (Gaussian) move picks a uniformly random
  neighbouring bond (i, i+1) and swaps the arc partners of its endpoints
  with probability 1/2 (arc endpoints diffuse);
* with probability q a doping SWAP picks a uniformly random neighbouring
  qubit pair, permutes the arc endpoints by swapping the two qubits, and
  marks both qubits as doped (non-Gaussianity injected).

Proxies tracked exactly: doped fraction (non-Gaussianity), probability that
every qubit has been doped (participation/coupon equilibration), arcs
crossing the half cut (entanglement), doped crossing arcs, ensemble entropy
of the pairing distribution, and purity proxy E[2^{-crossing}].

Everything here is standard library only.  Distributions can be evolved with
Fraction (exact, small N / short times) or float (longer runs).
"""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
import math


def matchings(n):
    """All perfect matchings of range(n) as partner tuples (n even)."""
    if n % 2:
        raise ValueError("n must be even")
    res = []

    def rec(remaining, partner):
        if not remaining:
            res.append(tuple(partner))
            return
        i = min(remaining)
        for j in sorted(remaining - {i}):
            partner[i] = j
            partner[j] = i
            rec(remaining - {i, j}, partner)

    rec(set(range(n)), [0] * n)
    return res


def initial_matching(n):
    return tuple(i + 1 if i % 2 == 0 else i - 1 for i in range(n))


def crossing_arcs(m):
    """Arcs crossing the half cut {0..n/2-1} | {n/2..n-1} (counted once)."""
    n = len(m)
    return sum(1 for i in range(n // 2) if m[i] >= n // 2)


def arc_lengths(m):
    n = len(m)
    return [min(m[i] - i, n - (m[i] - i)) for i in range(n) if i < m[i]]


def chord_crossings(m):
    """Pairs of arcs whose chords cross in the linear (not ring) order."""
    n = len(m)
    arcs = [(i, m[i]) for i in range(n) if i < m[i]]
    c = 0
    for x in range(len(arcs)):
        for y in range(x + 1, len(arcs)):
            a, b = arcs[x]
            d, e = arcs[y]
            if a < d < b < e or d < a < e < b:
                c += 1
    return c


def is_noncrossing(m):
    return chord_crossings(m) == 0


# ---------------------------------------------------------------- stationary
def stationary_stats(n):
    """Exact statistics of a uniform random perfect matching."""
    ms = matchings(n)
    total = len(ms)
    cross = Counter(crossing_arcs(m) for m in ms)
    lens = Counter()
    for m in ms:
        lens.update(arc_lengths(m))
    xing = Counter(chord_crossings(m) for m in ms)
    return {
        "count": total,
        "cross_dist": {k: Fraction(v, total) for k, v in sorted(cross.items())},
        "mean_cross": Fraction(sum(k * v for k, v in cross.items()), total),
        "arc_length_dist": {k: Fraction(v, sum(lens.values()))
                            for k, v in sorted(lens.items())},
        "xing_dist": {k: Fraction(v, total) for k, v in sorted(xing.items())},
        "mean_xing": Fraction(sum(k * v for k, v in xing.items()), total),
        "noncrossing": sum(1 for m in ms if is_noncrossing(m)),
        "mean_purity": sum(Fraction(1, 2 ** crossing_arcs(m)) for m in ms) / total,
    }


def mean_cross_formula(n):
    """E[#arcs crossing half cut] for uniform matching: (n/2)^2/(n-1)."""
    return Fraction((n // 2) ** 2, n - 1)


def mean_xing_formula(n):
    """E[#crossing chord pairs]: C(n/2,2)/3."""
    return Fraction((n // 2) * (n // 2 - 1), 6)


# ---------------------------------------------------------------- transitions
def _permute(m, perm):
    out = [0] * len(m)
    for i, p in enumerate(m):
        out[perm[i]] = perm[p]
    return tuple(out)


def bond_outcomes(n):
    """Per matching: list of (free_dest, doping_dest, mark_qubit_mask).

    free_dest is indexed by bond i (partner swap at bond (i, i+1));
    doping entries are per neighbouring qubit pair.  Returned as
    (matchings, index, free[n_match][n_bond], doping[n_match][n_qubit_pair])
    where doping entries are (dest_matching, qubit_mask).
    """
    ms = matchings(n)
    idx = {m: k for k, m in enumerate(ms)}
    nq = n // 2
    free = []
    doping = []
    for m in ms:
        row = []
        for i in range(n):
            j = (i + 1) % n
            a, b = m[i], m[j]
            if a == j:
                row.append(idx[m])
            else:
                m2 = list(m)
                m2[i] = b
                m2[b] = i
                m2[j] = a
                m2[a] = j
                row.append(idx[tuple(m2)])
        free.append(row)
        drow = []
        for qi in range(nq):
            qj = (qi + 1) % nq
            perm = list(range(n))
            perm[2 * qi], perm[2 * qj] = 2 * qj, 2 * qi
            perm[2 * qi + 1], perm[2 * qj + 1] = 2 * qj + 1, 2 * qi + 1
            drow.append((idx[_permute(m, perm)], (1 << qi) | (1 << qj)))
        doping.append(drow)
    return ms, idx, free, doping


def evolve(n, q, steps, exact=False, stop=None):
    """Evolve the (matching, doped-qubit-mask) distribution.

    q is a Fraction when exact=True else a float.  Returns a list of dicts
    of observables at t = 0..steps (stops early if stop(obs) is true).
    """
    ms, idx, free, doping = bond_outcomes(n)
    nq = n // 2
    one = Fraction(1) if exact else 1.0
    zero = Fraction(0) if exact else 0.0
    p_free_stay = (one - q) / n / 2
    p_free_move = (one - q) / n / 2
    p_dope = q / nq
    # per-matching / per-mask observable tables
    cross = [crossing_arcs(m) for m in ms]
    purity_m = [Fraction(1, 2 ** c) if exact else 0.5 ** c for c in cross]
    ng_mask = [(Fraction(bin(mask).count("1"), nq) if exact
                else bin(mask).count("1") / nq) for mask in range(1 << nq)]
    dc_table = []
    pe_table = []
    for m in ms:
        dc_row = []
        pe_row = []
        long_sites = [i for i in range(n)
                      if min(abs(i - m[i]), n - abs(i - m[i])) > 1]
        for mask in range(1 << nq):
            dc = sum(1 for i in range(n // 2)
                     if m[i] >= n // 2
                     and (mask >> (i // 2)) & 1
                     and (mask >> (m[i] // 2)) & 1)
            dc_row.append(dc)
            cnt = sum(1 for i in long_sites if (mask >> (i // 2)) & 1)
            pe_row.append(Fraction(cnt, n) if exact else cnt / n)
        dc_table.append(dc_row)
        pe_table.append(pe_row)
    # aggregated transitions: free dest multiplicities, doping dests
    free_agg = [list(Counter(row).items()) for row in free]
    full_mask = (1 << nq) - 1
    dist = {(idx[initial_matching(n)], 0): one}
    history = []
    for t in range(steps + 1):
        ng = zero
        all_doped = zero
        ent = zero
        doped_ent = zero
        pe_long_doped = zero
        purity = zero
        marg = defaultdict(lambda: zero)
        for (mi, mask), p in dist.items():
            marg[mi] += p
            ng += p * ng_mask[mask]
            if mask == full_mask:
                all_doped += p
            ent += p * cross[mi]
            doped_ent += p * dc_table[mi][mask]
            pe_long_doped += p * pe_table[mi][mask]
            purity += p * purity_m[mi]
        entropy = -sum(float(p) * math.log(float(p))
                       for p in marg.values() if p > 0)
        obs = {
            "t": t,
            "ng": ng,
            "all_doped": all_doped,
            "ent_cross": ent,
            "doped_ent_cross": doped_ent,
            "pe_long_doped": pe_long_doped,
            "purity": purity,
            "entropy_frac": entropy / math.log(len(ms)),
            "tv_uniform": 0.5 * sum(
                abs(float(marg.get(k, 0)) - 1.0 / len(ms))
                for k in range(len(ms))),
            "states": len(dist),
        }
        history.append(obs)
        if stop is not None and stop(obs):
            break
        if t == steps:
            break
        nd = defaultdict(lambda: zero)
        stay_p = p_free_stay * n
        for (mi, mask), p in dist.items():
            if p == 0:
                continue
            nd[(mi, mask)] += p * stay_p
            for dest, mult in free_agg[mi]:
                nd[(dest, mask)] += p * p_free_move * mult
            if q:
                for dest, mark in doping[mi]:
                    nd[(dest, mask | mark)] += p * p_dope
        dist = {k: v for k, v in nd.items() if v != 0}
    return history


def threshold_time(history, key, thr):
    for obs in history:
        if float(obs[key]) >= thr:
            return obs["t"]
    return None


# ---------------------------------------------------------------- closed forms
def ng_closed_form(n, q, t):
    """E[doped qubit fraction]: each qubit is covered by 2 of n/2 doping
    pairs, so it is marked with prob. 4q/n per step, independently of the
    matching.  Exact for Fraction q."""
    return 1 - (1 - 4 * q / n) ** t


def all_doped_closed_form(n, q, t):
    """P(every qubit doped by time t) by inclusion-exclusion over the set
    of never-touched qubits.  Exact for Fraction q."""
    nq = n // 2
    pairs = [(i, (i + 1) % nq) for i in range(nq)]
    total = Fraction(0) if isinstance(q, Fraction) else 0.0
    for r in range(nq + 1):
        for subset in combinations(range(nq), r):
            s = set(subset)
            avoid = sum(1 for a, b in pairs if a not in s and b not in s)
            p_step_avoid = (1 - q) + q * Fraction(avoid, nq) \
                if isinstance(q, Fraction) else (1 - q) + q * avoid / nq
            total += (-1) ** r * p_step_avoid ** t
    return total
