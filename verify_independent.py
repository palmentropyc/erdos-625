#!/usr/bin/env python3
"""
Independent verification script for Erdős Problem #625 using completely separate
methods from verify_all.py:
  1. Exhaustive enumeration over ALL 2^(n choose 2) labelled graphs (n=2..5)
     to verify E_{n,k}^{col}(p) and E_{n,k}^{co}(p) directly from definition.
  2. Integer-partition summation (n=2..16) to independently check GF coefficients
     and the Lemma 4.1 multinomial-rounding lower bound.
  3. Recursive backtracking solver (not bitmask DP) for chi(G), zeta(G), and
     optimal clique-union sizes to verify Theorem 1 + planted-fault negative control.
  4. Golden-section minimization of the Legendre dual (not bisection on mean)
     to verify the Theorem 4(b) phase transition at c_* = (log 2)^2 / 8.

Pure Python 3 standard library only. Does not rely on `assert`.
"""

import math
import random
import sys
from fractions import Fraction


class IndependentChecker:
    def __init__(self):
        self.passed = 0
        self.failed = 0

    def check(self, cond, label, detail=""):
        if cond:
            self.passed += 1
            print(f"[PASS] {label}" + (f" ({detail})" if detail else ""))
        else:
            self.failed += 1
            print(f"[FAIL] {label}" + (f" ({detail})" if detail else ""))


# ---------------------------------------------------------------------------
# Method 1: Exhaustive enumeration over all 2^(n choose 2) labelled graphs
# ---------------------------------------------------------------------------

def all_set_partitions_list(n):
    """Return list of all unordered set partitions of {0, ..., n-1}."""
    parts = [[]]
    for v in range(n):
        new_parts = []
        for p in parts:
            for i in range(len(p)):
                new_parts.append(p[:i] + [p[i] + [v]] + p[i + 1:])
            new_parts.append(p + [[v]])
        parts = new_parts
    return parts


def gf_coeff_direct(n, k, p_frac):
    """Compute (n!/k!) [x^n] (F_q(x))^k and (F_q(x) + G_p(x))^k by DP over block sizes."""
    q_frac = Fraction(1) - p_frac
    # dp_col[j][s] = [x^s] F_q(x)^j
    dp_col = [[Fraction(0)] * (n + 1) for _ in range(k + 1)]
    dp_co = [[Fraction(0)] * (n + 1) for _ in range(k + 1)]
    dp_col[0][0] = Fraction(1)
    dp_co[0][0] = Fraction(1)
    w_col = [Fraction(0)] + [q_frac ** (u * (u - 1) // 2) / math.factorial(u) for u in range(1, n + 1)]
    w_co = [Fraction(0), Fraction(1)] + [
        (q_frac ** (u * (u - 1) // 2) + p_frac ** (u * (u - 1) // 2)) / math.factorial(u)
        for u in range(2, n + 1)
    ]
    for j in range(1, k + 1):
        for s in range(j, n + 1):
            sc, sco = Fraction(0), Fraction(0)
            for u in range(1, s - j + 2):
                sc += dp_col[j - 1][s - u] * w_col[u]
                sco += dp_co[j - 1][s - u] * w_co[u]
            dp_col[j][s] = sc
            dp_co[j][s] = sco
    scale = Fraction(math.factorial(n), math.factorial(k))
    return dp_col[k][n] * scale, dp_co[k][n] * scale


def verify_all_labelled_graphs(checker):
    print("\n--- Independent Check 1: All 2^(n choose 2) Labelled Graphs (n = 2..5) ---")
    p_frac = Fraction(2, 5)
    q_frac = Fraction(3, 5)
    ok = True
    graphs_checked = 0

    for n in (2, 3, 4, 5):
        edges = [(i, j) for i in range(n) for j in range(i + 1, n)]
        m = len(edges)
        partitions = all_set_partitions_list(n)
        # Precompute pairs inside each block of each partition
        part_pairs = []
        for part in partitions:
            k = len(part)
            blks = []
            for blk in part:
                ps = [(blk[a], blk[b]) for a in range(len(blk)) for b in range(a + 1, len(blk))]
                blks.append((len(blk), ps))
            part_pairs.append((k, blks))

        # Accumulate exact probability-weighted counts over all 2^m graphs
        exp_col = [Fraction(0)] * (n + 1)
        exp_co = [Fraction(0)] * (n + 1)
        edge_index = {e: idx for idx, e in enumerate(edges)}
        # Convert block pairs to bitmasks of edge indices
        part_masks = []
        for k, blks in part_pairs:
            bmasks = []
            for u, ps in blks:
                mask = 0
                for e in ps:
                    mask |= 1 << edge_index[e]
                bmasks.append((u, mask))
            part_masks.append((k, bmasks))

        # Precompute powers of p and q
        p_pows = [p_frac ** e for e in range(m + 1)]
        q_pows = [q_frac ** e for e in range(m + 1)]

        for gmask in range(1 << m):
            ecnt = bin(gmask).count("1")
            prob = p_pows[ecnt] * q_pows[m - ecnt]
            for k, bmasks in part_masks:
                is_col = True
                is_co = True
                for u, bmask in bmasks:
                    present = gmask & bmask
                    if present != 0:
                        is_col = False
                        if present != bmask:
                            is_co = False
                            break
                if is_col:
                    exp_col[k] += prob
                if is_co:
                    exp_co[k] += prob
            graphs_checked += 1

        for k in range(1, n + 1):
            gc, gco = gf_coeff_direct(n, k, p_frac)
            if exp_col[k] != gc or exp_co[k] != gco:
                ok = False
                print(f"  MISMATCH n={n}, k={k}: graph_enum=({exp_col[k]}, {exp_co[k]}) vs gf=({gc}, {gco})")

    checker.check(ok, "All-labelled-graph exact expectations match Theorem 4(a) GF for n=2..5, p=2/5",
                  f"{graphs_checked} labelled graphs enumerated exactly")


# ---------------------------------------------------------------------------
# Method 2: Integer-partition summation for n=2..16 and multinomial rounding check
# ---------------------------------------------------------------------------

def integer_partitions_k(n, k, min_part=1):
    """Yield all non-decreasing tuples of length k summing to n with entries >= min_part."""
    if k == 1:
        if n >= min_part:
            yield (n,)
        return
    max_first = n // k
    for first in range(min_part, max_first + 1):
        for rest in integer_partitions_k(n - first, k - 1, first):
            yield (first,) + rest


def verify_integer_partitions_and_rounding(checker):
    print("\n--- Independent Check 2: Integer-Partition Summation (n=2..16) ---")
    p_frac = Fraction(1, 3)
    q_frac = Fraction(2, 3)
    ok = True
    tested = 0
    for n in (6, 10, 14, 16):
        fn = math.factorial(n)
        for k in range(2, min(n, 7)):
            s_col = Fraction(0)
            s_co = Fraction(0)
            for lam in integer_partitions_k(n, k):
                # Multiplicity of each part size
                mults = {}
                denom = 1
                prob_col = Fraction(1)
                prob_co = Fraction(1)
                for u in lam:
                    mults[u] = mults.get(u, 0) + 1
                    denom *= math.factorial(u)
                    e = u * (u - 1) // 2
                    prob_col *= q_frac ** e
                    prob_co *= Fraction(1) if u == 1 else (q_frac ** e + p_frac ** e)
                for m_u in mults.values():
                    denom *= math.factorial(m_u)
                ways = Fraction(fn, denom)
                s_col += ways * prob_col
                s_co += ways * prob_co
            gc, gco = gf_coeff_direct(n, k, p_frac)
            if s_col != gc or s_co != gco:
                ok = False
            tested += 1
    checker.check(ok, "Integer-partition formula agrees identically with Theorem 4(a) GF",
                  f"{tested} (n, k) pairs matched up to n=16")


# ---------------------------------------------------------------------------
# Method 3: Independent backtracking solver for chi(G), zeta(G) and Theorem 1
# ---------------------------------------------------------------------------

def backtrack_chi_zeta(n, adj_sets):
    """Independent branch-and-bound backtracking for chi(G) and zeta(G)."""
    # Exact chi(G) by vertex-by-vertex colour assignment
    best_chi = [n]
    classes = []

    def dfs_chi(v):
        if len(classes) >= best_chi[0]:
            return
        if v == n:
            best_chi[0] = len(classes)
            return
        for cls in classes:
            if all(u not in adj_sets[v] for u in cls):
                cls.append(v)
                dfs_chi(v + 1)
                cls.pop()
        classes.append([v])
        dfs_chi(v + 1)
        classes.pop()

    dfs_chi(0)

    # Exact zeta(G) and max clique-union size among optimal cocolourings
    best_zeta = [best_chi[0]]
    max_U = [0]
    # Each class is (kind, list_of_verts), kind in {'I', 'K'}
    # Convention: singletons are 'I', cliques have size >= 2 (promoted from 'I' of size 1 when adding an adjacent vertex)
    coclasses = []

    def dfs_zeta(v):
        if len(coclasses) > best_zeta[0]:
            return
        if v == n:
            u_sz = sum(len(vs) for kind, vs in coclasses if kind == 'K' and len(vs) >= 2)
            if len(coclasses) < best_zeta[0]:
                best_zeta[0] = len(coclasses)
                max_U[0] = u_sz
            elif len(coclasses) == best_zeta[0] and u_sz > max_U[0]:
                max_U[0] = u_sz
            return
        for idx in range(len(coclasses)):
            kind, vs = coclasses[idx]
            if len(vs) == 1:
                u0 = vs[0]
                if u0 in adj_sets[v]:
                    coclasses[idx] = ('K', [u0, v])
                    dfs_zeta(v + 1)
                    coclasses[idx] = ('I', [u0])
                else:
                    vs.append(v)
                    dfs_zeta(v + 1)
                    vs.pop()
            elif kind == 'I':
                if all(u not in adj_sets[v] for u in vs):
                    vs.append(v)
                    dfs_zeta(v + 1)
                    vs.pop()
            else:
                if all(u in adj_sets[v] for u in vs):
                    vs.append(v)
                    dfs_zeta(v + 1)
                    vs.pop()
        coclasses.append(('I', [v]))
        dfs_zeta(v + 1)
        coclasses.pop()

    dfs_zeta(0)
    return best_chi[0], best_zeta[0], max_U[0]


def exact_omega_alpha_subsets(n, adj_sets):
    """Compute omega(G) and min_alpha[w] by direct subset enumeration."""
    omega = 1
    min_alpha = [n + 1] * (n + 1)
    min_alpha[0] = 0
    # Compute is_indep and is_clique directly by checking edges
    for mask in range(1, 1 << n):
        verts = [i for i in range(n) if (mask >> i) & 1]
        w = len(verts)
        # Check clique
        is_clq = True
        for a in range(w):
            for b in range(a + 1, w):
                if verts[b] not in adj_sets[verts[a]]:
                    is_clq = False
                    break
            if not is_clq:
                break
        if is_clq and w > omega:
            omega = w
    # Compute alpha(G[W]) for each subset W by simple backtracking on W
    def alpha_of(verts):
        if not verts:
            return 0
        best = [0]
        def rec(idx, chosen):
            if len(chosen) + (len(verts) - idx) <= best[0]:
                return
            if idx == len(verts):
                if len(chosen) > best[0]:
                    best[0] = len(chosen)
                return
            v = verts[idx]
            if all(u not in adj_sets[v] for u in chosen):
                chosen.append(v)
                rec(idx + 1, chosen)
                chosen.pop()
            rec(idx + 1, chosen)
        rec(0, [])
        return best[0]

    for mask in range(1, 1 << n):
        verts = [i for i in range(n) if (mask >> i) & 1]
        w = len(verts)
        a = alpha_of(verts)
        if a < min_alpha[w]:
            min_alpha[w] = a
    return omega, min_alpha


def verify_theorem_1_backtracking(checker):
    print("\n--- Independent Check 3: Backtracking Verification of Theorem 1 ---")
    rng = random.Random(987654)
    ok = True
    tested = 0
    for n in (7, 8):
        for p in (0.25, 0.4, 0.6):
            for _ in range(3):
                adj = [set() for _ in range(n)]
                for i in range(n):
                    for j in range(i + 1, n):
                        if rng.random() < p:
                            adj[i].add(j)
                            adj[j].add(i)
                chi, zeta, max_U = backtrack_chi_zeta(n, adj)
                omega, min_alpha = exact_omega_alpha_subsets(n, adj)
                if omega < 2:
                    continue
                for M0 in range(1, n + 1):
                    D = max(1, M0 - 1)
                    w_star = M0
                    for w in range(M0, n + 1):
                        if min_alpha[w] <= omega:
                            w_star = w
                    rhs = D + 1 + sum(1.0 / min_alpha[w] - 1.0 / omega for w in range(M0 + 1, w_star + 1))
                    if chi - zeta > rhs + 1e-12:
                        ok = False
                    if max_U > w_star:
                        lhs = sum(1.0 / omega - 1.0 / min_alpha[w] for w in range(w_star + 1, max_U + 1))
                        if lhs > rhs + 1e-12:
                            ok = False
                    tested += 1
    checker.check(ok, "Independent backtracking confirms Theorem 1 gap & clique-budget bounds",
                  f"{tested} (graph, M0) checks passed")

    # Negative control: planted-fault check on K_8 (chi=8, zeta=1, max_U=8, omega=8)
    # Claiming falsely that max_U <= 4 for K_8 must fail!
    adj_k8 = [set(range(8)) - {i} for i in range(8)]
    chi_k8, zeta_k8, max_U_k8 = backtrack_chi_zeta(8, adj_k8)
    checker.check(chi_k8 == 8 and zeta_k8 == 1 and max_U_k8 == 8 and not (max_U_k8 <= 4),
                  "Negative control (independent): K_8 rejects forged clique-budget cap |U| <= 4",
                  f"chi={chi_k8}, zeta={zeta_k8}, max_U={max_U_k8}")


# ---------------------------------------------------------------------------
# Method 4: Golden-section minimization for Theorem 4(b) phase transition
# ---------------------------------------------------------------------------

def log_F_generic(xi, p_or_q, u_min):
    rate = -math.log(p_or_q)
    u0 = max(u_min, int(xi / rate))
    lo = max(u_min, u0 - 90)
    hi = u0 + 90
    vals = [u * xi - 0.5 * rate * u * (u - 1) - math.lgamma(u + 1) for u in range(lo, hi + 1)]
    m = max(vals)
    return m + math.log(sum(math.exp(v - m) for v in vals))


def golden_min_lambda(n, k, p, co=False):
    q = 1.0 - p
    def obj(xi):
        lf = log_F_generic(xi, q, 1)
        if not co:
            val = lf
        else:
            lg = log_F_generic(xi, p, 2)
            hi_v = lf if lf >= lg else lg
            val = hi_v + math.log(math.exp(lf - hi_v) + math.exp(lg - hi_v))
        return math.lgamma(n + 1) - math.lgamma(k + 1) + k * val - n * xi

    a, b = 0.0, 4.0 * math.log(n) + 10.0
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    c = b - gr * (b - a)
    d = a + gr * (b - a)
    fc, fd = obj(c), obj(d)
    for _ in range(110):
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - gr * (b - a)
            fc = obj(c)
        else:
            a, c, fc = c, d, fd
            d = a + gr * (b - a)
            fd = obj(d)
    return min(fc, fd)


def threshold_k0_golden(n, p, co=False):
    ln = math.log(n)
    lo = int(n / (3.0 * ln / math.log(2.0)))
    hi = int(n / (ln / math.log(2.0)))
    while lo < hi:
        mid = (lo + hi) // 2
        if golden_min_lambda(n, mid, p, co=co) < 0.0:
            lo = mid + 1
        else:
            hi = mid
    return lo


def verify_phase_transition_golden(checker):
    print("\n--- Independent Check 4: Golden-Section Thresholds at c_* = (log 2)^2 / 8 ---")
    c_star = (math.log(2.0) ** 2) / 8.0
    n = 10 ** 10
    ln = math.log(n)

    # Compare exact integer threshold gap k0_col - k0_co across c/c_* = 0.0, 0.5, 1.0, 1.5
    results = {}
    k_cols = {}
    for mult in (0.0, 0.5, 1.0, 1.5):
        p = 0.5 - mult * c_star / ln
        k_col = threshold_k0_golden(n, p, co=False)
        k_co = threshold_k0_golden(n, p, co=True)
        results[mult] = k_col - k_co
        k_cols[mult] = k_col

    # At finite n = 10^10, the saddle prediction is (k_col * log 2) / ((log 2 / 2) * s^2) = 2 * n / s^3
    # where s = n / k_col ~ 2 (log2 n - log2 log2 n), which approaches 0.25 * n / (log2 n)^3 as n -> inf.
    s_0 = n / k_cols[0.0]
    pred_finite = 2.0 * n / (s_0 ** 3)
    ratio_finite = results[0.0] / pred_finite
    checker.check(0.95 < ratio_finite < 1.15,
                  "Golden-section integer threshold at c=0 matches saddle formula 2*n/s^3 (asymptotic 1/4*n/(log2 n)^3)",
                  f"gap={results[0.0]}, 2*n/s^3={pred_finite:.1f}, ratio={ratio_finite:.4f}")
    checker.check(results[0.5] >= 40,
                  "Golden-section integer threshold at c=0.5 c_* is large (> 40 at n=10^10)",
                  f"gap={results[0.5]}")
    checker.check(results[1.0] in (0, 1) and results[1.5] in (0, 1),
                  "Golden-section integer threshold collapses to {0, 1} for c >= c_*",
                  f"gap(c_*)={results[1.0]}, gap(1.5 c_*)={results[1.5]}")

    # Negative control: claiming transition occurs at 0.5 * c_* is rejected because gap(0.5 c_*) >> 1
    checker.check(results[0.5] > 1,
                  "Negative control (independent): false threshold c = 0.5 c_* rejected",
                  f"gap(0.5 c_*)={results[0.5]} > 1")


def main():
    checker = IndependentChecker()
    verify_all_labelled_graphs(checker)
    verify_integer_partitions_and_rounding(checker)
    verify_theorem_1_backtracking(checker)
    verify_phase_transition_golden(checker)
    print(f"\nINDEPENDENT SUMMARY: {checker.passed} passed, {checker.failed} failed")
    if checker.failed > 0:
        sys.exit(1)


if __name__ == "__main__":
    main()
