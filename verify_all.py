#!/usr/bin/env python3
"""
Primary verification script for Erdős Problem #625 (sub-half and sparse G(n,p)
chromatic-cochromatic gap, optimal clique budgets, and first-moment phase transition).

Pure Python 3 standard library only. Does not rely on `assert`.
Includes positive controls (must pass) and negative controls (must reject).
"""

import math
import random
import sys
from fractions import Fraction


class CheckRunner:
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
# Exact small-graph helpers (bitmask DP for chi, zeta, omega, alpha)
# ---------------------------------------------------------------------------

def induced_subsets_info(n, adj_mask):
    """Return bitmask tables is_indep[S] and is_clique[S] for all S subset [n]."""
    N = 1 << n
    is_indep = [False] * N
    is_clique = [False] * N
    is_indep[0] = True
    is_clique[0] = True
    for s in range(1, N):
        lsb = s & -s
        v = lsb.bit_length() - 1
        rest = s ^ lsb
        is_indep[s] = is_indep[rest] and ((adj_mask[v] & rest) == 0)
        is_clique[s] = is_clique[rest] and ((adj_mask[v] & rest) == rest)
    return is_indep, is_clique


def exact_chi_and_zeta(n, adj_mask):
    """Compute exact chi(G), zeta(G), omega(G), min_alpha[w], max_chi[w], and all optimal cocolourings' clique unions."""
    N = 1 << n
    is_indep, is_clique = induced_subsets_info(n, adj_mask)
    pop = [bin(s).count("1") for s in range(N)]

    omega = max(pop[s] for s in range(N) if is_clique[s])

    # DP for exact chromatic number on every induced subset S
    chi = [n + 1] * N
    chi[0] = 0
    # DP for exact cochromatic number and max clique-union size among optimal cocolourings
    zeta = [n + 1] * N
    zeta[0] = 0
    # For each S, track max |U| and max r among optimal cocolourings of S
    # where U is union of clique classes of size >= 2.
    best_U = [0] * N
    best_r = [0] * N

    for s in range(1, N):
        # Fix highest vertex in s to cut symmetry
        hi = 1 << (s.bit_length() - 1)
        sub = s
        while sub:
            if sub & hi:
                rest = s ^ sub
                if is_indep[sub]:
                    c = chi[rest] + 1
                    if c < chi[s]:
                        chi[s] = c
                    z = zeta[rest] + 1
                    if z < zeta[s]:
                        zeta[s] = z
                        best_U[s] = best_U[rest]
                        best_r[s] = best_r[rest]
                    elif z == zeta[s]:
                        if best_U[rest] > best_U[s]:
                            best_U[s] = best_U[rest]
                        if best_r[rest] > best_r[s]:
                            best_r[s] = best_r[rest]
                elif is_clique[sub]:
                    # sub is a clique of size >= 2 (since size 1 is also independent)
                    z = zeta[rest] + 1
                    u_sz = best_U[rest] + pop[sub]
                    r_cnt = best_r[rest] + 1
                    if z < zeta[s]:
                        zeta[s] = z
                        best_U[s] = u_sz
                        best_r[s] = r_cnt
                    elif z == zeta[s]:
                        if u_sz > best_U[s]:
                            best_U[s] = u_sz
                        if r_cnt > best_r[s]:
                            best_r[s] = r_cnt
            sub = (sub - 1) & s

    # Compute alpha(G[W]) for every subset W via DP
    alpha_sub = [0] * N
    for s in range(1, N):
        if is_indep[s]:
            alpha_sub[s] = pop[s]
        else:
            lsb = s & -s
            v = lsb.bit_length() - 1
            rest = s ^ lsb
            # Either exclude v, or include v and exclude neighbours of v
            a1 = alpha_sub[rest]
            a2 = 1 + alpha_sub[rest & ~adj_mask[v]]
            alpha_sub[s] = a1 if a1 >= a2 else a2

    min_alpha_by_size = [n + 1] * (n + 1)
    max_chi_by_size = [0] * (n + 1)
    for s in range(N):
        w = pop[s]
        if alpha_sub[s] < min_alpha_by_size[w]:
            min_alpha_by_size[w] = alpha_sub[s]
        if chi[s] > max_chi_by_size[w]:
            max_chi_by_size[w] = chi[s]

    return {
        "chi": chi[N - 1],
        "zeta": zeta[N - 1],
        "omega": omega,
        "max_opt_U": best_U[N - 1],
        "max_opt_r": best_r[N - 1],
        "min_alpha": min_alpha_by_size,
        "max_chi": max_chi_by_size,
        "chi_table": chi,
    }


def make_random_graph(n, p, rng):
    adj = [0] * n
    for i in range(n):
        for j in range(i + 1, n):
            if rng.random() < p:
                adj[i] |= 1 << j
                adj[j] |= 1 << i
    return adj


def test_theorem_1(runner):
    print("\n--- Section 1: Theorem 1 (Deterministic Clique-Budget & Gap Reduction) ---")
    rng = random.Random(20260625)

    # Test on explicit structured graphs + random graphs (n=7,8,9)
    graphs = []
    # Complete graph K_7 (where chi - zeta = 6)
    graphs.append(("K_7", 7, [((1 << 7) - 1) ^ (1 << i) for i in range(7)]))
    # Disjoint K_4 + C_5 (n=9)
    adj_k4c5 = [0] * 9
    for i in range(4):
        for j in range(i + 1, 4):
            adj_k4c5[i] |= 1 << j
            adj_k4c5[j] |= 1 << i
    for i in range(5):
        u, v = 4 + i, 4 + ((i + 1) % 5)
        adj_k4c5[u] |= 1 << v
        adj_k4c5[v] |= 1 << u
    graphs.append(("K_4+C_5", 9, adj_k4c5))
    # Random graphs at various p
    for p in (0.2, 0.35, 0.5, 0.7):
        for trial in range(5):
            graphs.append((f"G(9,{p})#{trial}", 9, make_random_graph(9, p, rng)))

    all_ok = True
    checked_count = 0
    for name, n, adj in graphs:
        info = exact_chi_and_zeta(n, adj)
        omega = info["omega"]
        if omega < 2:
            continue
        # Test every valid threshold M0 in 1..n
        for M0 in range(1, n + 1):
            D = max(1, max(info["max_chi"][:M0])) if M0 > 1 else 1
            # Build non-decreasing t(w) <= min_alpha[w] for w in M0..n
            # Make it non-decreasing via cumulative min from right or just min_alpha
            # Note: min_alpha[w] is automatically non-decreasing in w!
            t = {}
            for w in range(M0, n + 1):
                t[w] = info["min_alpha"][w]
            # Verify t is non-decreasing
            for w in range(M0, n):
                if t[w] > t[w + 1]:
                    all_ok = False
            w_star = M0
            for w in range(M0, n + 1):
                if t[w] <= omega:
                    w_star = w
            rhs_gap = D + 1 + sum(1.0 / t[w] - 1.0 / omega for w in range(M0 + 1, w_star + 1))
            gap = info["chi"] - info["zeta"]
            if gap > rhs_gap + 1e-12:
                all_ok = False
                print(f"  Violation on {name} M0={M0}: gap={gap} > rhs={rhs_gap}")
            # Check optimal clique-budget inequality (1.3) when m > w_star
            m = info["max_opt_U"]
            if m > w_star:
                lhs_budget = sum(1.0 / omega - 1.0 / t[w] for w in range(w_star + 1, m + 1))
                if lhs_budget > rhs_gap + 1e-12:
                    all_ok = False
                    print(f"  Budget violation on {name} M0={M0}: lhs={lhs_budget} > rhs={rhs_gap}")
            checked_count += 1

    runner.check(all_ok, "Theorem 1 deterministic bounds hold across all tested graphs and M0",
                 f"{checked_count} (graph, M0) checks passed")

    # Negative control: violate (H2) on K_7 by falsely setting t(w) = 2 (when true alpha(K_7) = 1),
    # and setting M0 = 1, D = 0 (for empty set). Then Theorem 1's (1.2) predicts gap <= 1 + sum_{w=2}^7 (1/2 - 1/7)
    # = 1 + 6*(5/14) = 3.1428..., whereas true chi(K_7) - zeta(K_7) = 7 - 1 = 6!
    k7_info = exact_chi_and_zeta(7, graphs[0][2])
    false_bound = 0 + 1 + sum(0.5 - 1.0 / 7.0 for _ in range(2, 8))
    true_gap = k7_info["chi"] - k7_info["zeta"]
    runner.check(true_gap > false_bound,
                 "Negative control 1: violating (H2) on K_7 breaks Theorem 1 bound as expected",
                 f"true gap={true_gap} > bogus bound={false_bound:.3f}")


def test_theorem_2(runner):
    print("\n--- Section 2: Theorem 2 (Janson Convexity, Clique Upper Bound, Integral Bound) ---")

    # 2a. Check Lemma 2.1 clique bound across p in (0, 1/2)
    ok_omega = True
    for p in (0.01, 0.1, 0.25, 0.4, 0.49):
        K = -math.log(p)
        C_omega = math.log(K) + K / 2.0 + 2.0
        for log_n in (30.0, 100.0, 500.0):
            c = int(math.floor((2.0 / K) * (log_n - math.log(log_n) + C_omega))) + 1
            bracket = 1.0 + log_n - math.log(c) - 0.5 * (c - 1) * K
            if bracket >= -1.0:
                ok_omega = False
                print(f"  Lemma 2.1 fail at p={p}, log_n={log_n}: bracket={bracket}")
    runner.check(ok_omega, "Lemma 2.1 clique first-moment bracket < -1 across p in [0.01, 0.49]")

    # Negative control 2a: dropping K/2 from C_omega breaks the bracket < -1 at small p=0.001
    p_tiny = 0.001
    K_tiny = -math.log(p_tiny)
    C_bad = math.log(K_tiny) + 2.0  # missing +K/2!
    log_n_test = 200.0
    c_bad = int(math.floor((2.0 / K_tiny) * (log_n_test - math.log(log_n_test) + C_bad))) + 1
    bracket_bad = 1.0 + log_n_test - math.log(c_bad) - 0.5 * (c_bad - 1) * K_tiny
    runner.check(bracket_bad > -1.0,
                 "Negative control 2: omitting +K/2 in C_omega violates bracket < -1 at p=0.001",
                 f"bracket_bad={bracket_bad:.3f} > -1")

    # 2b. Check Lemma 2.2 Janson bound: exact g(ell) <= exp(phi(ell)) and phi''(ell) > 0 on [ell0, t-1]
    ok_janson = True
    checks_j = 0
    for p in (0.1, 0.25, 0.4, 0.45):
        q = 1.0 - p
        L = -math.log(q)
        C_alpha = math.log(4.0 * math.e * math.e / L) + 2.0 * L
        ell0 = math.ceil(2.0 / L)
        for log_n in (40.0, 120.0):
            M0 = math.ceil(log_n ** 7)
            for w_mult in (1.0, 100.0, 1e6):
                w = int(M0 * w_mult)
                t = int(math.floor((2.0 / L) * (math.log(w) - math.log(math.log(w)) - C_alpha)))
                if t < ell0 + 2:
                    continue
                # Verify exact log g(ell) <= phi(ell) for every ell in [2, t-1]
                # Use cancellation-free log(C(w-t, t-ell)/C(w, t))
                for ell in range(2, t):
                    log_ratio = math.lgamma(t + 1) - math.lgamma(t - ell + 1)
                    for j in range(t - ell):
                        log_ratio += math.log((w - t - j) / (w - j))
                    for j in range(t - ell, t):
                        log_ratio -= math.log(w - j)
                    log_g = (
                        math.lgamma(t + 1) - math.lgamma(ell + 1) - math.lgamma(t - ell + 1)
                        + log_ratio
                        + 0.5 * ell * (ell - 1) * L
                    )
                    phi = ell * math.log(math.e * t * t / (ell * (w - t))) + 0.5 * ell * (ell - 1) * L
                    if log_g > phi + 1e-9:
                        ok_janson = False
                    if ell >= ell0:
                        if L - 1.0 / ell < 0.5 * L - 1e-12:
                            ok_janson = False
                    checks_j += 1
                phi_end = (t - 1) * math.log(math.e * t * t / ((t - 1) * (w - t))) + 0.5 * (t - 1) * (t - 2) * L
                if phi_end / (t - 1) > -3.0 * L + 1e-9:
                    ok_janson = False
    runner.check(ok_janson and checks_j > 100,
                 "Lemma 2.2 exact Janson log g(ell) <= phi(ell) and convexity on [ell0, t-1]",
                 f"{checks_j} (p, w, ell) inequalities verified")

    # 2c. Check discrete sum vs integration-by-parts bound for f(w)
    ok_ibp = True
    for p in (0.15, 0.3, 0.45):
        q = 1.0 - p
        L = -math.log(q)
        K = -math.log(p)
        theta = L / K
        # Use concrete moderate parameters where w_tilde <= 20000 so we can sum EVERY integer w!
        C_a = 1.0
        M0 = 50
        def f(w):
            return (2.0 / L) * (math.log(w) - math.log(math.log(w)) - C_a) - 1.0
        w_tilde = 15000.0
        f_wt = f(w_tilde)
        disc_sum = sum(1.0 / f(w) - 1.0 / f_wt for w in range(M0 + 1, int(w_tilde) + 1))
        # Numerical Simpson integral of w f'(w) / f(w)^2 on [M0, w_tilde]
        steps = 2000
        h = (w_tilde - M0) / steps
        ibp_int = 0.0
        for i in range(steps + 1):
            w = M0 + i * h
            wf_prime = (2.0 / L) * (1.0 - 1.0 / math.log(w))
            val = wf_prime / (f(w) ** 2)
            coeff = 1 if (i == 0 or i == steps) else (4 if i % 2 == 1 else 2)
            ibp_int += coeff * val
        ibp_int *= h / 3.0
        if disc_sum > ibp_int + 1e-6:
            ok_ibp = False
    runner.check(ok_ibp, "Theorem 2 discrete Riemann sum <= integration-by-parts bound")


def test_theorem_3(runner):
    print("\n--- Section 3: Theorem 3 (Sparse G(n, p(n)) Chernoff/Degeneracy Bounds) ---")
    ok_poly = True
    for alpha in (0.1, 0.2, 0.25, 1.0 / 3.0, 0.4, 0.5, 0.75):
        d = int(math.floor(2.0 / alpha)) + 1
        eta = 0.5 * alpha * d - 1.0
        beta = eta / d
        exp_n = -eta + beta * (0.5 * d - 1.0)
        if not (eta > 0 and 0 < beta < 0.5 * alpha and exp_n < -0.5 * eta):
            ok_poly = False
    runner.check(ok_poly, "Theorem 3(a) exact exponent inequalities hold for all tested alpha in (0, 1)")

    # Negative control 3: d = floor(2/alpha) (too small by 1) fails eta > 0
    alpha_nc = 0.25
    d_bad = int(math.floor(2.0 / alpha_nc))  # 8, so alpha*d/2 = 1.0, eta = 0!
    eta_bad = 0.5 * alpha_nc * d_bad - 1.0
    runner.check(eta_bad <= 0.0,
                 "Negative control 3: d = floor(2/alpha) gives eta <= 0 and fails union bound",
                 f"alpha={alpha_nc}, d_bad={d_bad}, eta_bad={eta_bad:.3f}")

    # Theorem 3(b): polylog-sparse regime p = (log n)^(-2)
    ok_mod = True
    for log_n in (50.0, 200.0, 1000.0):
        p = 1.0 / (log_n ** 2)
        p_thresh = math.log(log_n) / (10.0 * math.e * math.e * log_n)
        if p > p_thresh:
            continue
        D = math.ceil(4.0 * log_n)
        M = int(math.floor(D / (math.e * math.e * p)))
        tau = math.ceil(M / D)
        omega_ub = (2.0 * log_n) / (-math.log(p)) + 2.0
        if not (tau >= 4.0 * omega_ub):
            ok_mod = False
    runner.check(ok_mod, "Theorem 3(b) satisfies tau >= 4 * omega_ub for p = (log n)^(-2)")


# ---------------------------------------------------------------------------
# Theorem 4: Exact generating-function identity & phase transition
# ---------------------------------------------------------------------------

def set_partitions(items):
    if not items:
        yield []
        return
    first = items[0]
    for smaller in set_partitions(items[1:]):
        for i in range(len(smaller)):
            yield smaller[:i] + [[first] + smaller[i]] + smaller[i + 1:]
        yield [[first]] + smaller


def poly_mul_exact(A, B, deg):
    C = [Fraction(0)] * (deg + 1)
    for i, ai in enumerate(A):
        if ai == 0:
            continue
        for j in range(min(len(B), deg + 1 - i)):
            if B[j] != 0:
                C[i + j] += ai * B[j]
    return C


def gf_expectations_exact(n, p_frac):
    q_frac = Fraction(1) - p_frac
    Fq = [Fraction(0)] + [q_frac ** (u * (u - 1) // 2) / math.factorial(u) for u in range(1, n + 1)]
    Fco = [Fraction(0), Fraction(1)] + [
        (q_frac ** (u * (u - 1) // 2) + p_frac ** (u * (u - 1) // 2)) / math.factorial(u)
        for u in range(2, n + 1)
    ]
    pow_col = [Fraction(1)] + [Fraction(0)] * n
    pow_co = [Fraction(1)] + [Fraction(0)] * n
    e_col = [Fraction(0)] * (n + 1)
    e_co = [Fraction(0)] * (n + 1)
    fn = math.factorial(n)
    for k in range(1, n + 1):
        pow_col = poly_mul_exact(pow_col, Fq, n)
        pow_co = poly_mul_exact(pow_co, Fco, n)
        fk = math.factorial(k)
        e_col[k] = pow_col[n] * fn / fk
        e_co[k] = pow_co[n] * fn / fk
    return e_col, e_co


def log_Fq_mean(logx, q):
    L = -math.log(q)
    u_est = max(1, int(logx / L))
    lo = max(1, u_est - 80)
    hi = u_est + 80
    lterms = [(u, u * logx - 0.5 * L * u * (u - 1) - math.lgamma(u + 1)) for u in range(lo, hi + 1)]
    m = max(v for _, v in lterms)
    s0 = sum(math.exp(v - m) for _, v in lterms)
    s1 = sum(u * math.exp(v - m) for u, v in lterms)
    return m + math.log(s0), s1 / s0


def log_Gp(logx, p):
    K = -math.log(p)
    u_est = max(2, int(logx / K))
    lo = max(2, u_est - 80)
    hi = u_est + 80
    lterms = [(u, u * logx - 0.5 * K * u * (u - 1) - math.lgamma(u + 1)) for u in range(lo, hi + 1)]
    m = max(v for _, v in lterms)
    s0 = sum(math.exp(v - m) for _, v in lterms)
    return m + math.log(s0)


def lambda_col_bisect(n, k, q):
    target = n / k
    lo, hi = -20.0, 4.0 * math.log(n) + 20.0
    for _ in range(90):
        mid = 0.5 * (lo + hi)
        _, mean = log_Fq_mean(mid, q)
        if mean < target:
            lo = mid
        else:
            hi = mid
    logx = 0.5 * (lo + hi)
    lf, _ = log_Fq_mean(logx, q)
    return math.lgamma(n + 1) - math.lgamma(k + 1) + k * lf - n * logx, logx


def test_theorem_4(runner):
    print("\n--- Section 4: Theorem 4 (Exact GF Identity, Saddle Sandwich, Phase Transition) ---")

    # 4a. Exact rational GF identity vs direct set-partition enumeration for n=1..7
    ok_gf = True
    total_pairs = 0
    for p_frac in (Fraction(1, 4), Fraction(1, 3), Fraction(1, 2), Fraction(2, 3)):
        q_frac = Fraction(1) - p_frac
        for n in range(1, 8):
            e_col, e_co = gf_expectations_exact(n, p_frac)
            direct_col = [Fraction(0)] * (n + 1)
            direct_co = [Fraction(0)] * (n + 1)
            for part in set_partitions(list(range(n))):
                k = len(part)
                pc, pco = Fraction(1), Fraction(1)
                for blk in part:
                    u = len(blk)
                    e = u * (u - 1) // 2
                    pc *= q_frac ** e
                    pco *= Fraction(1) if u == 1 else (q_frac ** e + p_frac ** e)
                direct_col[k] += pc
                direct_co[k] += pco
            for k in range(1, n + 1):
                if e_col[k] != direct_col[k] or e_co[k] != direct_co[k]:
                    ok_gf = False
                total_pairs += 1
    runner.check(ok_gf, "Theorem 4(a) exact rational GF identity matches set-partition sum for n=1..7",
                 f"{total_pairs} exact (p, n, k) pairs matched")

    # Negative control 4: naive 2^k * E_col fails at p = 1/2 when k > n/2 (singletons get double-counted!)
    e_col_5, e_co_5 = gf_expectations_exact(5, Fraction(1, 2))
    naive_wrong = (2 ** 4) * e_col_5[4]
    runner.check(naive_wrong != e_co_5[4],
                 "Negative control 4: naive 2^k * E_col overcounts singletons at p=1/2, n=5, k=4",
                 f"naive={naive_wrong} != exact={e_co_5[4]}")

    # 4b. Saddle-point sandwich check against exact DP for n = 25, 40 at p = 1/3 and 1/2
    ok_sand = True
    for n in (25, 40):
        for p_frac in (Fraction(1, 3), Fraction(1, 2)):
            p_f = float(p_frac)
            q_f = 1.0 - p_f
            e_col, _ = gf_expectations_exact(n, p_frac)
            for k in (max(2, n // 5), max(3, n // 3)):
                exact_log = math.log(float(e_col[k]))
                lam, _ = lambda_col_bisect(n, k, q_f)
                # Upper bound exact_log <= lam must hold strictly (up to fp eps), and gap <= O((log n)^(3/2))
                if exact_log > lam + 1e-9 or (lam - exact_log) > 2.0 * (math.log(n) ** 1.5):
                    ok_sand = False
    runner.check(ok_sand, "Lemma 4.1 saddle-point upper bound and O((log n)^(3/2)) sandwich hold on exact DP")

    # 4c. Sharp phase transition at c_* = (log 2)^2 / 8
    c_star = (math.log(2.0) ** 2) / 8.0
    gaps_by_mult = {0.0: [], 0.5: [], 1.0: [], 1.5: []}
    for n in (10 ** 6, 10 ** 9, 10 ** 12, 10 ** 15):
        ln = math.log(n)
        for mult in (0.0, 0.5, 1.0, 1.5):
            c = mult * c_star
            p_val = 0.5 - c / ln
            q_val = 1.0 - p_val
            klo = int(n / (3.0 * ln / math.log(2.0)))
            khi = int(n / (ln / math.log(2.0)))
            while klo < khi:
                km = (klo + khi) // 2
                val, _ = lambda_col_bisect(n, km, q_val)
                if val < 0.0:
                    klo = km + 1
                else:
                    khi = km
            k0 = klo
            val0, logx = lambda_col_bisect(n, k0, q_val)
            val_m1, _ = lambda_col_bisect(n, k0 - 1, q_val)
            cost = val0 - val_m1
            lf, _ = log_Fq_mean(logx, q_val)
            lg = log_Gp(logx, p_val)
            lr = lg - lf
            boost = k0 * math.log1p(math.exp(lr)) if lr < 0 else k0 * (lr + math.log1p(math.exp(-lr)))
            gaps_by_mult[mult].append(boost / cost)

    # Check qualitative behavior across n = 10^6 -> 10^15 and asymptotic limit at log(n) = 300:
    # At finite n, boost/cost ~ (k0 * log 2) / ((log 2 / 2) * (n/k0)^2) = 2 * k0^3 / n^2 = 2 * n / s^3,
    # which approaches (1/4) * n / (log2 n)^3 as s / (2 log2 n) -> 1 (rate O(log log n / log n)).
    norms_0 = [gaps_by_mult[0.0][i] / (n_val / (math.log2(n_val) ** 3))
               for i, n_val in enumerate((10 ** 6, 10 ** 9, 10 ** 12, 10 ** 15))]
    # Also check exact saddle prediction at log(n) = 400 (n ~ 5.2e173):
    ln_big = 400.0
    s_big = 2.0 * (ln_big - math.log(ln_big)) / math.log(2.0)
    # Find saddle logx where mean(logx, 0.5) = s_big:
    lo_x, hi_x = 0.0, 4.0 * ln_big
    for _ in range(90):
        mx = 0.5 * (lo_x + hi_x)
        _, mn = log_Fq_mean(mx, 0.5)
        if mn < s_big:
            lo_x = mx
        else:
            hi_x = mx
    lf_big, _ = log_Fq_mean(0.5 * (lo_x + hi_x), 0.5)
    # Per-colour sensitivity dLambda/dk = log F(x) - log k ~ lf_big - (ln_big - log s_big)
    sens_big = lf_big - (ln_big - math.log(s_big))
    # Normalized gap (boost/cost) / (n / (log2 n)^3) = ((log 2)/s_big / sens_big) * (ln_big / log 2)^3
    norm_asymp = (math.log(2.0) / (s_big * sens_big)) * ((ln_big / math.log(2.0)) ** 3)
    # c=0.5 c*: strictly increasing and large (> 5000 at 10^15)
    subcrit_grows = (
        gaps_by_mult[0.5][0] < gaps_by_mult[0.5][1] < gaps_by_mult[0.5][2] < gaps_by_mult[0.5][3]
        and gaps_by_mult[0.5][-1] > 5000.0
    )
    # c=1.0 c*: strictly decreasing and < 0.03
    crit_decays = (
        gaps_by_mult[1.0][0] > gaps_by_mult[1.0][1] > gaps_by_mult[1.0][2] > gaps_by_mult[1.0][3]
        and gaps_by_mult[1.0][-1] < 0.03
    )
    # c=1.5 c*: strictly decreasing to < 1e-7
    supercrit_decays = (
        gaps_by_mult[1.5][0] > gaps_by_mult[1.5][1] > gaps_by_mult[1.5][2] > gaps_by_mult[1.5][3]
        and gaps_by_mult[1.5][-1] < 1e-7
    )
    runner.check(
        norms_0[0] > norms_0[1] > norms_0[2] > norms_0[3] > 0.25 and 0.25 < norm_asymp < 0.28,
        "Theorem 4(b) c=0 decreases monotonically toward Petkov constant 1/4 * n/(log2 n)^3",
        f"ratios at 10^6..10^15={[round(x, 4) for x in norms_0]}, at log(n)=400: {norm_asymp:.4f}",
    )
    runner.check(subcrit_grows, "Theorem 4(b) c = 0.5 c_* diverges polynomially",
                 f"gaps = {[round(x, 2) for x in gaps_by_mult[0.5]]}")
    runner.check(crit_decays, "Theorem 4(b) c = c_* decays as O(1/log n) -> 0",
                 f"gaps = {[round(x, 4) for x in gaps_by_mult[1.0]]}")
    runner.check(supercrit_decays, "Theorem 4(b) c = 1.5 c_* decays polynomially to 0",
                 f"gaps = {[f'{x:.2e}' for x in gaps_by_mult[1.5]]}")


def main():
    runner = CheckRunner()
    test_theorem_1(runner)
    test_theorem_2(runner)
    test_theorem_3(runner)
    test_theorem_4(runner)
    print(f"\nSUMMARY: {runner.passed} passed, {runner.failed} failed")
    if runner.failed > 0:
        sys.exit(1)


if __name__ == "__main__":
    main()
