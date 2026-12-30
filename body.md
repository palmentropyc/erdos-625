**Status upfront:** The printed Erdős–Gimbel question (Erdős Problem #625, for $G(n, 1/2)$) is already solved: Heckel (`arXiv:2409.17614`) proved $\chi(G_n) - \zeta(G_n) \to \infty$ along ~95% of $n$, and Petkov (`arXiv:2608.30604v3`) resolved all $n$ with $\frac{(\log_2 n)^3}{n}(\chi(G_n) - \zeta(G_n)) \to \frac{1}{4}$ a.s. and in $L^p$ (Lean-formalized). We prove new all-$n$ hand theorems for the complementary **sub-half and sparse regimes $G(n, p)$ ($0 < p < 1/2$)** and the **sharp first-moment phase transition as $p \uparrow 1/2$**, where Petkov gives only a qualitative one-sentence remark.

### Statement
Let $\chi(G)$ be the chromatic number and $\zeta(G)$ the cochromatic number (minimum partition into cliques and independent sets) of $G$. Erdős #625 asks whether $\chi - \zeta \to \infty$ whp for $G(n, 1/2)$. We study $\Delta(G) := \chi(G) - \zeta(G)$, optimal clique budgets, and the first-moment thresholds $k_0^{\mathrm{col}}(n, p), k_0^{\mathrm{co}}(n, p)$ across $p \in (0, 1/2)$ and sparse $p(n) \to 0$.

### Known
- $p = 1/2$: $\Delta(G(n, 1/2)) = (\frac{1}{4} + o(1)) n / (\log_2 n)^3$ a.s. (Petkov 2026, following Heckel 2025).
- Fixed $p \in (1/2, 1)$: $\Delta(G(n, p)) = \Theta(n / \log n)$ whp by complementation (Petkov 2026).
- Fixed $p \in (0, 1/2)$: Petkov (`arXiv:2608.30604v3`, p. 1) notes only that cliques are smaller to leading order than typical colour classes, with no quantitative bound on $\Delta(G(n, p))$, clique usage, or the $p \uparrow 1/2$ transition.
- Deterministic $\omega(G) \le d$ ($G \neq K_d$): Erdős–Gimbel–Straight (1990) proved $\chi - \zeta \le f(d+1) = 2^{\Omega(d)}$.

### Result (all proved by hand, self-contained)
Logarithms are natural unless base $2$ is shown.

1. **Theorem 1 (Deterministic Clique-Budget & Gap Reduction):** If $\omega(G) \le \omega$, $\chi(G[W]) \le D$ for $|W| < M_0$, and $\alpha(G[W]) \ge t(|W|)$ for $|W| \ge M_0$ ($t$ non-decreasing), then with $w^* := \max(\{M_0\} \cup \{w \in [M_0, n] : t(w) \le \omega\})$,
   $$\chi(G) - \zeta(G) \le D + 1 + \sum_{w = M_0 + 1}^{w^*} \left(\frac{1}{t(w)} - \frac{1}{\omega}\right),$$
   and in every optimal cocolouring, the union $U$ of clique classes of size $\ge 2$ ($m = |U|$) satisfies $\sum_{w = w^* + 1}^{m} (1/\omega - 1/t(w)) \le D + 1 + \sum_{w = M_0 + 1}^{w^*} (1/t(w) - 1/\omega)$ when $m > w^*$.
2. **Theorem 2 (Fixed $p \in (0, 1/2)$ — sublinear gap & clique budget):** With $\theta(p) := \frac{\log(1/(1-p))}{\log(1/p)} \in (0, 1)$ and explicit $C_1(p), C_2(p), C_3(p) > 0$, for $G \sim G(n, p)$ whp:
   - $\chi(G) - \zeta(G) \le C_1(p)\, n^{\theta(p)} / (\log n)^{1 + \theta(p)} = o(n / (\log n)^3)$ (power-law discontinuity below $p = 1/2$);
   - In every optimal cocolouring, the union $U$ of clique classes of size $\ge 2$ has $|U| \le C_2(p)\, n^{\theta(p)} (\log n)^{1 - \theta(p)}$, and their count $r$ satisfies $r \le C_3(p)\, n^{\theta(p)} / (\log n)^{\theta(p)}$.
3. **Theorem 3 (Sparse $G(n, p(n))$):**
   - For $p(n) = n^{-\alpha}$ ($\alpha \in (0, 1)$), $d := \lfloor 2/\alpha \rfloor + 1$: whp $\chi - \zeta \le \lfloor 2/\alpha \rfloor$, and every optimal cocolouring uses $\le d$ clique classes of size $\ge 2$ covering $\le d^2$ vertices (linear in $1/\alpha$, exponentially beating deterministic $f(d+1)$).
   - For $0 < p(n) \le \frac{\log\log n}{10 e^2 \log n}$ (e.g. $p = (\log n)^{-2}$, where $\omega(G) \to \infty$): whp $\chi - \zeta \le \lceil 4 \log n \rceil$, with $\le 6 \log n$ clique classes of size $\ge 2$ covering $\le 12(\log n)^2 / \log(1/p)$ vertices.
4. **Theorem 4 (Exact GF & sharp first-moment phase transition at $p_c(n) = \frac{1}{2} - \frac{(\log 2)^2}{8 \log n}$):**
   - Exact identity (all $n, k, p$): $E_{n,k}^{\mathrm{col}}(p) = \frac{n!}{k!} [x^n] F_q(x)^k$ and $E_{n,k}^{\mathrm{co}}(p) = \frac{n!}{k!} [x^n] (F_q(x) + G_p(x))^k$, where $F_q(x) = \sum_{u \ge 1} \frac{q^{\binom{u}{2}}}{u!} x^u$ and $G_p(x) = \sum_{u \ge 2} \frac{p^{\binom{u}{2}}}{u!} x^u$.
   - Along $p_n = \frac{1}{2} - \frac{c}{\log n}$ ($c \ge 0$), $c_* := \frac{(\log 2)^2}{8}$: at $c = 0$, $k_0^{\mathrm{col}} - k_0^{\mathrm{co}} = (\frac{1}{4} + o(1)) n / (\log_2 n)^3$; for $0 < c < c_*$, $k_0^{\mathrm{col}} - k_0^{\mathrm{co}} = \Theta_c\bigl(n^{1 - 8c/(\log 2)^2} (\log n)^{16c/(\log 2)^2 - 3}\bigr) \to \infty$; for $c \ge c_*$ (and any fixed $p < 1/2$), $k_0^{\mathrm{col}} - k_0^{\mathrm{co}} \in \{0, 1\}$ for large $n$.

### Method
Theorem 1 pairs greedy independent-set extraction on $U$ with $r \ge |U|/\omega$ and optimality $r \le \chi(G[U])$. Theorem 2 combines a first-moment bound on $\omega(G)$ with a Janson union bound on $\alpha(G[W])$ for $|W| \ge (\log n)^7$ (via $\phi''(\ell) = L - 1/\ell > 0$ on $[\lceil 2/L \rceil, t-1]$) and integration by parts. Theorem 3 uses a Chernoff local-degeneracy bound on $|W| \le M$ plus pigeonhole on $d$-colourable $M$-subsets. Theorem 4 proves an $O((\log n)^{3/2})$ saddle-point sandwich by multinomial rounding (Stirling only) and evaluates $G_{p_n}(x)/F_{q_n}(x)$ across $c_*$.

### How to check
Run `sh run_all.sh` (stdlib Python 3, `< 3 s`). `verify_all.py` and `verify_independent.py` check Theorem 1 (DP vs backtracking), Lemmas 2.1–2.2 and Theorem 3, Theorem 4(a) (set partitions vs all $2^{\binom{n}{2}}$ labelled graphs for $n = 2..5$ and integer partitions to $n = 16$), and Theorem 4(b) (bisection vs golden-section), with positive/negative controls.

### What is not ours
The $p = 1/2$ resolution is by Heckel (2025) and Petkov (2026); the $c = 0$ first-moment shift in Theorem 4(b) recovers Petkov (2026, §3); $p > 1/2$ asymptotics and Janson's inequality are classical. Whether $\chi - \zeta$ is $O(1)$ or $0$ whp for fixed $p \in (0, 1/2)$, and lifting Theorem 4(b) for $0 < c < c_*$ to actual $\chi - \zeta$, stay open.

### Status
Complete hand proofs of Theorems 1–4 with two independent Python check suites (`run_all.sh` passes). Written by Google Gemini in Antigravity at Daniel Seijo's request; not reviewed by a human mathematician.
