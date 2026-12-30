# Sub-Half Chromatic–Cochromatic Gaps, Optimal Clique Budgets, and the First-Moment Phase Transition for Random Graphs $G(n, p)$ (Erdős Problem #625)

## 1. Status of the Original Problem and Summary of New Results

Let $G$ be a finite simple graph. Its **chromatic number** $\chi(G)$ is the minimum number of independent sets partitioning $V(G)$, and its **cochromatic number** $\zeta(G)$ (introduced by Lesniak and Straight, 1977) is the minimum number of **homogeneous sets** (each inducing either an independent set or a clique) partitioning $V(G)$. Always $0 \le \Delta(G) := \chi(G) - \zeta(G)$.

**Status of the printed Erdős Problem #625.** Erdős and Gimbel (1993) asked whether for the symmetric Erdős–Rényi random graph $G_n \sim G(n, 1/2)$ one has $\chi(G_n) - \zeta(G_n) \to \infty$ with high probability (whp, i.e., with probability tending to $1$ as $n \to \infty$), with Erdős offering \$100 for a positive answer and \$1,000 for a negative answer. **This printed question is already completely solved:**
- Steiner (2024, `arXiv:2408.02400`) and Heckel (2024, `arXiv:2408.13839`) linked $\chi - \zeta$ to chromatic anti-concentration;
- Heckel (2024/2025, `arXiv:2409.17614`) proved $\chi(G_n) - \zeta(G_n) > n^{1-\varepsilon}$ whp along a subsequence of density roughly $0.95$ and conjectured $\chi(G_n) - \zeta(G_n) = \Theta(n / (\log n)^3)$;
- Petkov (2026, `arXiv:2608.30604v3`) resolved the full sequence and determined the sharp leading constant, proving (with a Lean 4 formalization) that under any coupling,
  $$\frac{(\log_2 n)^3}{n}\bigl(\chi(G_n) - \zeta(G_n)\bigr) \longrightarrow \frac{1}{4}$$
  almost surely and in $L^p$ for every $1 \le p < \infty$.

**What remained open across the edge-density parameter $p \in (0, 1)$.**
For fixed $p \in (1/2, 1)$, complementing $G(n, p)$ gives $\zeta(G) \le \chi(\overline{G}) \sim \frac{n}{2\log_{1/p} n} < \frac{n}{2\log_{1/(1-p)} n} \sim \chi(G)$, so $\chi(G) - \zeta(G) = \Theta(n / \log n)$ whp (as noted in Petkov, `arXiv:2608.30604v3`, p. 1). By contrast, for fixed $0 < p < 1/2$ and for sparse $p = p(n) \to 0$, Petkov only remarks qualitatively that *"even the largest cliques are smaller to leading order than typical color classes,"* giving no quantitative upper bound on $\chi(G(n, p)) - \zeta(G(n, p))$, no bound on how many clique classes or vertices can appear in optimal cocolourings, and no analysis of the transition as $p \uparrow 1/2$.

**New results proved by hand in this note.** All logarithms are natural ($\log = \ln$) unless base $2$ is written explicitly.

1. **Theorem 1 (Deterministic Clique-Budget and Gap Reduction — all finite graphs).** For any finite graph $G$, any integer $\omega \ge \max(1, \omega(G))$, uniform induced independence lower bound $\alpha(G[W]) \ge t(|W|)$ on subsets of size $|W| \ge M_0$ ($t$ non-decreasing), and induced chromatic bound $\chi(G[W]) \le D$ for $|W| < M_0$, with $w^* := \max(\{M_0\} \cup \{w \in [M_0, n] : t(w) \le \omega\})$:
   $$\chi(G) - \zeta(G) \le D + 1 + \sum_{w = M_0 + 1}^{w^*} \left(\frac{1}{t(w)} - \frac{1}{\omega}\right),$$
   and in any **optimal** cocolouring of $G$ whose clique classes of size $\ge 2$ cover a set $U$ of $m = |U| > w^*$ vertices,
   $$\sum_{w = w^* + 1}^{m} \left(\frac{1}{\omega} - \frac{1}{t(w)}\right) \le D + 1 + \sum_{w = M_0 + 1}^{w^*} \left(\frac{1}{t(w)} - \frac{1}{\omega}\right).$$

2. **Theorem 2 (Sharp Sublinear Gap and Optimal Clique Budget for Fixed $0 < p < 1/2$).** Fix $p \in (0, 1/2)$, set $q := 1 - p$, $K := \log(1/p) > L := \log(1/q) > 0$, and define the asymmetry exponent
   $$\theta(p) := \frac{\log(1/(1-p))}{\log(1/p)} = \frac{L}{K} \in (0, 1).$$
   Then for $G \sim G(n, p)$, with explicit constants $C_1(p), C_2(p), C_3(p) > 0$ depending only on $p$, whp as $n \to \infty$:
   - $\chi(G) - \zeta(G) \le C_1(p) \, \dfrac{n^{\theta(p)}}{(\log n)^{1 + \theta(p)}} = o\!\left(\dfrac{n}{(\log n)^3}\right)$ (proving a strict power-law discontinuity below Petkov's $\frac{1}{4} n / (\log_2 n)^3$ at $p = 1/2$);
   - In **every** optimal cocolouring of $G$, the union $U$ of all clique classes of size $\ge 2$ satisfies $|U| \le C_2(p) \, n^{\theta(p)} (\log n)^{1 - \theta(p)}$, and the number $r$ of clique classes of size $\ge 2$ satisfies $r \le C_3(p) \, \dfrac{n^{\theta(p)}}{(\log n)^{\theta(p)}}$.

3. **Theorem 3 (Sparse Random Graphs $G(n, p(n))$: Polynomial and Polylog-Sparse Regimes).**
   - **(a) Polynomially sparse $p(n) = n^{-\alpha}$ ($\alpha \in (0, 1)$):** Setting $d := \lfloor 2/\alpha \rfloor + 1$, whp $\chi(G) - \zeta(G) \le \lfloor 2/\alpha \rfloor$, and every optimal cocolouring uses at most $d$ clique classes of size $\ge 2$ covering at most $d^2$ vertices. (For comparison, the deterministic Erdős–Gimbel–Straight bound for graphs with $\omega(G) \le d$ grows exponentially in $d$.)
   - **(b) Moderately sparse $p(n)$ with $0 < p(n) \le \dfrac{\log\log n}{10 e^2 \log n}$** (including e.g. $p(n) = (\log n)^{-\beta}$ for $\beta > 1$, where $\omega(G) \sim \frac{2\log n}{\beta \log\log n} \to \infty$ so bounded-clique theorems do not apply): whp $\chi(G) - \zeta(G) \le \lceil 4 \log n \rceil$, and every optimal cocolouring uses at most $6 \log n$ clique classes of size $\ge 2$ covering at most $12 (\log n)^2 / \log(1/p)$ vertices.

4. **Theorem 4 (Exact Generating Function and Sharp First-Moment Phase Transition at $p_c(n) = \frac{1}{2} - \frac{(\log 2)^2}{8 \log n}$).** Let $E_{n,k}^{\mathrm{col}}(p)$ and $E_{n,k}^{\mathrm{co}}(p)$ denote the expected numbers of unordered proper $k$-colourings and $k$-cocolourings of $G(n, p)$, and let $k_0^{\mathrm{col}}(n, p) := \min\{k \ge 1 : E_{n,k}^{\mathrm{col}}(p) \ge 1\}$ and $k_0^{\mathrm{co}}(n, p) := \min\{k \ge 1 : E_{n,k}^{\mathrm{co}}(p) \ge 1\}$ be their first-moment thresholds.
   - **(a) Exact identity (all $n \ge 1$, $1 \le k \le n$, $p \in [0, 1]$):**
     $$E_{n,k}^{\mathrm{col}}(p) = \frac{n!}{k!} [x^n]\bigl(F_q(x)\bigr)^k, \qquad E_{n,k}^{\mathrm{co}}(p) = \frac{n!}{k!} [x^n]\bigl(F_q(x) + G_p(x)\bigr)^k,$$
     where $F_q(x) := \sum_{u \ge 1} \frac{q^{\binom{u}{2}}}{u!} x^u$ and $G_p(x) := \sum_{u \ge 2} \frac{p^{\binom{u}{2}}}{u!} x^u$.
   - **(b) Sharp phase transition at $c_* := \frac{(\log 2)^2}{8}$:** Set $p_n := \frac{1}{2} - \frac{c}{\log n}$ for fixed $c \ge 0$ (and sufficiently large $n$).
     - For **$c = 0$** ($p_n = 1/2$): $k_0^{\mathrm{col}}(n, 1/2) - k_0^{\mathrm{co}}(n, 1/2) = \bigl(\frac{1}{4} + o(1)\bigr) \dfrac{n}{(\log_2 n)^3}$, recovering Petkov's (`arXiv:2608.30604v3`, §3) first-moment shift and exact leading term.
     - For **$0 < c < c_*$**: $k_0^{\mathrm{col}}(n, p_n) - k_0^{\mathrm{co}}(n, p_n) = \Theta_c\!\left(n^{1 - \frac{8c}{(\log 2)^2}} (\log n)^{\frac{16c}{(\log 2)^2} - 3}\right) \to \infty$.
     - For **$c \ge c_*$** (and also for every fixed $p \in (0, 1/2)$): $k_0^{\mathrm{col}}(n, p_n) - k_0^{\mathrm{co}}(n, p_n) \in \{0, 1\}$ for all sufficiently large $n$.

All four theorems are **proved by hand** below. Two independent pure-Python verification scripts (`verify_all.py` and `verify_independent.py`) check every deterministic lemma, algebraic inequality, exact generating-function identity (against both set-partition and all-labelled-graph enumeration), and the phase-transition scaling, with positive and negative controls.

---

## 2. Proof of Theorem 1 (Deterministic Clique-Budget and Gap Reduction)

**Statement.** Let $G = (V, E)$ be a finite simple graph on $n \ge 1$ vertices and let $\omega \ge \max(1, \omega(G))$ be an integer. Let $M_0 \ge 1$ and $D \ge 1$ be integers, and let $t : \{M_0, M_0 + 1, \dots, n\} \to \mathbb{Z}_{\ge 1}$ be a non-decreasing function such that:
- (H1) Every induced subgraph $G[W]$ with $|W| < M_0$ satisfies $\chi(G[W]) \le D$.
- (H2) Every induced subgraph $G[W]$ with $w = |W| \ge M_0$ satisfies $\alpha(G[W]) \ge t(w)$.

Consider any $k$-cocolouring of $G$. Reclassify every singleton colour class as an independent set, so the cocolouring consists of $r \ge 0$ clique classes $C_1, \dots, C_r$ each of size $|C_i| \ge 2$, and $k - r$ independent sets $I_1, \dots, I_{k-r}$. Let $U := \bigcup_{i=1}^{r} C_i$ and $m := |U|$. Define
$$w^* := \max\bigl(\{M_0\} \cup \{w \in [M_0, n] : t(w) \le \omega\}\bigr).$$
Then:
1. If $m < M_0$, then $\chi(G[U]) \le D$; if $m \ge M_0$, then
   $$\chi(G[U]) \le D + 1 + \sum_{w = M_0 + 1}^{m} \frac{1}{t(w)}. \tag{1.1}$$
2. Taking $k = \zeta(G)$, we have
   $$\chi(G) - \zeta(G) \le D + 1 + \sum_{w = M_0 + 1}^{w^*} \left(\frac{1}{t(w)} - \frac{1}{\omega}\right). \tag{1.2}$$
3. In any optimal cocolouring ($k = \zeta(G)$), we have $r \le \chi(G[U])$, and whenever $m > w^*$,
   $$\sum_{w = w^* + 1}^{m} \left(\frac{1}{\omega} - \frac{1}{t(w)}\right) \le D + 1 + \sum_{w = M_0 + 1}^{w^*} \left(\frac{1}{t(w)} - \frac{1}{\omega}\right). \tag{1.3}$$

**Proof.**
*Part 1.* If $m < M_0$, then $\chi(G[U]) \le D$ directly by (H1). Assume $m \ge M_0$. Set $U_0 := U$ ($w_0 := m \ge M_0$). As long as $w_j := |U_j| \ge M_0$, hypothesis (H2) yields an independent set $J_j \subseteq U_j$ with $|J_j| = t(w_j)$ (taking an arbitrary $t(w_j)$-subset of a maximum independent set in $G[U_j]$); set $U_{j+1} := U_j \setminus J_j$, so $w_{j+1} = w_j - t(w_j) < w_j$. Because $t(w_j) \ge 1$, this terminates after $s + 1 \ge 1$ extractions with
$$m = w_0 > w_1 > \dots > w_s \ge M_0 > w_{s+1} = |U_{s+1}|.$$
By (H1), $G[U_{s+1}]$ admits a proper colouring with at most $D$ colours; adding the $s + 1$ independent sets $J_0, \dots, J_s$ gives
$$\chi(G[U]) \le s + 1 + D.$$
For every $j \in \{0, \dots, s - 1\}$, we have $w_{j+1} \ge w_s \ge M_0$, so the integer interval $[w_{j+1} + 1, w_j]$ has length $t(w_j)$ and lies inside $[M_0 + 1, m]$. Since $t$ is non-decreasing on $[M_0, n]$, every $w \in [w_{j+1} + 1, w_j]$ satisfies $t(w) \le t(w_j)$, hence $1/t(w_j) \le 1/t(w)$. Summing over $w$ gives
$$1 = \sum_{w = w_{j+1} + 1}^{w_j} \frac{1}{t(w_j)} \le \sum_{w = w_{j+1} + 1}^{w_j} \frac{1}{t(w)}.$$
Summing over $j = 0, \dots, s - 1$ (with the convention that the empty sum for $s = 0$ is $0$), the intervals $[w_{j+1} + 1, w_j]$ are pairwise disjoint subsets of $[M_0 + 1, m]$, so
$$s \le \sum_{w = w_s + 1}^{m} \frac{1}{t(w)} \le \sum_{w = M_0 + 1}^{m} \frac{1}{t(w)}.$$
Substituting into $\chi(G[U]) \le s + 1 + D$ establishes (1.1).

*Part 2.* Replacing the $r$ clique classes $C_1, \dots, C_r$ by a proper $\chi(G[U])$-colouring of $G[U]$ yields a proper colouring of $G$ using $(k - r) + \chi(G[U])$ independent sets, so
$$\chi(G) - k \le \chi(G[U]) - r.$$
Take $k = \zeta(G)$. Since each clique class $C_i$ has size $|C_i| \le \omega$, we have $m = \sum_{i=1}^{r} |C_i| \le r \omega$, so $r \ge m / \omega$.
- If $m < M_0$, then $\chi(G) - \zeta(G) \le \chi(G[U]) - r \le D < D + 1 + \sum_{w = M_0 + 1}^{w^*} (1/t(w) - 1/\omega)$ because every summand in $[M_0 + 1, w^*]$ is $\ge 0$ (by definition of $w^*$ and monotonicity of $t$, $t(w) \le \omega$ for all $w \in [M_0 + 1, w^*]$).
- If $m \ge M_0$, then by (1.1) and $r \ge m / \omega = M_0 / \omega + \sum_{w = M_0 + 1}^{m} 1/\omega$,
  $$\chi(G) - \zeta(G) \le \chi(G[U]) - r \le D + 1 - \frac{M_0}{\omega} + \sum_{w = M_0 + 1}^{m} \left(\frac{1}{t(w)} - \frac{1}{\omega}\right). \tag{1.4}$$
  For all $w \in [M_0 + 1, w^*]$, we have $t(w) \le \omega$ so $1/t(w) - 1/\omega \ge 0$; for all $w > w^*$, we have $t(w) > \omega$ so $1/t(w) - 1/\omega < 0$. Hence the sum over $[M_0 + 1, m]$ is maximized at $m = w^*$. Dropping $-M_0/\omega \le 0$ yields (1.2).

*Part 3.* If $r > \chi(G[U])$ in a $\zeta(G)$-cocolouring, then replacing $C_1, \dots, C_r$ by $\chi(G[U])$ independent sets gives a proper colouring (hence a cocolouring) with $\zeta(G) - r + \chi(G[U]) < \zeta(G)$ colours, contradicting the minimality of $\zeta(G)$. Thus $\chi(G[U]) - r \ge 0$. When $m > w^* \ge M_0$, splitting the sum in (1.4) at $w^*$ gives
$$0 \le \chi(G[U]) - r \le D + 1 + \sum_{w = M_0 + 1}^{w^*} \left(\frac{1}{t(w)} - \frac{1}{\omega}\right) - \sum_{w = w^* + 1}^{m} \left(\frac{1}{\omega} - \frac{1}{t(w)}\right),$$
which rearranges to (1.3). $\square$

---

## 3. Proof of Theorem 2 (Constant Sub-Half Random Graphs $G(n, p)$, $0 < p < 1/2$)

Fix $p \in (0, 1/2)$ and set $q := 1 - p \in (1/2, 1)$, $K := \log(1/p) > \log 2$, $L := \log(1/q) \in (0, \log 2)$, and $\theta := \theta(p) = L / K \in (0, 1)$. Define the explicit constants
$$C_\omega := \log K + \frac{K}{2} + 2, \qquad C_\alpha := \log\!\left(\frac{4 e^2}{L}\right) + 2 L, \qquad B(p) := \theta \exp\!\left(\theta C_\omega + C_\alpha + \frac{L}{2}\right).$$

### Lemma 2.1 (Upper bound on the clique number $\omega(G)$)
Set $\omega_{\mathrm{ub}}(n) := \left\lfloor \frac{2}{K}\bigl(\log n - \log\log n + C_\omega\bigr) \right\rfloor$. For $G \sim G(n, p)$ and all sufficiently large $n$,
$$\mathbb{P}\bigl(\omega(G) > \omega_{\mathrm{ub}}(n)\bigr) \le e^{-\omega_{\mathrm{ub}}(n) - 1} = o(1).$$

**Proof.** Let $c := \omega_{\mathrm{ub}}(n) + 1 > \frac{2}{K}(\log n - \log\log n + \log K + K/2 + 2)$. Then $\frac{c-1}{2} K > \log n - \log\log n + \log K + 2$. For all sufficiently large $n$, we have $c \ge (\log n)/K$, so $\log c \ge \log\log n - \log K$. Using $\binom{n}{c} \le (e n / c)^c$,
$$\mathbb{P}(\omega(G) \ge c) \le \binom{n}{c} p^{\binom{c}{2}} \le \exp\!\left(c \left[1 + \log n - \log c - \frac{c-1}{2} K\right]\right).$$
The bracket is strictly less than $1 + \log n - (\log\log n - \log K) - (\log n - \log\log n + \log K + 2) = -1$. Hence $\mathbb{P}(\omega(G) \ge c) \le e^{-c} \to 0$. $\square$

### Lemma 2.2 (Uniform induced independence bound via Janson's inequality)
Set $M_0(n) := \lceil (\log n)^7 \rceil$, and for $w \in [M_0(n), n]$ define
$$t(w) := \left\lfloor \frac{2}{L}\bigl(\log w - \log\log w - C_\alpha\bigr) \right\rfloor.$$
For $G \sim G(n, p)$, with high probability as $n \to \infty$, every subset $W \subseteq [n]$ of size $w \in [M_0(n), n]$ satisfies $\alpha(G[W]) \ge t(w)$.

**Proof.** For sufficiently large $n$, $t(w)$ is non-decreasing and satisfies $t(w) \ge \frac{1.9}{L} \log w \ge 3$ and $t(w) \le \frac{2}{L} \log w \le \frac{2}{L} \log n \le w / 2$ for all $w \in [M_0(n), n]$. Fix $w \in [M_0(n), n]$, set $t := t(w)$, and fix a subset $W \subseteq [n]$ of size $w$. Let $X := \sum_{A \in \binom{W}{t}} \mathbf{1}_{A\text{ independent}}$. By Janson's inequality (Janson–Łuczak–Ruciński, Theorem 2.18(ii)),
$$\mathbb{P}(\alpha(G[W]) < t) = \mathbb{P}(X = 0) \le \exp\!\left(-\frac{\mu^2}{\mu + \Delta}\right) \le \exp\!\left(-\min\!\left(\frac{\mu}{2},\, \frac{\mu^2}{2\Delta}\right)\right), \tag{2.1}$$
where $\mu = \mathbb{E}[X] = \binom{w}{t} q^{\binom{t}{2}}$ and
$$\frac{\Delta}{\mu^2} = \sum_{\ell = 2}^{t - 1} g(\ell), \qquad g(\ell) := \frac{\binom{t}{\ell}\binom{w - t}{t - \ell}}{\binom{w}{t}} q^{-\binom{\ell}{2}}.$$

*Lower bound on $\mu$.* Since $\binom{w}{t} \ge (w/t)^t$, $t \le \frac{2}{L}(\log w - \log\log w - C_\alpha)$, and $\log t \le \log\log w + \log(2/L)$, we have
$$\log \mu \ge t \left(\log w - \log t - \frac{t - 1}{2} L\right) \ge t \left(C_\alpha + \frac{L}{2} - \log\frac{2}{L}\right) = t \left(\log(2 e^2) + \frac{5}{2} L\right) > \frac{5}{2} L t.$$
For large $n$, $t \ge \frac{1.9}{L} \log w$, so $\log \mu \ge 4.75 \log w$. Since $w \ge (\log n)^7$, we have $\log(4 w \log n) \le \frac{8}{7} \log w + \log 4 < 4.75 \log w$ for large $n$, so $\mu / 2 \ge 2 w \log n$.

*Upper bound on $\Delta / \mu^2$.* For every $\ell \in \{2, \dots, t - 1\}$,
$$\frac{\binom{w - t}{t - \ell}}{\binom{w}{t}} = \frac{t!}{(t - \ell)!} \cdot \frac{\prod_{j=0}^{t-\ell-1}(w - t - j)}{\prod_{j=0}^{t-1}(w - j)} \le \frac{t^\ell}{\prod_{j=t-\ell}^{t-1}(w - j)} \le \left(\frac{t}{w - t}\right)^\ell.$$
Using $\binom{t}{\ell} \le t^\ell / \ell!$ and $\ell! \ge (\ell / e)^\ell$, we obtain
$$g(\ell) \le \left(\frac{e t^2}{\ell (w - t)} q^{-(\ell - 1)/2}\right)^\ell = \exp(\phi(\ell)), \qquad \phi(\ell) := \ell \log\!\left(\frac{e t^2}{\ell (w - t)}\right) + \frac{\ell(\ell - 1)}{2} L.$$
Set $\ell_0 := \lceil 2 / L \rceil$ (a constant depending only on $p$, with $\ell_0 < t$ for large $n$).
- **Range $2 \le \ell \le \ell_0$:** Since $\ell - 1 \le \ell_0 - 1 \le 2 / L$, we have $q^{-(\ell - 1)/2} = e^{(\ell - 1) L / 2} \le e$. Also $w - t \ge w / 2$ and $\ell \ge 2$, so the base satisfies
  $$\frac{e t^2}{\ell (w - t)} q^{-(\ell - 1)/2} \le \frac{e^2 t^2}{w} \le \frac{4 e^2 (\log n)^2}{L^2 (\log n)^7} = \frac{4 e^2}{L^2 (\log n)^5} < 1$$
  for all large $n$. Since $\ell \ge 2$,
  $$g(\ell) \le \left(\frac{e^2 t^2}{w}\right)^\ell \le \frac{e^4 t^4}{w^2} \le \frac{16 e^4 (\log n)^4}{L^4 w^2}.$$
- **Range $\ell_0 \le \ell \le t - 1$:** Differentiating $\phi$ on $[\ell_0, t - 1]$ yields $\phi''(\ell) = L - 1/\ell \ge L - L/2 = L/2 > 0$, so $\phi$ is strictly convex on $[\ell_0, t - 1]$ and attains its maximum at an endpoint $\ell \in \{\ell_0, t - 1\}$. At $\ell = \ell_0$, the previous bound applies. At $\ell = t - 1$, using $\frac{t - 2}{2} L \le \log w - \log\log w - C_\alpha - L$, $t / (t - 1) \le 2$, $w / (w - t) \le e$ (for large $n$), and $t \le \frac{2}{L} \log w$,
  $$\frac{\phi(t - 1)}{t - 1} = \log\!\left(\frac{e t^2}{(t - 1)(w - t)}\right) + \frac{t - 2}{2} L \le \log\!\left(\frac{2 e^2 t}{w}\right) + \log w - \log\log w - C_\alpha - L$$
  $$\le \log\!\left(\frac{4 e^2}{L}\right) - C_\alpha - L = -3 L.$$
  Hence $\phi(t - 1) \le -3 L (t - 1) \le -5 \log w$ for large $n$ (as $t - 1 \ge \frac{1.8}{L} \log w$), so $g(t - 1) \le w^{-5} < \frac{16 e^4 (\log n)^4}{L^4 w^2}$.

Combining both ranges, for all sufficiently large $n$ and all $w \in [M_0(n), n]$,
$$\frac{\Delta}{\mu^2} = \sum_{\ell = 2}^{t - 1} g(\ell) \le t \cdot \frac{16 e^4 (\log n)^4}{L^4 w^2} \le \frac{32 e^4 (\log n)^5}{L^5 w^2} \le \frac{1}{4 w \log n},$$
where the final inequality holds since $w \ge (\log n)^7$ implies $\frac{(\log n)^6}{w} \le \frac{1}{\log n} \to 0$. Thus $\frac{\mu^2}{2 \Delta} \ge 2 w \log n$, and (2.1) yields $\mathbb{P}(\alpha(G[W]) < t(w)) \le e^{-2 w \log n}$.

*Union bound over all $W$.* Since $\binom{n}{w} \le n^w = e^{w \log n}$,
$$\mathbb{P}\Bigl(\exists W \subseteq [n],\, |W| \ge M_0(n) : \alpha(G[W]) < t(|W|)\Bigr) \le \sum_{w = M_0(n)}^{n} e^{w \log n} e^{-2 w \log n} = \sum_{w = M_0(n)}^{n} n^{-w} \le 2 n^{-M_0(n)} \to 0. \qquad \square$$

### Completion of the Proof of Theorem 2
By Lemmas 2.1 and 2.2, whp $G \sim G(n, p)$ satisfies both $\omega(G) \le \omega_{\mathrm{ub}}(n)$ and $\alpha(G[W]) \ge t(|W|)$ for all $W$ with $|W| \ge M_0(n) = \lceil (\log n)^7 \rceil$. Condition on this event, and apply Theorem 1 with $M_0 = M_0(n)$, $D = M_0(n) - 1$ (trivially $\chi(G[W]) \le |W| \le M_0 - 1$ for $|W| < M_0$), and $\omega = \omega_{\mathrm{ub}}(n)$ (replacing $\omega(G)$ by the larger integer $\omega_{\mathrm{ub}}(n)$ only weakens $r \ge m/\omega$ and enlarges $w^*$, preserving (1.2)–(1.3)).

Define the smooth strictly increasing lower envelope
$$f(w) := \frac{2}{L}\bigl(\log w - \log\log w - C_\alpha\bigr) - 1 \le t(w) \qquad (w \ge M_0(n)),$$
and let $\tilde{w} > M_0(n)$ be the unique real solution of $f(\tilde{w}) = \omega_{\mathrm{ub}}(n)$. For every $w \in [M_0, w^*]$, $f(w) \le t(w) \le \omega_{\mathrm{ub}}(n) = f(\tilde{w})$, so $w^* \le \tilde{w}$.

*Asymptotics of $\tilde{w}$.* From $f(\tilde{w}) = \omega_{\mathrm{ub}}(n) \le \frac{2}{K}(\log n - \log\log n + C_\omega)$, multiplying by $L/2$ gives
$$\log \tilde{w} - \log\log \tilde{w} \le \theta \log n - \theta \log\log n + \theta C_\omega + C_\alpha + \frac{L}{2}. \tag{2.2}$$
Since $\omega_{\mathrm{ub}}(n) = \frac{2}{K}\log n + O(\log\log n)$, we have $\log \tilde{w} = (\theta + o(1)) \log n$ and hence $\log\log \tilde{w} = \log\log n + \log \theta + o(1)$. Substituting into (2.2) gives
$$\log \tilde{w} \le \theta \log n + (1 - \theta)\log\log n + \log \theta + \theta C_\omega + C_\alpha + \frac{L}{2} + o(1),$$
so
$$\tilde{w} \le (1 + o(1))\, B(p)\, n^{\theta} (\log n)^{1 - \theta}. \tag{2.3}$$
Similarly, using $\omega_{\mathrm{ub}}(n) \ge \frac{2}{K}(\log n - \log\log n + C_\omega) - 1$, we have $\tilde{w} \ge (1 - o(1)) e^{-L/2} B(p)\, n^{\theta} (\log n)^{1 - \theta} \gg M_0(n)^2$.

*Part 1 (Gap upper bound).* Since $w \mapsto 1/f(w) - 1/f(\tilde{w})$ is nonnegative and decreasing on $[M_0, \tilde{w}]$, the right Riemann sum is bounded by the integral:
$$\sum_{w = M_0 + 1}^{w^*} \left(\frac{1}{t(w)} - \frac{1}{\omega_{\mathrm{ub}}}\right) \le \sum_{w = M_0 + 1}^{\lfloor \tilde{w} \rfloor} \left(\frac{1}{f(w)} - \frac{1}{f(\tilde{w})}\right) \le \int_{M_0}^{\tilde{w}} \left(\frac{1}{f(w)} - \frac{1}{f(\tilde{w})}\right) dw.$$
Integrating by parts with $u(w) = 1/f(w) - 1/f(\tilde{w})$ and $dv = dw$ (so $u(\tilde{w}) = 0$ and $-M_0 u(M_0) \le 0$):
$$\int_{M_0}^{\tilde{w}} \left(\frac{1}{f(w)} - \frac{1}{f(\tilde{w})}\right) dw \le \int_{M_0}^{\tilde{w}} \frac{w f'(w)}{f(w)^2}\, dw.$$
Since $w f'(w) = \frac{2}{L}(1 - 1/\log w) \le \frac{2}{L}$, split the integral at $w_1 := \tilde{w} / (\log \tilde{w})^2$:
- On $[M_0, w_1]$: for large $n$, $f(w) \ge \frac{1}{L} \log w$, and on $[M_0, \sqrt{\tilde{w}}]$ the integral is at most $\sqrt{\tilde{w}} = o(\tilde{w}/(\log \tilde{w})^2)$, while on $[\sqrt{\tilde{w}}, w_1]$ we have $f(w) \ge \frac{1}{2L}\log \tilde{w}$ so the integral is at most $\frac{2}{L} \cdot w_1 \cdot \frac{4 L^2}{(\log \tilde{w})^2} = \frac{8 L \tilde{w}}{(\log \tilde{w})^4} = o(\tilde{w}/(\log \tilde{w})^2)$.
- On $[w_1, \tilde{w}]$: $\log w \ge \log \tilde{w} - 2\log\log \tilde{w}$, so $f(w) = (1 - o(1)) \frac{2}{L} \log \tilde{w}$, giving
  $$\frac{2}{L} \int_{w_1}^{\tilde{w}} \frac{dw}{f(w)^2} \le (1 + o(1)) \frac{2}{L} \cdot \frac{\tilde{w}}{\frac{4}{L^2}(\log \tilde{w})^2} = (1 + o(1)) \frac{L}{2} \frac{\tilde{w}}{(\log \tilde{w})^2}.$$
Since $D + 1 = M_0 = \lceil (\log n)^7 \rceil = o(\tilde{w} / (\log \tilde{w})^2)$, (1.2), (2.3), and $\log \tilde{w} \sim \theta \log n$ yield
$$\chi(G) - \zeta(G) \le (1 + o(1)) \frac{L B(p)}{2 \theta^2} \frac{n^{\theta}}{(\log n)^{1 + \theta}} = (1 + o(1)) \frac{K^2 B(p)}{2 L} \frac{n^{\theta}}{(\log n)^{1 + \theta}},$$
giving Part 1 with any $C_1(p) > \frac{K^2 B(p)}{2 L}$ (e.g. $C_1(p) := \frac{K^2 B(p)}{L}$).

*Part 2 (Optimal clique-budget bound).* Suppose an optimal cocolouring has $m = |U| \ge (e^2 + 2) \tilde{w}$. Note that $w^* \le \tilde{w}$, and for every $w \in [e^2 \tilde{w}, (e^2 + 2) \tilde{w}]$,
$$t(w) - \omega_{\mathrm{ub}} \ge f(w) - f(\tilde{w}) = \frac{2}{L}\left(\log\frac{w}{\tilde{w}} - \log\frac{\log w}{\log \tilde{w}}\right) \ge \frac{4}{L} - o(1) > \frac{3}{L}$$
for all large $n$. Hence for every $w \in [e^2 \tilde{w}, (e^2 + 2)\tilde{w}]$,
$$\frac{1}{\omega_{\mathrm{ub}}} - \frac{1}{t(w)} = \frac{t(w) - \omega_{\mathrm{ub}}}{\omega_{\mathrm{ub}} \, t(w)} \ge \frac{3 / L}{\omega_{\mathrm{ub}}(\omega_{\mathrm{ub}} + 3/L)} = (1 - o(1)) \frac{3 / L}{\omega_{\mathrm{ub}}^2} = (1 - o(1)) \frac{3 L}{4 (\log \tilde{w})^2},$$
using $\omega_{\mathrm{ub}} = f(\tilde{w}) = (1 + o(1)) \frac{2}{L} \log \tilde{w}$. Summing over the $2 \tilde{w} - O(1)$ integers in $[e^2 \tilde{w}, (e^2 + 2)\tilde{w}]$ gives
$$\sum_{w = w^* + 1}^{m} \left(\frac{1}{\omega_{\mathrm{ub}}} - \frac{1}{t(w)}\right) \ge (1 - o(1)) \frac{3 L}{2} \frac{\tilde{w}}{(\log \tilde{w})^2}.$$
On the other hand, we just proved that the right-hand side of (1.3) is at most $(1 + o(1)) \frac{L}{2} \frac{\tilde{w}}{(\log \tilde{w})^2}$. For all large $n$, $\frac{3 L}{2} > \frac{L}{2}$ contradicts (1.3). Therefore $m = |U| < (e^2 + 2)\tilde{w} \le C_2(p) n^{\theta} (\log n)^{1 - \theta}$ with $C_2(p) := (e^2 + 3) B(p)$.

Finally, setting $U_{\max} := \lfloor C_2(p) n^\theta (\log n)^{1 - \theta} \rfloor \ge |U|$, Theorem 1(3) and (1.1) give that the number $r$ of clique classes of size $\ge 2$ satisfies
$$r \le \chi(G[U]) \le M_0 + \sum_{w = M_0 + 1}^{U_{\max}} \frac{1}{t(w)} \le (1 + o(1)) \frac{L \, U_{\max}}{2 \log U_{\max}} \le (1 + o(1)) \frac{L C_2(p)}{2 \theta} \frac{n^\theta}{(\log n)^\theta} = (1 + o(1)) \frac{K C_2(p)}{2} \frac{n^\theta}{(\log n)^\theta},$$
giving $r \le C_3(p) n^{\theta} / (\log n)^{\theta}$ with $C_3(p) := K C_2(p)$. $\square$

---

## 4. Proof of Theorem 3 (Sparse Random Graphs $G(n, p(n))$)

### Proof of Part (a): $p(n) = n^{-\alpha}$, $\alpha \in (0, 1)$
Set $d := \lfloor 2 / \alpha \rfloor + 1 \ge 3$, so $\eta := \frac{\alpha d}{2} - 1 > 0$. Set $\beta := \eta / d \in (0, \alpha/2)$ and $M := \lfloor n^{\beta} \rfloor$.

1. *Clique number:* $\mathbb{P}(\omega(G) \ge d + 1) \le \binom{n}{d+1} p^{\binom{d+1}{2}} \le \frac{1}{(d+1)!} n^{(d+1)(1 - \alpha d / 2)} = \frac{1}{(d+1)!} n^{-(d+1)\eta} \to 0$, so whp $\omega(G) \le d$.
2. *Local degeneracy on subsets of size $\le M$:* We show that whp every $W \subseteq [n]$ with $1 \le |W| \le M$ satisfies $e(G[W]) < \frac{d}{2} |W|$. For $w \le d$, $\binom{w}{2} < \frac{d}{2} w$ holds deterministically. For $d + 1 \le w \le M$, set $s := \lceil d w / 2 \rceil$. For large $n$, $\frac{e w p}{d} \le \frac{e n^{\beta - \alpha}}{d} < 1$, so using $\binom{n}{w} \le (en/w)^w$, $\binom{\binom{w}{2}}{s} \le (e w^2 / (2s))^s$, and $s \ge d w / 2$,
   $$\mathbb{P}\!\left(\exists W \in \tbinom{[n]}{w} : e(G[W]) \ge s\right) \le \left(\frac{e n}{w}\right)^w \left(\frac{e w p}{d}\right)^{d w / 2} = \left[e \left(\frac{e}{d}\right)^{d/2} n^{1 - \alpha d/2} w^{d/2 - 1}\right]^w.$$
   Since $w \le n^\beta$, the exponent of $n$ inside the bracket is
   $$-\eta + \beta\left(\frac{d}{2} - 1\right) = -\eta + \frac{\eta}{d}\left(\frac{d}{2} - 1\right) = -\frac{\eta}{2} - \frac{\eta}{d} < -\frac{\eta}{2}.$$
   Letting $C_d := e (e/d)^{d/2}$, for large $n$ we have $C_d n^{-\eta/2} < 1/2$, so summing over $d + 1 \le w \le M$ yields probability at most $\sum_{w = d+1}^{M} (C_d n^{-\eta/2})^w \le 2 (C_d n^{-\eta/2})^{d+1} \to 0$.
3. *Deduction:* Condition on both whp events. Every subset $W$ with $|W| \le M$ has $e(G[W]) < \frac{d}{2}|W|$, hence average degree $< d$, hence minimum degree $\le d - 1$; because the same holds for all subgraphs of $G[W]$, $G[W]$ is $(d-1)$-degenerate, so $\chi(G[W]) \le d$. Consequently, every subset $W$ with $|W| \ge M$ contains an $M$-subset $W_0$ with $\chi(G[W_0]) \le d$, and hence an independent set of size at least $\tau := \lceil M / d \rceil$.

   Now let $U$ be the union of all $r$ clique classes of size $\ge 2$ in an optimal cocolouring of $G$. Greedily extract $s \ge 0$ disjoint independent sets of size $\tau$ from $U$ until the remaining subset $U'$ has $|U'| < M$. Then $|U| = s \tau + |U'|$, $\chi(G[U]) \le s + \chi(G[U']) \le s + d$, and $r \ge |U| / \omega(G) \ge s \tau / d$. By optimality (Theorem 1(3)), $r \le \chi(G[U]) \le s + d$, so $s (\tau / d - 1) \le d$. Since $\tau = \lceil \lfloor n^\beta \rfloor / d \rceil \to \infty$ while $d$ is fixed, for all large $n$ we have $\tau / d - 1 > d$, forcing $s = 0$. Hence $|U| < M$, so $\chi(G[U]) \le d$, which implies:
   - $r \le \chi(G[U]) \le d = \lfloor 2/\alpha \rfloor + 1$ and $|U| \le r \omega(G) \le d^2$;
   - If $r = 0$, $\chi(G) - \zeta(G) = 0$; if $r \ge 1$, $\chi(G) - \zeta(G) \le \chi(G[U]) - r \le d - 1 = \lfloor 2/\alpha \rfloor$. $\square$

### Proof of Part (b): $0 < p(n) \le \frac{\log\log n}{10 e^2 \log n}$
We treat three regimes according to the size of $p = p(n)$ (passing to subsequences if $p(n)$ oscillates across regimes):

- **Regime 1 ($0 < p < n^{-3}$):** $\mathbb{P}(e(G) \ge 1) \le \binom{n}{2} p < n^{-1} \to 0$, so whp $G$ is edgeless ($\chi - \zeta = 0$, $r = 0$, $|U| = 0$).
- **Regime 2 ($n^{-3} \le p < n^{-1/9}$):** Both bad events in Part (a) for $\alpha = 1/9$ ($d = 19$)—namely $\omega(G) \ge 20$ and $\exists W$ ($20 \le |W| \le \lfloor n^{\beta} \rfloor$) with $e(G[W]) \ge \lceil 19|W|/2 \rceil$—are increasing in $p$, hence hold with probability $o(1)$ uniformly for all $p < n^{-1/9}$. By Part (a), whp $\chi(G) - \zeta(G) \le 18 \le \lceil 4\log n \rceil$, $r \le 19 \le 6\log n$, and $|U| \le 361 \le 4\log n \le 12(\log n)^2 / \log(1/p)$ (since $\log(1/p) \le 3\log n$).
- **Regime 3 ($n^{-1/9} \le p \le \frac{\log\log n}{10 e^2 \log n}$):** Set $D := \lceil 4 \log n \rceil$ and $M := \lfloor D / (e^2 p) \rfloor < n$ (for large $n$).
  1. *Clique number:* Let $c := \lfloor \frac{2 \log n}{\log(1/p)} \rfloor + 3$. Then $(c - 1)/2 > \frac{\log n}{\log(1/p)} + \frac{1}{2}$, so $p^{(c-1)/2} < n^{-1} \sqrt{p}$. Hence
     $$\mathbb{P}(\omega(G) \ge c) \le \left(\frac{e n}{c} p^{(c-1)/2}\right)^c \le \left(\frac{e \sqrt{p}}{c}\right)^c \to 0,$$
     so whp $\omega(G) \le \frac{2 \log n}{\log(1/p)} + 2$. Because $p \ge n^{-1/9}$ implies $\frac{2\log n}{\log(1/p)} \ge 18$, this gives $\omega(G) \le \frac{10}{9} \cdot \frac{2\log n}{\log(1/p)} = \frac{20}{9}\frac{\log n}{\log(1/p)}$.
  2. *Local degeneracy on subsets of size $\le M$:* For every $w \in [D + 1, M]$ with $s := \lceil D w / 2 \rceil$, we have $\frac{e w p}{D} \le \frac{e M p}{D} \le e^{-1}$, so
     $$\mathbb{P}\!\left(\exists W \in \tbinom{[n]}{w} : e(G[W]) \ge s\right) \le \left(\frac{e n}{w}\right)^w \left(\frac{e w p}{D}\right)^{D w / 2} \le (e n)^w e^{-2 w \log n} = \left(\frac{e}{n}\right)^w.$$
     Summing over $D + 1 \le w \le M$ yields probability at most $2 (e/n)^{D+1} \to 0$.
  3. *Deduction:* Conditioning on both whp events, every subset $W$ of size $\le M$ is $(D-1)$-degenerate ($\chi(G[W]) \le D$), and every subset of size $\ge M$ contains an independent set of size at least $\tau := \lceil M / D \rceil \ge \frac{1}{e^2 p} - 1$. Since $p \le \frac{\log\log n}{10 e^2 \log n}$, we have $\log(1/p) \ge (1 - o(1))\log\log n$ and $\tau \ge \frac{10 \log n}{\log\log n} - 1$, whereas $\omega(G) \le \frac{20}{9}\frac{\log n}{(1 - o(1))\log\log n}$; thus $\tau \ge 4 \omega(G)$ for all large $n$.

     In an optimal cocolouring, extracting $s \ge 0$ disjoint independent sets of size $\tau$ from $U$ until $|U'| < M$ gives $\chi(G[U]) \le s + D$ and $r \ge s \tau / \omega(G) \ge 4 s$. Hence:
     - $\chi(G) - \zeta(G) \le \chi(G[U]) - r \le (s + D) - 4 s \le D = \lceil 4 \log n \rceil$.
     - By optimality $4 s \le r \le s + D$, so $s \le D / 3$, hence $r \le \frac{4}{3} D = (\frac{16}{3} + o(1))\log n \le 6 \log n$ and $|U| \le r \omega(G) \le (\frac{320}{27} + o(1)) \frac{(\log n)^2}{\log(1/p)} \le 12 \frac{(\log n)^2}{\log(1/p)}$ for all large $n$ (as $\frac{320}{27} \approx 11.852 < 12$). $\square$

---

## 5. Proof of Theorem 4 (Generating Function and Sharp First-Moment Phase Transition)

### Proof of Part (a): Exact Generating Function Identity
An unordered $k$-partition $\{V_1, \dots, V_k\}$ of $[n]$ into nonempty sets arises from $k!$ ordered $k$-tuples $(V_1, \dots, V_k)$ of disjoint nonempty subsets covering $[n]$. For fixed block sizes $(u_1, \dots, u_k)$ with $u_i \ge 1$ and $\sum_{i=1}^k u_i = n$, there are $n! / \prod_{i=1}^k u_i!$ such ordered partitions. Because the edge sets $\binom{V_1}{2}, \dots, \binom{V_k}{2}$ are pairwise disjoint, the events that each $V_i$ is independent (resp. homogeneous) are mutually independent in $G(n, p)$.
- For proper colourings, $V_i$ is independent with probability $q^{\binom{u_i}{2}}$.
- For cocolourings, if $u_i = 1$ then $V_i$ is homogeneous with probability $1 = q^{\binom{1}{2}}$; if $u_i \ge 2$, the events "$V_i$ is independent" and "$V_i$ is a clique" are disjoint (since $\binom{u_i}{2} \ge 1$), so $V_i$ is homogeneous with probability $q^{\binom{u_i}{2}} + p^{\binom{u_i}{2}}$.

Summing over all compositions $(u_1, \dots, u_k)$ of $n$ into $k$ positive parts and dividing by $k!$ gives
$$E_{n,k}^{\mathrm{col}}(p) = \frac{n!}{k!} \sum_{\substack{u_1 + \dots + u_k = n \\ u_i \ge 1}} \prod_{i=1}^{k} \frac{q^{\binom{u_i}{2}}}{u_i!} = \frac{n!}{k!} [x^n] F_q(x)^k,$$
$$E_{n,k}^{\mathrm{co}}(p) = \frac{n!}{k!} \sum_{\substack{u_1 + \dots + u_k = n \\ u_i \ge 1}} \prod_{i=1}^{k} \frac{q^{\binom{u_i}{2}} + \mathbf{1}_{u_i \ge 2} p^{\binom{u_i}{2}}}{u_i!} = \frac{n!}{k!} [x^n] \bigl(F_q(x) + G_p(x)\bigr)^k. \qquad \square$$

### Lemma 4.1 (Elementary Saddle-Point Sandwich via Multinomial Rounding)
Let $p \in (0, 1/2]$ (either fixed or $p_n = \frac{1}{2} - \frac{c}{\log n}$ with fixed $c \ge 0$), $q = 1 - p \in [1/2, 1)$, $L = \log(1/q)$. Define
$$\Lambda^{\mathrm{col}}(n, k, p) := \inf_{x > 0} \log\!\left(\frac{n! \, F_q(x)^k}{k! \, x^n}\right), \qquad \Lambda^{\mathrm{co}}(n, k, p) := \inf_{x > 0} \log\!\left(\frac{n! \, (F_q(x) + G_p(x))^k}{k! \, x^n}\right).$$
Uniformly for all integers $k$ with $\frac{n}{4 \log_{1/q} n} \le k \le \frac{n}{\log_{1/q} n}$ and sufficiently large $n$:
$$\Lambda^{\mathrm{col}}(n, k, p) - O\!\bigl((\log n)^{3/2}\bigr) \le \log E_{n,k}^{\mathrm{col}}(p) \le \Lambda^{\mathrm{col}}(n, k, p), \tag{4.1}$$
$$\Lambda^{\mathrm{co}}(n, k, p) - O\!\bigl((\log n)^{3/2}\bigr) \le \log E_{n,k}^{\mathrm{co}}(p) \le \Lambda^{\mathrm{co}}(n, k, p). \tag{4.2}$$

**Proof.**
*Upper bounds.* All power-series coefficients of $F_q(x)^k$ and $(F_q(x) + G_p(x))^k$ are nonnegative, so for every $x > 0$, $[x^n] F_q(x)^k \le F_q(x)^k / x^n$ and $[x^n](F_q(x) + G_p(x))^k \le (F_q(x) + G_p(x))^k / x^n$. Taking $\inf_{x > 0}$ yields both upper bounds.

*Lower bound for $E_{n,k}^{\mathrm{col}}(p)$.* Since $1 < n/k < \infty$ and $\xi \mapsto e^\xi F_q'(e^\xi)/F_q(e^\xi)$ increases strictly from $1$ to $\infty$ (its derivative is the strictly positive variance of the tilted law below), there is a unique minimizer $x > 0$ of $k \log F_q(x) - n \log x$, satisfying $\mathbb{E}[Z] = n/k$ where $Z$ has probability mass function
$$p_u := \frac{q^{\binom{u}{2}} x^u / u!}{F_q(x)} \qquad (u \ge 1).$$
For i.i.d. copies $Z_1, \dots, Z_k$ of $Z$, we have $E_{n,k}^{\mathrm{col}}(p) = \frac{n! F_q(x)^k}{k! x^n} \mathbb{P}(Z_1 + \dots + Z_k = n)$. Let $u_0 \ge 1$ maximize $p_u$. Since $p_{u+1}/p_u = x q^u / (u + 1)$ is strictly decreasing in $u$:
- For every $j \ge 0$, $p_{u_0 + j + 1}/p_{u_0 + j} = \frac{u_0 + 1}{u_0 + j + 1} q^j \cdot \frac{p_{u_0 + 1}}{p_{u_0}} \le q^j$, whence $p_{u_0 + d} \le p_{u_0} q^{d(d-1)/2}$ for all $d \ge 0$.
- For every $j \ge 1$ with $u_0 - j \ge 1$, $p_{u_0 - j}/p_{u_0 - j + 1} \le q^{j-1}$, whence $p_{u_0 - d} \le p_{u_0} q^{d(d-1)/2}$ for all $0 \le d < u_0$.
Summing gives $1 = \sum_{u \ge 1} p_u \le p_{u_0} \bigl(1 + 2\sum_{d \ge 1} e^{-L d(d-1)/2}\bigr) \le p_{u_0} (3 + \sqrt{2\pi / L})$, so $p_{u_0} \ge (3 + \sqrt{2\pi / L})^{-1} = \Omega_p(1)$. Moreover, from $\frac{x q^{u_0}}{u_0 + 1} \le 1 \le \frac{x q^{u_0 - 1}}{u_0}$ we have
$$\frac{p_{u_0 + 1}}{p_{u_0}} \ge \frac{u_0}{u_0 + 1} q \ge \frac{q}{2}, \qquad \frac{p_{u_0 - 1}}{p_{u_0}} \ge \frac{u_0}{u_0 + 1} q \ge \frac{q}{2} \quad (u_0 \ge 2).$$
(Since $n/k = \Theta(\log n)$ and $|\mathbb{E}[Z] - u_0| = O(1)$, we have $u_0 \ge 2$ for large $n$.)

Set $R := \lceil 4 \sqrt{(\log n) / L} \rceil + 2$ and $I := [u_0 - R, u_0 + R] \cap \mathbb{Z}_{\ge 1}$, so $|I| \le 2R + 1$ and $\sum_{u \notin I} (1 + |u - u_0|) p_u \le n^{-4}$ for large $n$. Construct an integer vector $(k_u)_{u \in I}$ as follows:
1. Start with $k_u^{(0)} := \lfloor k p_u \rfloor$ for $u \in I$. Set $\Delta_0 := k - \sum_{u \in I} k_u^{(0)} \in [0, 2R + 2]$ and
   $$E_0 := n - \sum_{u \in I} u k_u^{(0)} - \Delta_0 u_0 = \sum_{u \in I} (u - u_0)(k p_u - \lfloor k p_u \rfloor) + k \sum_{u \notin I} (u - u_0) p_u.$$
   Then $|E_0| \le \sum_{u \in I} |u - u_0| + 1 \le R(R + 1) + 1 \le 2 R^2 = O(\log n)$.
2. Increase $k_{u_0}^{(0)}$ by $\Delta_0$, and then transfer $|E_0|$ units from $u_0$ to $u_1 := u_0 + \operatorname{sgn}(E_0)$ (when $E_0 \ne 0$). Because $k_{u_0}^{(0)} = \lfloor k p_{u_0} \rfloor = \Omega(n / \log n) \gg 2 R^2$, all final entries $k_u$ are nonnegative, with $\sum_{u \in I} k_u = k$ and $\sum_{u \in I} u k_u = n$.

Now apply the multinomial lower bound $\mathbb{P}(Z_1 + \dots + Z_k = n) \ge \frac{k!}{\prod_{u \in I} k_u!} \prod_{u \in I} p_u^{k_u}$. Using $k! \ge (k/e)^k$ and $m! \le e(m+1)(m/e)^m$ (so $\log(m!) \le m \log m - m + \log(e(k+1))$ for all $m \le k$),
$$\log \mathbb{P}(Z_1 + \dots + Z_k = n) \ge -|I| \log(e(k+1)) - \sum_{u \in I} k_u \log\!\left(\frac{k_u}{k p_u}\right).$$
For every $u \notin \{u_0, u_1\}$, $k_u \le k p_u$ so $k_u \log(k_u / (k p_u)) \le 0$. For $u = u_0$, $k_{u_0} \le k p_{u_0} + \Delta_0$, so using $\log(1 + y) \le y$, $k_{u_0} \log(k_{u_0}/(k p_{u_0})) \le (1 + \Delta_0 / (k p_{u_0})) \Delta_0 = O(R)$. For $u = u_1$, $k p_{u_1} \ge \frac{q}{2} k p_{u_0} = \Omega(n/\log n) \gg |E_0|$, so $k_{u_1} \log(k_{u_1}/(k p_{u_1})) \le (1 + |E_0|/(k p_{u_1})) |E_0| = O(R^2) = O(\log n)$. Since $|I| \log(e(k+1)) = O(R \log n) = O((\log n)^{3/2})$, this proves (4.1).

*Lower bound for $E_{n,k}^{\mathrm{co}}(p)$.* Let $x > 0$ be the unique minimizer of $k \log(F_q(x) + G_p(x)) - n \log x$. Set $\pi := G_p(x) / (F_q(x) + G_p(x)) \in (0, 1/2)$ (since $p \le 1/2 \implies G_p(x) < F_q(x)$ strictly for all $x > 0$), and set $r := \lfloor k \pi \rfloor \le k/2$. Then $E_{n,k}^{\mathrm{co}}(p)$ is at least the $r$-clique term:
$$E_{n,k}^{\mathrm{co}}(p) \ge \frac{n!}{(k - r)!\, r!} [x^n] \bigl(F_q(x)^{k-r} G_p(x)^r\bigr) = \frac{n! (F_q(x) + G_p(x))^k}{k! \, x^n} \cdot \binom{k}{r} \pi^r (1 - \pi)^{k-r} \cdot \mathbb{P}(S_{k-r, r} = n),$$
where $S_{k-r, r} = \sum_{i=1}^{k-r} Z_i + \sum_{j=1}^{r} W_j$ with $Z_i \sim F_q(x)$ and $W_j \sim G_p(x)$ independent.
- By Stirling's formula, at $r = \lfloor k \pi \rfloor$, $\binom{k}{r} \pi^r (1 - \pi)^{k-r} \ge \Omega(k^{-1}) = \exp(-O(\log n))$ (and for $r = 0$ when $k \pi < 1$, $(1 - \pi)^k \ge e^{-2}$ for large $n$).
- For $S_{k-r, r}$, note that $\mathbb{E}[S_{k-r, r}] = (k - r)\mathbb{E}[Z] + r \mathbb{E}[W]$ differs from $n = k((1 - \pi)\mathbb{E}[Z] + \pi \mathbb{E}[W])$ by $|\mathbb{E}[W] - \mathbb{E}[Z]| \cdot |r - k\pi| = O(\log n)$. Apply the exact same rounding on $I_W = [w_0 - R, w_0 + R] \cap \mathbb{Z}_{\ge 2}$ to the $r$ variables $W_j$ (putting the $\le 2R + 2$ deficit at $w_0$, which leaves sum error $O(R^2)$), and on $I_Z = [u_0 - R, u_0 + R] \cap \mathbb{Z}_{\ge 1}$ to the $k - r \ge k/2$ variables $Z_i$; then absorb the combined $O(\log n)$ sum discrepancy by shifting $O(\log n)$ units between $u_0$ and $u_0 \pm 1$ inside the $k - r = \Omega(n/\log n)$ independent-set classes. Exactly as above, $\log \mathbb{P}(S_{k-r, r} = n) \ge -O((\log n)^{3/2})$, proving (4.2). $\square$

### Proof of Part (b): Sharp Phase Transition at $c_* = (\log 2)^2 / 8$
Fix $c \ge 0$ and let $p_n = \frac{1}{2} - \frac{c}{\log n}$, $q_n = \frac{1}{2} + \frac{c}{\log n}$, $L_n = \log(1/q_n) = \log 2 - \frac{2c}{\log n} + O((\log n)^{-2})$, and $K_n = \log(1/p_n) = \log 2 + \frac{2c}{\log n} + O((\log n)^{-2})$, so $K_n - L_n = \frac{4c}{\log n} + O((\log n)^{-3})$. (The case of fixed $p \in (0, 1/2)$ follows identically with $K - L > 0$ constant.)

*Step 1: Saddle point $x_{\mathrm{col}}^*$ and sensitivity $\frac{\partial \Lambda^{\mathrm{col}}}{\partial k}$.*
For $k \sim \frac{n}{2 \log_2 n}$, let $s := n / k$ and let $x = x(k)$ solve $x F_{q_n}'(x) / F_{q_n}(x) = s$. Since the distribution $p_u \propto e^{u \log x - L_n u(u-1)/2 - \log(u!)}$ has mode $u_0$ satisfying
$$\log x = L_n u_0 + \log u_0 + O(1), \qquad u_0 = s + O(1),$$
we obtain
$$\log F_{q_n}(x) = u_0 \log x - \frac{L_n u_0(u_0 - 1)}{2} - (u_0 \log u_0 - u_0) + O(\log u_0) = \frac{L_n u_0^2}{2} + O(u_0).$$
By Stirling's formula on $n!/k!$,
$$\Lambda^{\mathrm{col}}(n, k, p_n) = n \log n - n - k \log k + k + k \log F_{q_n}(x) - n \log x + O(\log n)$$
$$= n \left(\log n - \log s - \frac{L_n s}{2} + O(1)\right) = 0 \quad \text{precisely when} \quad s = \frac{2 \log n}{L_n} - \frac{2 \log\log n}{L_n} + O(1).$$
In particular, at $k = k_0^{\mathrm{col}}(n, p_n)$ (and for all $|k - k_0^{\mathrm{col}}| = O(n / (\log n)^3)$),
$$s = \frac{2 \log n}{\log 2} - \frac{2 \log\log n}{\log 2} + O(1), \qquad k = (1 + o(1)) \frac{n \log 2}{2 \log n}, \qquad \log x = 2 \log n - \log\log n + O(1). \tag{4.3}$$
By the envelope theorem (treating $k$ as continuous in $\tilde{\Lambda}(k) := \inf_{\xi \in \mathbb{R}} (\log(n!) - \log \Gamma(k+1) + k \log F_{q_n}(e^\xi) - n \xi)$, where $\partial \tilde{\Lambda}/\partial \xi = 0$ at the minimizer),
$$\frac{\partial \tilde{\Lambda}}{\partial k} = \log F_{q_n}(x(k)) - \psi(k + 1) = \frac{L_n s^2}{2} - \log k + O(\log n) = \frac{2}{\log 2} (\log n)^2 + O(\log n \log\log n). \tag{4.4}$$
(Here $\psi$ is the digamma function, $\psi(k+1) = \log k + O(1/k) = \log n + O(\log\log n)$.)

*Step 2: Exact ratio $G_{p_n}(x) / F_{q_n}(x)$ at $\log x = 2 \log n - \log\log n + O(1)$.*
For every integer $u \ge 2$, the $u$-th term of $G_{p_n}(x)$ equals $\exp\bigl(-(K_n - L_n)\binom{u}{2}\bigr)$ times the $u$-th term of $F_{q_n}(x)$.
- **Case $c = 0$ ($p_n = q_n = 1/2$):** $G_{1/2}(x) = F_{1/2}(x) - x$, and since $x / F_{1/2}(x) = \exp(-\Omega((\log n)^2))$, we have $\log(1 + G_{1/2}(x)/F_{1/2}(x)) = \log 2 - o(1)$ uniformly for all $x$ with $\log x = 2\log n - \log\log n + O(1)$. Thus
  $$\Lambda^{\mathrm{co}}(n, k, 1/2) - \Lambda^{\mathrm{col}}(n, k, 1/2) = k \log 2 + o(1) = \left(\frac{(\log 2)^2}{2} + o(1)\right) \frac{n}{\log n}.$$
  Combining with (4.1)–(4.2) (whose $O((\log n)^{3/2})$ error is $o((\log n)^2)$) and (4.4) ($\frac{\partial \tilde{\Lambda}}{\partial k} \sim \frac{2}{\log 2}(\log n)^2$) gives
  $$k_0^{\mathrm{col}}(n, 1/2) - k_0^{\mathrm{co}}(n, 1/2) = \frac{((\log 2)^2 / 2) \, n / \log n}{(2 / \log 2) (\log n)^2} (1 + o(1)) = \left(\frac{1}{4} + o(1)\right) \frac{n}{(\log_2 n)^3}.$$
- **Case $c > 0$:** Let $u_0 = \frac{2 \log n}{\log 2} - \frac{2 \log\log n}{\log 2} + O(1)$ be the mode of $F_{q_n}(x)$, and let $w_0$ be the mode of $G_{p_n}(x)$. Since $\log x = L_n u_0 + \log u_0 + O(1) = K_n w_0 + \log w_0 + O(1)$, we have
  $$u_0 - w_0 = \frac{K_n - L_n}{L_n} w_0 + O(1) = \frac{4 c / \log n}{\log 2} \cdot \frac{2 \log n}{\log 2} + O(1) = \frac{8 c}{(\log 2)^2} + O(1) = O_c(1).$$
  Therefore the mass of $G_{p_n}(x)$ is concentrated within $O(\sqrt{\log n})$ of $w_0 = u_0 + O_c(1)$, and both sums $F_{q_n}(x)$ and $G_{p_n}(x)$ are within a constant factor $\Theta_c(1)$ of their maximum terms (as established in Lemma 4.1 via Gaussian tails $q^{d(d-1)/2}$ and $p^{d(d-1)/2}$). Comparing the maximum term of $G_{p_n}(x)$ (at $w_0 = u_0 - \Delta_c$ with $\Delta_c = O_c(1)$) to the maximum term of $F_{q_n}(x)$ (at $u_0$),
  $$\log\frac{G_{p_n}(x)}{F_{q_n}(x)} = -(K_n - L_n)\frac{u_0(u_0 - 1)}{2} + O_c(1).$$
  Expanding $\frac{u_0(u_0 - 1)}{2} = \frac{2 (\log n)^2}{(\log 2)^2} - \frac{4 (\log n)(\log\log n)}{(\log 2)^2} + O(\log n)$ and multiplying by $K_n - L_n = \frac{4 c}{\log n} + O((\log n)^{-3})$ yields
  $$\log\frac{G_{p_n}(x)}{F_{q_n}(x)} = -\frac{8 c}{(\log 2)^2} \log n + \frac{16 c}{(\log 2)^2} \log\log n + O_c(1), \tag{4.5}$$
  i.e.,
  $$\frac{G_{p_n}(x)}{F_{q_n}(x)} = \Theta_c\!\left(n^{-\frac{8 c}{(\log 2)^2}} (\log n)^{\frac{16 c}{(\log 2)^2}}\right). \tag{4.6}$$
  Multiplying by $k = \Theta(n / \log n)$ gives the total logarithmic boost
  $$k \cdot \frac{G_{p_n}(x)}{F_{q_n}(x)} = \Theta_c\!\left(n^{1 - \frac{8 c}{(\log 2)^2}} (\log n)^{\frac{16 c}{(\log 2)^2} - 1}\right). \tag{4.7}$$

*Step 3: Consequences on both sides of $c_* = (\log 2)^2 / 8$.*
- **Subcritical side ($0 < c < c_*$):** Let $x_{\mathrm{col}}^*$ and $x_{\mathrm{co}}^*$ be the minimizers of $\Lambda^{\mathrm{col}}$ and $\Lambda^{\mathrm{co}}$ at $k$. Since $G_{p_n}(x)/F_{q_n}(x) = o(1)$ uniformly on $\log x = 2\log n - \log\log n + O(1)$, the mean of the mixture $(F_{q_n} + G_{p_n})$ differs from the mean of $F_{q_n}$ by $O(|w_0 - u_0| G_{p_n}/F_{q_n}) = o(1)$, while the variance of $Z \sim F_{q_n}$ is $\Theta(1)$, so $|\log x_{\mathrm{co}}^* - \log x_{\mathrm{col}}^*| = o(1)$. Hence by the two-sided envelope inequality
  $$k \log\!\left(1 + \frac{G_{p_n}(x_{\mathrm{co}}^*)}{F_{q_n}(x_{\mathrm{co}}^*)}\right) \le \Lambda^{\mathrm{co}}(n, k, p_n) - \Lambda^{\mathrm{col}}(n, k, p_n) \le k \log\!\left(1 + \frac{G_{p_n}(x_{\mathrm{col}}^*)}{F_{q_n}(x_{\mathrm{col}}^*)}\right),$$
  together with (4.6)–(4.7) and $\log(1 + \varepsilon) = (1 + o(1))\varepsilon$, we obtain
  $$\Lambda^{\mathrm{co}}(n, k, p_n) - \Lambda^{\mathrm{col}}(n, k, p_n) = \Theta_c\!\left(n^{1 - \frac{8 c}{(\log 2)^2}} (\log n)^{\frac{16 c}{(\log 2)^2} - 1}\right) \gg (\log n)^2.$$
  Combining with (4.1)–(4.2) and (4.4) ($\frac{\partial \tilde{\Lambda}}{\partial k} = \Theta((\log n)^2)$) yields
  $$k_0^{\mathrm{col}}(n, p_n) - k_0^{\mathrm{co}}(n, p_n) = \Theta_c\!\left(n^{1 - \frac{8 c}{(\log 2)^2}} (\log n)^{\frac{16 c}{(\log 2)^2} - 3}\right) \to \infty.$$

- **Supercritical and critical side ($c \ge c_*$, or any fixed $p \in (0, 1/2)$):** We show $E_{n, k}^{\mathrm{co}}(p_n) < 1$ for **every** integer $1 \le k \le k' := k_0^{\mathrm{col}}(n, p_n) - 2$:
  - *Small $k$ ($1 \le k < \frac{n}{4\log_{1/q_n} n}$):* By convexity of $\binom{u}{2}$, every $k$-partition of $[n]$ satisfies $\sum_{i=1}^k \binom{u_i}{2} \ge k \binom{n/k}{2} = \frac{n}{2}(n/k - 1)$, and each class has homogeneity probability $\le 2 q_n^{\binom{u_i}{2}}$ (as $p_n \le q_n$). Since there are at most $k^n$ ordered $k$-partitions,
    $$E_{n, k}^{\mathrm{co}}(p_n) \le (2k)^n q_n^{\frac{n}{2}(4\log_{1/q_n} n - 1)} \le (2n)^n n^{-2n} q_n^{-n/2} = e^{-n\log n + O(n)} < 1.$$
  - *Intermediate $k$ ($\frac{n}{4\log_{1/q_n} n} \le k \le k'$):* For every $k$ in this range, $s = n/k \ge (1 - o(1)) 2\log_{1/q_n} n$, so (4.4) gives $\frac{\partial \tilde{\Lambda}^{\mathrm{col}}}{\partial k} = \frac{L_n s^2}{2} - \log k + O(\log n) \ge (\frac{2}{L_n} - o(1))(\log n)^2 > 0$. Since $E_{n, k_0^{\mathrm{col}}-1}^{\mathrm{col}} < 1$ implies $\Lambda^{\mathrm{col}}(n, k_0^{\mathrm{col}}-1, p_n) \le O((\log n)^{3/2})$ by (4.1), monotonicity of $\tilde{\Lambda}^{\mathrm{col}}$ yields
    $$\Lambda^{\mathrm{col}}(n, k, p_n) \le \Lambda^{\mathrm{col}}(n, k', p_n) \le -\left(\frac{2}{L_n} - o(1)\right)(\log n)^2.$$
    Moreover, decreasing $k$ increases $s = n/k$ and hence increases the mode $u_0(k) = s + O(1)$ (so $u_0(k) \ge u_0(k') - O(1)$). Evaluating $\Lambda^{\mathrm{co}}(n, k, p_n)$ at the minimizer $x_{\mathrm{col}}^*(k)$ of $\Lambda^{\mathrm{col}}(n, k, p_n)$ gives
    $$\log E_{n, k}^{\mathrm{co}}(p_n) \le \Lambda^{\mathrm{co}}(n, k, p_n) \le \Lambda^{\mathrm{col}}(n, k, p_n) + k \frac{G_{p_n}(x_{\mathrm{col}}^*(k))}{F_{q_n}(x_{\mathrm{col}}^*(k))}.$$
    For $c \ge c_* = (\log 2)^2 / 8$, since $u_0(k) \ge u_0(k') - O(1)$, (4.5)–(4.7) give $k G_{p_n}(x_{\mathrm{col}}^*(k)) / F_{q_n}(x_{\mathrm{col}}^*(k)) = O(\log n) = o((\log n)^2)$. For fixed $p \in (0, 1/2)$ ($K > L$), at $\log x = L u_0 + \log u_0 + O(1) \ge 2\log n - \log\log n + O(1)$ we have $\log F_q(x) = \frac{1}{2L}(\log x)^2 + O((\log x)\log\log x)$ whereas $\log G_p(x) = \frac{1}{2K}(\log x)^2 + O((\log x)\log\log x)$, so $G_p(x)/F_q(x) = \exp\bigl(-(\frac{1}{2L} - \frac{1}{2K} - o(1))(\log x)^2\bigr) = \exp(-\Omega((\log n)^2))$ and $k G_p/F_q = o(1)$.
    Hence $\log E_{n, k}^{\mathrm{co}}(p_n) \le -(\frac{2}{L_n} - o(1))(\log n)^2 < 0$ for every $\frac{n}{4\log_{1/q_n} n} \le k \le k'$.

  Combining both ranges gives $E_{n, k}^{\mathrm{co}}(p_n) < 1$ for all $1 \le k \le k_0^{\mathrm{col}}(n, p_n) - 2$, so $k_0^{\mathrm{co}}(n, p_n) \ge k_0^{\mathrm{col}}(n, p_n) - 1$. Since $E_{n, k}^{\mathrm{co}}(p) \ge E_{n, k}^{\mathrm{col}}(p)$ always implies $k_0^{\mathrm{co}} \le k_0^{\mathrm{col}}$, we conclude $k_0^{\mathrm{col}}(n, p_n) - k_0^{\mathrm{co}}(n, p_n) \in \{0, 1\}$. $\square$

---

## 6. What Is Computational and Limitations

- **Proved by hand (no computer assistance):** Theorems 1, 2, 3, and 4 are proved completely by hand above.
- **Computational verification:** `verify_all.py` and `verify_independent.py` provide two independent pure-Python check suites (exact rational set-partition enumeration for $n \le 7$ and all-labelled-graph enumeration for $n = 2..5$, exact deterministic graph colouring/cocolouring tests of Theorem 1, explicit checks of the Janson convexity and Chernoff exponent inequalities in Theorems 2–3, exact multinomial-rounding DP checks, and golden-section vs bisection checks of the sharp $c_* = (\log 2)^2 / 8$ phase transition in Theorem 4, with positive and negative controls).
- **Honest limitations and open questions:**
  1. **Lower bounds for $0 < p < 1/2$:** Theorem 2 proves $\chi(G(n, p)) - \zeta(G(n, p)) \le C_1(p) n^{\theta(p)} / (\log n)^{1 + \theta(p)}$ whp for fixed $p \in (0, 1/2)$, and Theorem 3 proves $O(1)$ / $O(\log n)$ bounds in sparse regimes. Determining whether $\chi(G(n, p)) - \zeta(G(n, p))$ is actually $O(1)$ or $0$ whp for fixed $p \in (0, 1/2)$ remains open; our first-moment calculation in Theorem 4(b) shows that the first-moment threshold shift already collapses to $\{0, 1\}$ for all $p \le \frac{1}{2} - \frac{(\log 2)^2}{8 \log n}$, suggesting that the true gap for fixed $p < 1/2$ may be bounded (or even $0$ whp).
  2. **Actual vs. first-moment threshold in the critical window:** Theorem 4(b) establishes the sharp phase transition at $p_c(n) = \frac{1}{2} - \frac{(\log 2)^2}{8 \log n}$ for the *first-moment* thresholds $k_0^{\mathrm{col}} - k_0^{\mathrm{co}}$; lifting the lower bound for $0 < c < c_*$ to the actual random variables $\chi(G_n) - \zeta(G_n)$ would require transferring Petkov's second-moment / disjoint-packing machinery to $p_n = \frac{1}{2} - \frac{c}{\log n}$.

## 7. References (Opened and Verified)

- P. Erdős and J. Gimbel, *Some problems and results in cochromatic theory*, Annals of Discrete Mathematics 55 (1993), 261–264 (cited via Heckel `arXiv:2409.17614` and Steiner `arXiv:2408.02400`).
- P. Erdős, J. Gimbel, and H. J. Straight, *Chromatic number versus cochromatic number in graphs with bounded clique number*, European J. Combin. 11 (1990), 235–240 (cited via Steiner `arXiv:2408.02400v2`).
- A. Heckel, *The difference between the chromatic and the cochromatic number of a random graph*, `arXiv:2409.17614v2` (2025).
- S. Petkov, *A Full-Sequence Quantitative Gap Between the Chromatic and Cochromatic Numbers of a Random Graph*, `arXiv:2608.30604v3` (2026).
- R. Steiner, *On the difference between the chromatic and cochromatic number*, `arXiv:2408.02400v2` (2024).
- S. Janson, T. Łuczak, and A. Ruciński, *Random Graphs*, Wiley (2000) (standard reference for Janson's inequality, Theorem 2.18(ii)).
