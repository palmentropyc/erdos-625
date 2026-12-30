# Erdős Problem #625 — Sub-Half & Sparse $G(n, p)$ Chromatic–Cochromatic Gaps

The printed Erdős–Gimbel question ($G(n, 1/2)$) was solved by Heckel (`arXiv:2409.17614`) and Petkov (`arXiv:2608.30604v3`, proving $\frac{(\log_2 n)^3}{n}(\chi(G_n)-\zeta(G_n)) \to \frac{1}{4}$ a.s., Lean-formalized). This note proves four new all-$n$ hand theorems for the complementary sub-half and sparse regimes $0 < p < 1/2$ and the sharp first-moment phase transition as $p \uparrow 1/2$:

- **Theorem 1:** Deterministic clique-budget and chromatic–cochromatic gap reduction for all finite graphs.
- **Theorem 2:** For fixed $p \in (0, 1/2)$, whp $\chi(G(n, p)) - \zeta(G(n, p)) \le C_1(p) n^{\theta(p)} / (\log n)^{1+\theta(p)}$ with $\theta(p) = \frac{\log(1/(1-p))}{\log(1/p)} < 1$, and every optimal cocolouring has clique-union size $|U| \le C_2(p) n^{\theta(p)} (\log n)^{1-\theta(p)}$.
- **Theorem 3:** For sparse $p = n^{-\alpha}$ ($\alpha \in (0, 1)$), whp $\chi - \zeta \le \lfloor 2/\alpha \rfloor$ with $\le \lfloor 2/\alpha \rfloor + 1$ clique classes; for $0 < p \le \frac{\log\log n}{10 e^2 \log n}$, whp $\chi - \zeta \le \lceil 4\log n \rceil$.
- **Theorem 4:** Exact generating-function identity for $E_{n,k}^{\mathrm{col}}(p), E_{n,k}^{\mathrm{co}}(p)$ and sharp first-moment phase transition along $p_n = \frac{1}{2} - \frac{c}{\log n}$ at $c_* = \frac{(\log 2)^2}{8}$.

## Files and Verification
- `PROOF.md`: Complete self-contained proofs of Theorems 1–4.
- `verify_all.py` and `verify_independent.py`: Independent pure-Python 3 stdlib verification suites with positive and negative controls.
- Run `sh run_all.sh` (completes in `< 5 s`, exits non-zero on any failure).

## Use of AI
This note and its verification scripts were written by Google Gemini in Antigravity at Daniel Seijo's request, verified with two independent Python scripts, and have not been reviewed by a human mathematician.
