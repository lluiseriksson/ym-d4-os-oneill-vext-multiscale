# `ym-d4-os-oneill-vext-multiscale`

**Time-Zero OS-RP Index-4 $D_4$ Block-Spin RG, Zero-Cubic $K_4$ BCH & Double-Trace $V_{\mathrm{ext}}$ Anatomy, Universal O'Neill–Faddeev–Popov Gauge-Orbit Bakry–Émery Curvature, and Multiscale Rescaled CS-RG Continuum Convergence**

[![Lean 4.36.0](https://img.shields.io/badge/Lean-4.36.0%20%7C%2015%2F15%20theorems%20%7C%200%20sorry%20%7C%200%20Classical.choice-brightgreen)](lean/YmD4OsOneillVextMultiscale.lean)
[![Zero-Float Exact Q](https://img.shields.io/badge/Zero--Float%20Q-8%2F8%20certs%20%7C%201fc9fb6b76a3bc0e-blue)](scripts/verify_ym_d4_os_oneill_vext_multiscale.py)
[![Pytest](https://img.shields.io/badge/pytest-5%2F5%20passed-success)](tests/test_ym_d4_os_oneill_vext_multiscale.py)

Companion sequel to [`ym-d4-index4-rg-holonomy`](https://github.com/lluiseriksson/ym-d4-index4-rg-holonomy), [`ym-d4-isospectral-vext-rg`](https://github.com/lluiseriksson/ym-d4-isospectral-vext-rg), [`ym-4d-hypercubic-rg-barriers`](https://github.com/lluiseriksson/ym-4d-hypercubic-rg-barriers), and [`ym-multiscale-rg-gap`](https://github.com/lluiseriksson/ym-multiscale-rg-gap).

---

## Core Verified Breakthroughs & Adversarial Falsifications

1. **100% Exact Time-Zero OS Reflection-Positive Index-4 Block-Spin Map $Q^{\mathrm{OS}}$ (`CERT-1`, `CERT-2`, Lean Thms 1–2):**
   - Resolves the on-plane midpoint obstruction of Cycle #1: replacing the 6-path average on spatial coarse links ($w_0 = 0$) by the **4 equatorial paths inside $x_0 = \mathrm{const}$** yields **zero midpoint violations** across all coarse links in $\Lambda_+ = \{x_0 \ge 0\}$ (including on-plane spatial links), exact gauge covariance, and full generic rank $\operatorname{rank}(Q^{\mathrm{OS}}(p)) = 12$ ($\operatorname{rank}(Q^{\mathrm{OS}}(0)) = 7$).
   - Purely integral $p=0$ 38-mode fluctuation spectrum $\{4^4, 8^{23}, 10^3, 12^5, 16^3\}$ ($\operatorname{Tr}(H^{-1}) = \frac{1147}{240} < \frac{245}{48}$) and uniform 4D BZ gaps $\min_{\mathrm{BZ}}\lambda_{\min} = 3.4674 > 0$ (`Q^{OS}`) and $2.8769 > 0$ (`Q_{\mathrm{hyd}}^{\mathrm{OS}}`).
   - Exact $\mathbb{Q}$ 1-step Gaussian Schur-complement RG:
     $$S_{\mathrm{eff}}^{\mathrm{OS},\mathrm{hyd}}(p) = 16(M_E + M_B) + \frac{1}{81}\bigl[(36|\mathbf{p}|^2 - 22p_0^2)M_E + (50|\mathbf{p}|^2 - 8p_0^2)M_B\bigr] + O(|p|^6),$$
     with exact $O(p^2)$ $\mathrm{SO}(4)$ isotropy ($c_s/c_t = 1$), exact $O(p^4)$ $\mathrm{SO}(3)\times\mathbb{Z}_2$ spatial isotropy, and exact on-shell light-cone cancellation $-(36+22)+(50+8) = 0$ (while honestly noting off-shell $O(p^4)$ temporal sign flip $-22/81$).

2. **Zero-Cubic Non-Abelian BCH $K_4$ Cell & Exact Zero-Single-Trace Quartic/Sextic $V_{\mathrm{ext}}(e^Z)$ (`CERT-3`, Lean Thms 3–5):**
   - Every 2-link plaquette $e^{gX}e^{gY}$ has identically zero $O(g^3)$ cubic vertex for both $V_{\mathrm{ext}}$ and $S_W$ on all $\mathrm{SU}(N)$; hence the $K_4$ path tree $T_{\mathrm{path}}$ (`(n_1,n_2,n_3) = (2,2,0)`) makes the **entire index-4 coarse cell cubic-free for every $\mathrm{SU}(N)$**, whereas EVERY spanning tree of $\mathbb{Z}^4$ $B_2$ obeys $n_3 + 2n_4 = 3 + n_1 \ge 3$ ($\ge 2$ cubic-vertex plaquettes unconditionally).
   - Because $\int_0^1 \frac{\kappa_4(t)}{t(1-t)}\,dt = \int_0^1 \frac{\kappa_6(t)}{t(1-t)}\,dt = 0$, the single-trace $\operatorname{Tr}(Z^4)$ and $\operatorname{Tr}(Z^6)$ terms vanish **identically for all $N \ge 2$**:
     $$V_{\mathrm{ext}}(e^Z) = -\frac{1}{2N}\operatorname{Tr}(Z^2) + \mathbf{0}\cdot\operatorname{Tr}(Z^4) - \frac{1}{48N}(\operatorname{Tr} Z^2)^2 + O(Z^6).$$

3. **Wall #3 $V_{\mathrm{ext}}$ Anatomy: Double-Trace $C_V$ Sign-Flip Falsification, $O(N)$ Center-Vortex Amplification, $D_4$ Chessboard RP & Sub-Casimir $k$-Strings (`CERT-4`, `CERT-5`, Lean Thms 6–8):**
   - **Exact $1/\beta$ Specific-Heat Sign-Flip & Fisher-Zero Falsification:** $C_V^{\mathrm{ext}}(\beta) = \frac{N^2-1}{2}[1 + \frac{N(N^2-4N+1)}{12\beta} + O(\beta^{-2})]$ flips sign at $N = 4$ (`-3, -2, +1, +6, +13` for $N=2..6$), creating a growing 1-plaquette $C_V$ overshoot (`+0.43%` $\mathrm{SU}(4)$, `+7.42%` $\mathrm{SU}(5)$, `+20.02%` $\mathrm{SU}(6)$) and shifting leading GWW Fisher zeros rightward (`39.35°` vs `45.65°` at $\mathrm{SU}(5)$). Explicitly documents $V_{\mathrm{ext}} \equiv S_W$ identically on $\mathrm{SU}(2)$ and $\mathrm{SU}(3)$.
   - Exact closed-form center-vortex energy $V_{\mathrm{ext}}(\zeta_N^k I_N) = \frac{2}{N}\sum_{m=1}^{N-1}\frac{1-\cos(2\pi mk/N)}{m} \sim \frac{2\operatorname{Cin}(2\pi)}{N}$ ($O(N)$ larger than Wilson's $\frac{2\pi^2}{N^2}$), unconditional coercivity $V_{\mathrm{ext}}(U) \ge \frac{2}{N-1}S_W(U)$, unconditional $D_4$ hypercube chessboard RP for 't Hooft twists ($L^4$ tiles, 32 triangles/tile strictly on 3D faces, 0 interior/straddling), strict character positivity $c_R^{\mathrm{ext}}(\beta) > 0$, and strict sub-Casimir $k$-string binding across all $\beta > 0$.

4. **Universal O'Neill–Faddeev–Popov Gauge-Orbit Bakry–Émery Curvature & Infinite-Volume 4D Survival (`CERT-6`, Lean Thms 9–10):**
   - On the gauge-orbit quotient $M = P/G$ of any connected graph $\Gamma$ and any $\mathrm{SU}(N)$:
     $$\operatorname{Ric}_{\mathrm{BE}}^{\mathrm{phys}}(X, X) := \operatorname{Ric}_M(X, X) - \operatorname{Hess}_M\!\left(\tfrac{1}{2}\log\det'\Delta_U^{\mathrm{adj}}\right)(X, X) = \operatorname{Ric}_P(X, X) + 2\|A_X\|_{\mathrm{HS}}^2 + \|T_{(\cdot)} X\|_{\mathrm{HS}}^2 \ge \operatorname{Ric}_P(X, X).$$
   - Proves $-\operatorname{Hess}_M(\frac{1}{2}\log\det'\Delta_U^{\mathrm{adj}})$ is genuinely negative in 100% of $K_4$ configs (flat-vacuum exact eigenvalue $-\frac{3}{4}$ from Cycle #1's Diamagnetic Fredholm Positivity), yet O'Neill's $+3\|A_X\|^2$ unconditionally dominates $-1\|A_X\|^2$. Exact flat-vacuum Hadamard formula gives $K_4$ spectra `Ric_BE^phys = [19/8 (x6), 31/8 (x3)]`, single-plaquette $\beta_c(M) = 3\sqrt{3}$ ($7.79\times$ triangle / $10.39\times$ square gain), and survives in the infinite-volume 4D thermodynamic limit (`1.678 Ric_P` on $\mathbb{Z}^4$, `1.196 Ric_P` on $D_4$).

5. **Multiscale Rescaled Combes–Thomas Cayley–Sylvester RG Continuum Convergence ($K_{\mathrm{UV}} \to \infty$) (`CERT-7`, `CERT-8`, Lean Thms 11–15):**
   - Under 1+2-loop asymptotic freedom $\gamma_k \ge c_0(k+k_0)$, quadratic remainders diverge ($\sum k^{-1} = \infty$) and unitary shifts diverge ($\sum g_k \sim \sqrt{K_{\mathrm{UV}}}$, Haag's theorem), whereas cubic off-diagonal ($O(g_k^3)$, $p=3/2$), quartic SW ($O(g_k^4)$, $p=2$), and $\gamma_k$-weighted sextic CS tails ($\gamma_k O(g_k^6)$, $p=2$) converge **absolutely and uniformly** as $K_{\mathrm{UV}} \to \infty$ ($a_0 \to 0$) and $|\Lambda| \to \infty$, guaranteeing gap survival $\prod(1-\mathrm{drift}_k) > \frac{3}{4}$ for $D_4$ MK ($k_0 = 12$).

---

## Epistemic Scope

None of these results solves the 4D continuum Yang–Mills Existence and Mass Gap Millennium Problem: bridging the finite intermediate-coupling window $g_* < g < g_{\mathrm{BE}}$ and proving non-Abelian small-field/large-field stability inside the Combes–Thomas hypotheses across all scales in infinite volume remain open.

---

## Reproducibility

```bash
python -W error scripts/verify_ym_d4_os_oneill_vext_multiscale.py
lean -DwarningAsError=true lean/YmD4OsOneillVextMultiscale.lean
pytest -q tests/test_ym_d4_os_oneill_vext_multiscale.py
tectonic paper/main.tex
```
