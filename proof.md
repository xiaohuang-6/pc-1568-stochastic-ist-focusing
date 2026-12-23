# Rigorous Partial Result for PC-1568 (PC-001568): Stochastic Inverse Scattering & Finite-Time Statistics in Focusing NLS

**Problem:** [`PC-001568`](https://openrsi.foundation/openrsi-physics/#commons/p/PC-001568) — *Time-dependent statistics via stochastic inverse scattering in focusing NLS*
**PDE convention:** $i\partial_t \psi + \partial_x^2 \psi + 2g|\psi|^2\psi = 0$ (focusing: $g = +1$; linear dispersion: $g = 0$; defocusing: $g = -1$)
**Claim:** `partial result` (PC-1568 itself remains **open**; see Section 8)

<!-- CHECK: orig_strict_valid = 1/16 -->
<!-- CHECK: orig_nan_inf = 1428/22 -->
<!-- CHECK: t1_kappa_coeff = 32 -->
<!-- CHECK: t2_j_coeff = 8 -->
<!-- CHECK: t4_task3_rms_true = [4.630321, 4.630322] -->
<!-- CHECK: t4_task3_rms_bad = [3.518050, 3.518051] -->
<!-- CHECK: t4_task3_dk_true = [0.814125, 0.814126] -->
<!-- CHECK: t4_task3_alpha_c = [2.1032, 2.1033] -->
<!-- CHECK: t6_pde3_h4 = 2.532440e-08 -->

---

## 1. Context, Prior Literature, and Challenge #2917

`PC-1568` asks for an ensemble-level theory predicting finite-time ($t > 0$) one-point intensity statistics $P(I,t)$ ($I = |\psi|^2$) and two-point correlations / spectra for random initial data evolving under the 1D focusing nonlinear Schrödinger equation (fNLSE) without simulating and averaging individual realizations.

Verified primary sources opened during this work:
1. T. Congy, G. A. El, G. Roberti, A. Tovbis, S. Randoux, and P. Suret, *Statistics of extreme events in integrable turbulence*, Phys. Rev. Lett. **132**, 207201 (2024), [`arXiv:2307.08884`](https://arxiv.org/abs/2307.08884) (v2, 9 May 2024), [`doi:10.1103/PhysRevLett.132.207201`](https://doi.org/10.1103/PhysRevLett.132.207201). Establishes the soliton-gas equation of state Eq. (3) and exact stationary kurtosis formula Eq. (6) $\kappa_{\mathrm{SG}} = -\operatorname{Im}(\tfrac{2}{3}\overline{\lambda^3} + \tfrac{1}{4}\overline{\lambda^2 s(\lambda)})/\operatorname{Im}(\overline{\lambda})^2$.
2. G. A. El and A. Tovbis, *Spectral theory of soliton and breather gases for the focusing nonlinear Schrödinger equation*, Phys. Rev. E **101**, 052207 (2020), [`arXiv:1910.05732`](https://arxiv.org/abs/1910.05732) (v3, 4 Apr 2020), [`doi:10.1103/PhysRevE.101.052207`](https://doi.org/10.1103/PhysRevE.101.052207). Establishes the soliton-gas nonlinear dispersion relations Eqs. (32)–(33) and equation of state Eqs. (37) and (39).
3. E. Charnay, A. Escoubet, F. Copie, S. Randoux, T. Bonnemain, A. Bastianello, and P. Suret, *Experimental observation of ballistic correlations in integrable turbulence*, Phys. Rev. Lett. **137**, 097202 (2026), [`arXiv:2601.21085`](https://arxiv.org/abs/2601.21085) (v2, 10 Oct 2026), [`doi:10.1103/sz13-9shg`](https://doi.org/10.1103/sz13-9shg). Measures stationary two-time ballistic intensity correlations in a recirculating fiber loop, agreeing with GHD from the measured scattering density of states.
4. T. Congy and G. A. El, *Soliton gas resolution and statistics of random wave fields in semiclassical integrable turbulence*, [`arXiv:2605.06306`](https://arxiv.org/abs/2605.06306) (v2, 26 Oct 2026). Formulates the soliton-gas resolution conjecture and long-time intensity PDF for semiclassical random initial data dominated by solitons.
5. A. Bastianello, A. Tikan, F. Copie, S. Randoux, and P. Suret, *Observation of a generalized Gibbs ensemble in photonics*, Phys. Rev. A **113**, 013514 (2026), [`arXiv:2503.16526`](https://arxiv.org/abs/2503.16526) (v2, 12 Jan 2026), [`doi:10.1103/xz2w-hndp`](https://doi.org/10.1103/xz2w-hndp). (Defocusing-NLS optical-fiber GGE measurement.)
6. T. Congy, G. A. El, and M. A. Hoefer, *An exactly solvable model of wave-mean field interaction in integrable turbulence*, [`arXiv:2508.11602`](https://arxiv.org/abs/2508.11602) (15 Aug 2025).
7. G. A. El, *Soliton gas in integrable dispersive hydrodynamics*, J. Stat. Mech. (2021) 114001, [`arXiv:2104.05812`](https://arxiv.org/abs/2104.05812) (v3, 5 Nov 2022), [`doi:10.1088/1742-5468/ac0f6d`](https://doi.org/10.1088/1742-5468/ac0f6d).
8. P. Suret, S. Randoux, A. Gelash, D. Agafontsev, B. Doyon, and G. El, *Soliton Gas: Theory, Numerics and Experiments*, [`arXiv:2304.06541`](https://arxiv.org/abs/2304.06541) (13 Apr 2023).
9. Upheld challenge [`#2917`](https://github.com/OpenRSI-Foundation/physics-commons/issues/2917) clarifying that under statistical homogeneity the two-point intensity correlator $g_2(r,t)$ corresponds to the intensity power spectrum $S_I(k,t)$, whereas the field power spectrum $S_\psi(k,t)$ requires the two-point field coherence $g_1(r,t)$.

---

## 2. Theorem 1: Field vs. Intensity Separation, Exact Local Conservation Laws, Universal Short-Time Evolution of Radiative Gaussian Ensembles, and Finite-Time BdG MI Spectra

**Statement.** Consider $i\partial_t \psi + \partial_x^2 \psi + 2g|\psi|^2\psi = 0$ ($g \in \mathbb{R}$) on $\mathbb{T}_L$ or $\mathbb{R}$ with smooth statistically homogeneous initial data.

1. **Field-vs-intensity separation (`#2917`).** For any integer $k$ (on $\mathbb{T}_{2\pi}$), amplitude $A$, and uniform random phase $\phi \sim \mathrm{Unif}[0,2\pi)$, $\psi_k(x,t) = A\exp(i[kx + (2|A|^2 - k^2)t + \phi])$ solves the focusing NLS ($g=1$) identically, has identical time-independent intensity correlator $g_2(r,t) = |A|^4$ and intensity spectrum $S_I(q,t) = |A|^4\delta_{q,0}$ for all $k$, yet distinct field coherence $g_1(r,t) = |A|^2 e^{ikr}$ and field spectrum $S_\psi(q,t) = |A|^2\delta_{q,k}$.

2. **Exact local conservation laws.** Defining $I = |\psi|^2$, $p_2 = \operatorname{Im}(\psi^*\psi_x)$, and $p_3 = g|\psi|^4 - |\psi_x|^2$, every smooth solution satisfies
   $$\partial_t p_1 + \partial_x q_1 = 0, \qquad p_1 = I, \quad q_1 = 2p_2 = i(\psi\psi_x^* - \psi^*\psi_x),$$
   $$\partial_t p_2 + \partial_x q_2 = 0, \qquad q_2 = 2|\psi_x|^2 - g I^2 - \tfrac{1}{2}\partial_x^2 I,$$
   $$\partial_t p_3 + \partial_x q_3 = 0, \qquad q_3 = 2\operatorname{Re}(\psi_x^*\psi_t).$$
   In particular, $I_t = -2\partial_x p_2$ is strictly independent of $g$, and $I_{tt} = 2\partial_x^2 q_2 = 4\partial_x^2|\psi_x|^2 - 2g\partial_x^2(I^2) - \partial_x^4 I$.

3. **Exact universal short-time laws for any circularly complex Gaussian field.** Suppose $\psi(x,0)$ is any statistically homogeneous circularly complex Gaussian field (arbitrary bandwidth, arbitrary spectral shape, arbitrary radiative fraction; no slowly varying assumption) with $g_1(r,0) = \mathbb{E}[\psi^*(0)\psi(r)]$, field spectrum $S_\psi(k)$, moments $M_m = \int k^m S_\psi(k)\,dk$ (or $\sum_k k^m S_k$ on $\mathbb{T}_L$), $P_0 = M_0 > 0$, and spectral variance $\operatorname{Var}_{S_\psi}(k) = M_2/M_0 - (M_1/M_0)^2$. In the linear limit $g=0$, independent phase rotation preserves the joint Gaussian law, so $g_1, S_\psi, g_2, S_I, P(I,t)$, and $\kappa(t)\equiv 2$ are strictly invariant for all $t$. For general $g \in \mathbb{R}$:
   $$\partial_t g_1(r,0) = 0, \qquad \partial_t g_2(r,0) = 0, \qquad \kappa'(0) = 0,$$
   $$\partial_t^2 g_1(r,0) = 16 g^2 \bigl(|g_1(r,0)|^2 - P_0^2\bigr)\,g_1(r,0), \qquad \partial_t^2 S_\psi(k,0) = 16 g^2 \bigl((S_\psi * S_\psi * \widetilde{S_\psi})_k - P_0^2 S_\psi(k)\bigr),$$
   $$\partial_t^2 g_2(r,0) = -16 g P_0\,\partial_r^2\bigl(|g_1(r,0)|^2\bigr), \qquad \partial_t^2 S_I(k,0) = 16 g P_0 k^2\,(S_\psi \star S_\psi)(k),$$
   $$\kappa(t) = 2 + 16 g P_0 \operatorname{Var}_{S_\psi}(k)\,t^2 + O(t^4),$$
   where $\widetilde{S_\psi}(k) = S_\psi(-k)$ and $(S_\psi \star S_\psi)(k) = \sum_q S_\psi(q) S_\psi(q+k)$ (or integral on $\mathbb{R}$).

4. **Exact finite-time Bogoliubov–de Gennes (linearized MI) spectra.** For $\psi(x,t) = A e^{2i A^2 t}\bigl[1 + \sum_{k\ne 0}(u_k(t)e^{ikx} + v_k^*(t)e^{-ikx})\bigr]$ ($A>0$, $g=1$) initialized with independent circular Gaussian sidebands $u_k(0) = a_k(0)/A$, $v_k(0) = a_{-k}^*(0)/A$ satisfying $\mathbb{E}[|a_k(0)|^2] = \varepsilon_k = \varepsilon_{-k}$, let $\sigma_k^2 = k^2(4A^2 - k^2)$ and define $g_k(t) = \sinh(\sigma_k t)/\sigma_k$ ($\sigma_k^2 > 0$), $t$ ($\sigma_k^2 = 0$), or $\sin(|\sigma_k|t)/|\sigma_k|$ ($\sigma_k^2 < 0$). Then for all finite $t$ within the linearized regime,
   $$S_\psi(k,t) = \varepsilon_k\bigl(1 + 8A^4 g_k(t)^2\bigr), \qquad S_I(k,t) = 2A^2 \varepsilon_k\bigl(1 + 4A^2 k^2 g_k(t)^2\bigr) \quad (k\ne 0).$$
   Thus $S_I(k,t)/(2A^2\varepsilon_k) - S_\psi(k,t)/\varepsilon_k = 4A^2(k^2 - 2A^2)g_k(t)^2$: the intensity spectrum lags the field spectrum for $|k|<\sqrt{2}A$, coincides in relative amplification only at the peak-gain wavenumber $|k|=\sqrt{2}A$, and exceeds it for $|k|>\sqrt{2}A$.

**Proof.** Parts (1)–(2) are verified symbolically by direct substitution in `verify.py` (all residuals identically `0`).

For part (3), write $\psi_t = i\psi_{xx} + 2ig|\psi|^2\psi$. By phase invariance and the $g=0$ invariance of circular Gaussian laws, all $O(g^0)$ contributions to $\partial_t g_1, \partial_t g_2, \partial_t^2 g_1, \partial_t^2 g_2$ vanish identically; $\partial_t g_1(r,0) = 2ig\mathbb{E}[\psi^*(0)|\psi(r)|^2\psi(r)] - 2ig\mathbb{E}[|\psi(0)|^2\psi^*(0)\psi(r)] = 4ig P_0 g_1 - 4ig P_0 g_1 = 0$, and $\partial_t g_2(r,0) = -2\partial_r\mathbb{E}[I(0)p_2(r)] + 2\partial_r\mathbb{E}[p_2(0)I(r)] = 0$ by oddness/conjugation.

*Field coherence $\partial_t^2 g_1(r,0)$:* Expanding $\psi_{tt} = \psi_{tt}^{(0)} + \psi_{tt}^{(1)} + \psi_{tt}^{(2)}$ in powers of $g$:
- At $O(g^1)$, $\psi_{tt}^{(1)} = -2g(\psi^2\psi^*)_{xx} - 4g|\psi|^2\psi_{xx} + 2g\psi^2\psi^*_{xx}$. Writing $g_r = g_1(r,0)$, $g_r'' = \partial_r^2 g_r$, Wick's theorem gives $\mathbb{E}[\psi^*(0)(\psi^2\psi^*)_{xx}(r)] = 2P_0 g_r''$, $\mathbb{E}[\psi^*(0)|\psi(r)|^2\psi_{xx}(r)] = P_0 g_r'' - M_2 g_r$, and $\mathbb{E}[\psi^*(0)\psi(r)^2\psi^*_{xx}(r)] = -2M_2 g_r$, so $\mathbb{E}[\psi^*(0)\psi_{tt}^{(1)}(r)] = -8gP_0 g_r''$. By homogeneity $\mathbb{E}[\psi_{tt}^{(1)*}(0)\psi(r)] = -8gP_0 g_r''$, while $2\mathbb{E}[\psi_t^{(0)*}(0)\psi_t^{(1)}(r)] = 2\mathbb{E}[\psi_t^{(1)*}(0)\psi_t^{(0)}(r)] = +8gP_0 g_r''$. The sum is $-8 - 8 + 8 + 8 = 0$.
- At $O(g^2)$, $\psi_{tt}^{(2)} = -4g^2|\psi|^4\psi$, so $\mathbb{E}[\psi^*(0)\psi_{tt}^{(2)}(r)] = \mathbb{E}[\psi_{tt}^{(2)*}(0)\psi(r)] = -24g^2 P_0^2 g_r$ (since $3! = 6$). For the cross term, Wick pairing $\psi^*(0)^2\psi^*(r)$ with $\psi(0)\psi(r)^2$ yields $2|g_r|^2 g_r + 4P_0^2 g_r$, so $2\mathbb{E}[|\psi_t^{(1)}|^2\text{ lag }r] = 8g^2(2|g_r|^2 g_r + 4P_0^2 g_r) = 16g^2|g_r|^2 g_r + 32g^2 P_0^2 g_r$. Summing gives $16g^2(|g_r|^2 - P_0^2)g_r$. Fourier transforming yields $\partial_t^2 S_\psi(k,0)$.

*Intensity correlation $\partial_t^2 g_2(r,0)$ and kurtosis $\kappa(t)$:* Using $I_{tt} = 2\partial_x^2 q_2$, homogeneity, and $O(g^0)$ invariance,
$$\partial_t^2 g_2(r,0) = \mathbb{E}[I(0)I_{tt}(r) + I_{tt}(0)I(r) + 2I_t(0)I_t(r)] = -4g\,\partial_r^2\mathbb{E}[I(0)I(r)^2].$$
Wick pairing $\psi(0)\psi(r)^2$ with $\psi^*(0)\psi^*(r)^2$ yields $\mathbb{E}[I(0)I(r)^2] = 2P_0^3 + 4P_0|g_1(r,0)|^2$. Differentiating twice annihilates $2P_0^3$ and gives $\partial_t^2 g_2(r,0) = -16gP_0\partial_r^2(|g_1(r,0)|^2)$. Fourier transforming yields $\partial_t^2 S_I(k,0) = 16gP_0 k^2 (S_\psi \star S_\psi)(k)$. Setting $r=0$ and using $\partial_r^2(|g_1|^2)|_{r=0} = -2(M_0 M_2 - M_1^2)$ yields $\kappa''(0) = 32g(M_2 - M_1^2/M_0) = 32gP_0\operatorname{Var}_{S_\psi}(k)$ (independently verified by exact 3-mode Fourier Wick contraction in `verify.py`). Note the crisp physical contrast: $S_I(k,t)$ and $\kappa(t)$ evolve at $O(g t^2)$ (flipping sign between focusing $g>0$ and defocusing $g<0$), whereas $S_\psi(k,t)$ evolves strictly at $O(g^2 t^2)$. Because $|g_1(r,0)| \le P_0$ by Cauchy–Schwarz, $\partial_t^2 g_1(r,0) \le 0$ for every symmetric spectrum with positive $g_1$ (universal initial decoherence).

For part (4), linearizing gives $\frac{d}{dt}(u_k, v_k)^T = M_k (u_k, v_k)^T$ with $M_k = \begin{pmatrix} -i(k^2-2A^2) & 2iA^2 \\ -2iA^2 & i(k^2-2A^2)\end{pmatrix}$, which satisfies $M_k^2 = \sigma_k^2 I_2$, hence $e^{M_k t} = c_k(t) I_2 + g_k(t) M_k$ ($c_k^2 - \sigma_k^2 g_k^2 = 1$). Evaluating $|E_{00}|^2 + |E_{01}|^2$ and $|E_{00}+E_{10}|^2 + |E_{01}+E_{11}|^2$ gives both spectra directly; `verify.py` certifies $e^{M_k t}$ to `< 1e-60` in 80-dps `arb`/`acb` at $A=1$, $t=0.7$, $k \in \{0.5, 1, \sqrt{2}, 2, 3\}$. $\blacksquare$

---

## 3. Theorem 2: Exact Phase-Independent $N$-Soliton Time-Integrated Quartic Intensity Excess

**Statement.** For any exact $N$-soliton solution $\psi_N(x,t)$ of focusing NLS ($g=1$) with discrete spectral eigenvalues $\lambda_j = \xi_j + i\eta_j \in \mathbb{C}^+$ ($\eta_j > 0$, pairwise distinct $\xi_j$) and *arbitrary* initial centers $x_{0j} \in \mathbb{R}$ and phases $\theta_{0j} \in [0,2\pi)$, let $\psi_j(x,t) = 2\eta_j\operatorname{sech}(2\eta_j(x - x_{0j} + 4\xi_j t))e^{-2i\xi_j(x-x_{0j}) + 4i(\eta_j^2-\xi_j^2)t + i\theta_{0j}}$ be the isolated $j$-th soliton. Then the total space-time quartic intensity excess is strictly positive, phase-independent, and exactly pairwise additive:
$$\mathcal{J}_N := \int_{-\infty}^{\infty}\!\!\int_{-\infty}^{\infty}\!\Bigl(|\psi_N(x,t)|^4 - \sum_{j=1}^N |\psi_j(x,t)|^4\Bigr)\,dx\,dt = 8\sum_{1\le j < k \le N} |\xi_j - \xi_k|\,\ln\!\left|\frac{\lambda_j - \bar\lambda_k}{\lambda_j - \lambda_k}\right| > 0.$$

**Proof.** From Theorem 1(2) with $g=1$, $p_3 = |\psi|^4 - |\psi_x|^2$ and $q_2 = 2|\psi_x|^2 - |\psi|^4 - \tfrac{1}{2}\partial_x^2 I$, so
$$2p_3 + q_2 = |\psi|^4 - \tfrac{1}{2}\partial_x^2 I.$$
Integrating over $x \in \mathbb{R}$ kills $\partial_x^2 I$ by rapid decay, and integrating $x(\partial_t p_2 + \partial_x q_2) = 0$ by parts gives $\int_{\mathbb{R}} q_2\,dx = \frac{d}{dt}\int_{\mathbb{R}} x\,p_2\,dx$. By the exact Zakharov–Shabat trace identity, $P_3[\psi_N] = \sum_{j=1}^N P_3[\psi_j]$ holds identically for all $t$. Subtracting the $N$ isolated solitons and integrating over $t \in (-\infty, \infty)$ yields
$$\mathcal{J}_N = \left[\int_{\mathbb{R}} x\Bigl(p_2[\psi_N] - \sum_{j=1}^N p_2[\psi_j]\Bigr)\,dx\right]_{t=-\infty}^{t=+\infty} = \sum_{j=1}^N \Delta x_j\,P_{2,j},$$
where $P_{2,j} = \int_{\mathbb{R}} \operatorname{Im}(\psi_j^*\psi_{j,x})\,dx = -2\xi_j \cdot 4\eta_j = -8\xi_j\eta_j$ and $\Delta x_j = x_j(+\infty) - x_j(-\infty)$ is the total asymptotic spatial shift of soliton $j$. Because $N$-soliton scattering is strictly pairwise additive, for any pair $(j,k)$ with $v_j = -4\xi_j > v_k = -4\xi_k$ ($\xi_j < \xi_k$), the faster soliton shifts forward by $\Delta x_j^{(k)} = +\eta_j^{-1}K(\lambda_j,\lambda_k)$ and the slower shifts backward by $\Delta x_k^{(j)} = -\eta_k^{-1}K(\lambda_j,\lambda_k)$, where $K(\lambda,\mu) = \ln|(\lambda-\bar\mu)/(\lambda-\mu)| > 0$. Substituting gives
$$(-8\xi_j\eta_j)\bigl(+\eta_j^{-1}K_{jk}\bigr) + (-8\xi_k\eta_k)\bigl(-\eta_k^{-1}K_{jk}\bigr) = 8(\xi_k - \xi_j)K_{jk} = 8|\xi_j - \xi_k|K_{jk} > 0,$$
independent of all $x_{0j}$ and $\theta_{0j}$. $\blacksquare$

**Numerical confirmation (`verify.py`).** Exact Darboux integration verifies the shift signs ($\Delta x_1 = +0.5600$ vs $+0.56067$, $\Delta x_2 = -0.9400$ vs $-0.93445$ for $\lambda_1 = -0.5+i, \lambda_2 = 0.5+0.6i$, grid spacing $0.01$) and confirms $\mathcal{J}_N$ across five cases:

| Case | $\mathcal{J}_N^{\mathrm{num}}$ | $\mathcal{J}_N^{\mathrm{exact}}$ | Relative error |
| --- | ---: | ---: | ---: |
| 2-soliton asym ($\theta=0$) | `4.485379` | `4.485362` | `3.84e-6` |
| 2-soliton asym ($\theta=1.23$) | `4.485363` | `4.485362` | `2.47e-7` |
| 2-soliton asym ($\theta=\pi$) | `4.485362` | `4.485362` | `3.48e-12` |
| 2-soliton co-propagating | `3.715239` | `3.715239` | `3.60e-9` |
| 3-soliton generic | `13.619924` | `13.619930` | `4.56e-7` |

**Rarefied-gas bridge.** In a spatially homogeneous dilute gas of density $u(\lambda)$, pairs $(\lambda,\mu)$ collide at rate $\tfrac{1}{2} u(\lambda)u(\mu)|s_0(\lambda)-s_0(\mu)| = 2 u(\lambda)u(\mu)|\xi-\xi'|$ per unit space-time. Multiplying by $\mathcal{J}(\lambda,\mu) = 8|\xi-\xi'|K(\lambda,\mu)$ yields $\Delta\langle|\psi|^4\rangle_{\mathrm{int}} = 16\iint (\xi-\xi')^2 K(\lambda,\mu) u(\lambda)u(\mu)\,|d\lambda||d\mu| + O(u^3)$. Dividing by $\langle|\psi|^2\rangle^2 = 16\overline{\eta}^2$ yields $\Delta\kappa_{\mathrm{int}} = \overline{\eta}^{-2}\iint (\xi-\xi')^2 K(\lambda,\mu)u(\lambda)u(\mu)\,|d\lambda||d\mu| + O(u^3)$, which remains strictly positive and $O(u^0)$ even as the total density $u \to 0^+$.

---

## 4. Theorem 3: Green's-Function Positive-Definiteness, Global Well-Posedness, and All-Orders Kurtosis Positivity of the El–Tovbis Soliton-Gas EOS

**Statement.** For the focusing-NLS soliton gas with density of states $u(\lambda) \ge 0$ on $\Gamma^+ \subset \mathbb{C}^+$ ($\lambda = \xi + i\eta$, $\eta > 0$), the El–Tovbis (2020) Eqs. (32), (33), (37), (39) read
$$\sigma(\lambda)u(\lambda) + \int_{\Gamma^+} K(\lambda,\mu)u(\mu)\,|d\mu| = \eta, \qquad s(\lambda) = s_0(\lambda) + \frac{1}{\eta}\int_{\Gamma^+} K(\lambda,\mu)u(\mu)\bigl[s(\lambda)-s(\mu)\bigr]\,|d\mu|,$$
with $s_0(\lambda) = -4\xi$ and $K(\lambda,\mu) = \ln|(\mu-\bar\lambda)/(\mu-\lambda)| = \tfrac{1}{2}\ln\frac{(\xi-\xi')^2+(\eta+\eta')^2}{(\xi-\xi')^2+(\eta-\eta')^2}$. Then:

1. **Strict positive-definiteness.** For all $\lambda,\mu \in \mathbb{C}^+$,
   $$K(\lambda,\mu) = \int_0^\infty \frac{\cos(p(\xi-\xi'))}{p}\bigl(e^{-p|\eta-\eta'|} - e^{-p(\eta+\eta')}\bigr)\,dp = \frac{2}{\pi}\int_{-\infty}^\infty\!\int_0^\infty \frac{e^{ip(\xi-\xi')}\sin(q\eta)\sin(q\eta')}{p^2+q^2}\,dq\,dp.$$
   Hence the integral operator $(\mathcal{K}f)(\lambda) = \int_{\Gamma^+} K(\lambda,\mu)f(\mu)\,|d\mu|$ is strictly self-adjoint positive definite on $L^2(\Gamma^+)$.

2. **Global uniqueness and well-posedness.** Eliminating $\sigma u$ gives the symmetric equation $\mathcal{L}s = \eta s_0$, where $\mathcal{L} = D_{\sigma u} + \mathcal{K}_u = D_\eta - \mathcal{R}_u$, with $(\mathcal{K}_u f)(\lambda) = \int K(\lambda,\mu)u(\mu)f(\mu)\,|d\mu|$ and graph Laplacian $(\mathcal{R}_u f)(\lambda) = \int K(\lambda,\mu)u(\mu)[f(\lambda)-f(\mu)]\,|d\mu| \succeq 0$. For *every* sub-condensate DOS ($\sigma(\lambda) > 0$ a.e. on $\operatorname{supp}(u)$), $\mathcal{L} = D_{\sigma u} + \mathcal{K}_u \succ 0$ is strictly positive definite and unconditionally invertible up to the condensate boundary $\sigma \to 0^+$.

3. **Universal acceleration and all-orders kurtosis positivity.** By Congy et al. (2024) Eq. (6),
   $$\kappa_{\mathrm{SG}} = -\frac{\operatorname{Im}\bigl(\tfrac{2}{3}\overline{\lambda^3} + \tfrac{1}{4}\overline{\lambda^2 s(\lambda)}\bigr)}{\overline{\eta}^2} = \frac{2}{3}\frac{\overline{\eta^3}}{\overline{\eta}^2} + \frac{1}{8\overline{\eta}^2}\langle \eta s_0,\,(\mathcal{L}^{-1} - D_\eta^{-1})(\eta s_0)\rangle_u.$$
   Since $0 \prec \mathcal{L} = D_\eta - \mathcal{R}_u \preceq D_\eta$, operator inversion reverses the Loewner order to $\mathcal{L}^{-1} \succeq D_\eta^{-1}$. Therefore, whenever $\xi$ is not a.e. constant on $\operatorname{supp}(u)$,
   $$\langle \eta s_0, s \rangle_u > \langle \eta s_0, s_0 \rangle_u \quad\text{and}\quad \Delta\kappa_{\mathrm{int}} := \kappa_{\mathrm{SG}} - \frac{2}{3}\frac{\overline{\eta^3}}{\overline{\eta}^2} > 0$$
   to *all* orders in density throughout the sub-condensate regime, reducing as $u \to 0^+$ to Theorem 2's exact pairwise formula.

4. **Sign reversal of the wrong-sign EOS in `solve.cpp`.** Replacing $s(\lambda) - s(\mu)$ by $s(\mu) - s(\lambda)$ replaces $\mathcal{L}$ by $\mathcal{L}_{\mathrm{bad}} = D_\eta + \mathcal{R}_u \succeq D_\eta$, reversing the Loewner order to $\mathcal{L}_{\mathrm{bad}}^{-1} \preceq D_\eta^{-1}$. Thus `solve.cpp`'s equation is well-posed yet systematically *wrong*: it produces universal deceleration and a strictly *negative* kurtosis shift $\Delta\kappa_{\mathrm{bad}} < 0$.

5. **Primary-literature erratum note.** In the arXiv HTML of `arXiv:2307.08884` v2 Eq. (3), the kernel prints $\ln|(\lambda^*-\lambda')/(\lambda^*+\lambda')|/\operatorname{Im}(\lambda)$ instead of El & Tovbis (2020) Eq. (39)'s $\ln|(\mu-\bar\lambda)/(\mu-\lambda)|/\operatorname{Im}(\lambda)$. At $\lambda = 1+i, \lambda' = 2+i$, the printed HTML expression evaluates to $\ln(\sqrt{5}/3) \approx -0.293893 < 0$, violating both positivity and Galilean shift invariance $\xi \mapsto \xi + c$.

**Proof.** Part (1) follows from the Frullani/cosine integral $\int_0^\infty p^{-1}\cos(p\Delta\xi)(e^{-pa}-e^{-pb})\,dp = \tfrac{1}{2}\ln\frac{\Delta\xi^2+b^2}{\Delta\xi^2+a^2}$ ($a,b>0$) and $\int_0^\infty \frac{\sin(q\eta)\sin(q\eta')}{p^2+q^2}\,dq = \frac{\pi}{4p}(e^{-p|\eta-\eta'|}-e^{-p(\eta+\eta')})$. Taking $\langle f, \mathcal{K} f \rangle$ yields $\frac{2}{\pi}\int_{\mathbb{R}}\int_0^\infty \frac{|\hat{f}(p,q)|^2}{p^2+q^2}\,dq\,dp > 0$ for nonzero $f$. Parts (2)–(4) follow immediately from $s = \mathcal{L}^{-1}(\eta s_0)$, $s_0 = D_\eta^{-1}(\eta s_0)$, symmetry of $K > 0$ (giving $\langle f, \mathcal{R}_u f \rangle_u = \tfrac{1}{2}\iint K(\lambda,\mu)u(\lambda)u(\mu)[f(\lambda)-f(\mu)]^2|d\lambda||d\mu| \ge 0$), and the Loewner antitonicity of matrix/operator inversion on strictly positive operators. Every identity (Frullani integral to `<= 1.80e-12`, Cholesky SPD certificates, rarefied-limit match to `8.23e-7`, and HTML typo evaluation `-0.293893`) is verified in `verify.py`. $\blacksquare$

---

## 5. Theorem 4: Certified Corrected El–Tovbis Solutions on All 16 `PC-1568` Regimes

On each of the 16 `PC-1568` spectral densities $\rho(\xi,\eta)$ defined in `solve.cpp`, we solve both the corrected El–Tovbis EOS ($\mathcal{L}s = \eta s_0$, $\sigma u = \eta - \mathcal{K}u$) and `solve.cpp`'s wrong-sign EOS ($\mathcal{L}_{\mathrm{bad}} s_{\mathrm{bad}} = -\eta s_0$) using 80-digit `python-flint` `arb` ball arithmetic on a `16×8 = 128` softened midpoint grid ($\varepsilon = 0.25\min(\Delta\xi,\Delta\eta)$, residual `< 1e-60`), and cross-check the wrong-sign solution on a `32×16` `float64` grid against the packaged `256×96` shards (max `|rms_bad(32×16) - shard| < 0.002`).

> **Scope note:** The outward-rounded brackets below certify the exact solution of the `16×8` softened midpoint discretization (not continuum-limit values of $\alpha_c$ or $\Delta\kappa_{\mathrm{int}}$, which shift slightly under grid refinement because of the integrable log diagonal of $K$, e.g., Task 0 $\alpha_c = 12.45$ at `16×8` vs $15.25$ at `32×16`). Across every single regime, the signs and magnitudes match quantitatively: all 16 densities are strictly sub-condensate ($\min\sigma u > 0$), $\mathrm{rms}(s_{\mathrm{true}}) > \mathrm{rms}(s_0) > \mathrm{rms}(s_{\mathrm{bad}})$, and $\Delta\kappa_{\mathrm{true}} > 0 > \Delta\kappa_{\mathrm{bad}}$.

| Task | Regime | $\gamma$ | $\alpha_c$ (`16×8`) | $\mathrm{rms}(s_0)$ | $\mathrm{rms}(s_{\mathrm{true}})$ | $\mathrm{rms}(s_{\mathrm{bad}})$ | Shard `rms_eff` | $\kappa_{\mathrm{id}}$ | $\Delta\kappa_{\mathrm{true}}$ | $\Delta\kappa_{\mathrm{bad}}$ |
| ---: | --- | ---: | --- | --- | --- | --- | ---: | ---: | --- | --- |
| 0 | `pure_soliton_gas` | 0.5 | `[12.4509, 12.4510]` | `[3.988639, 3.988640]` | `[4.018071, 4.018072]` | `[3.959716, 3.959717]` | 3.9586 | 8.1531 | `[1.348340, 1.348341]` | `[-1.326327, -1.326326]` |
| 1 | `pure_soliton_gas` | 1.5 | `[5.5379, 5.5380]` | `[3.988639, 3.988640]` | `[4.095946, 4.095947]` | `[3.887713, 3.887714]` | 3.8864 | 3.8226 | `[1.212353, 1.212354]` | `[-1.144416, -1.144415]` |
| 2 | `pure_soliton_gas` | 3.0 | `[3.3558, 3.3559]` | `[3.988639, 3.988640]` | `[4.247549, 4.247550]` | `[3.763497, 3.763498]` | 3.7621 | 2.8044 | `[1.045541, 1.045542]` | `[-0.917512, -0.917511]` |
| 3 | `pure_soliton_gas` | 6.0 | `[2.1032, 2.1033]` | `[3.988639, 3.988640]` | `[4.630321, 4.630322]` | `[3.518050, 3.518051]` | 3.5164 | 2.3352 | `[0.814125, 0.814126]` | `[-0.611181, -0.611180]` |
| 4 | `soliton_plus_radiation` | 0.5 | `[15.6381, 15.6382]` | `[4.786367, 4.786368]` | `[4.805014, 4.805015]` | `[4.767895, 4.767896]` | 4.7668 | 8.4939 | `[1.488529, 1.488530]` | `[-1.475423, -1.475422]` |
| 5 | `soliton_plus_radiation` | 1.5 | `[7.0826, 7.0827]` | `[4.786367, 4.786368]` | `[4.856321, 4.856322]` | `[4.718806, 4.718807]` | 4.7181 | 4.2176 | `[1.359058, 1.359059]` | `[-1.316034, -1.316033]` |
| 6 | `soliton_plus_radiation` | 3.0 | `[4.2855, 4.2856]` | `[4.786367, 4.786368]` | `[4.959141, 4.959142]` | `[4.627341, 4.627342]` | 4.6275 | 3.2839 | `[1.184899, 1.184900]` | `[-1.098721, -1.098720]` |
| 7 | `soliton_plus_radiation` | 6.0 | `[2.6077, 2.6078]` | `[4.786367, 4.786368]` | `[5.222198, 5.222199]` | `[4.427184, 4.427185]` | 4.4291 | 2.8988 | `[0.925730, 0.925731]` | `[-0.778840, -0.778839]` |
| 8 | `partially_coherent_radiative` | 0.5 | `[16.5227, 16.5228]` | `[5.982959, 5.982960]` | `[5.989604, 5.989605]` | `[5.976331, 5.976332]` | 5.9747 | 7.5480 | `[1.669622, 1.669623]` | `[-1.665328, -1.665327]` |
| 9 | `partially_coherent_radiative` | 1.5 | `[6.9632, 6.9633]` | `[5.982959, 5.982960]` | `[6.008948, 6.008949]` | `[5.957252, 5.957253]` | 5.9552 | 3.3356 | `[1.623830, 1.623831]` | `[-1.607741, -1.607740]` |
| 10 | `partially_coherent_radiative` | 3.0 | `[4.4418, 4.4419]` | `[5.982959, 5.982960]` | `[6.049068, 6.049069]` | `[5.918658, 5.918659]` | 5.9163 | 2.6502 | `[1.533578, 1.533579]` | `[-1.496131, -1.496130]` |
| 11 | `partially_coherent_radiative` | 6.0 | `[2.8511, 2.8512]` | `[5.982959, 5.982960]` | `[6.162177, 6.162178]` | `[5.816372, 5.816373]` | 5.8142 | 2.4481 | `[1.354267, 1.354268]` | `[-1.271109, -1.271108]` |
| 12 | `perturbed_plane_wave_MI` | 0.5 | `[16.4205, 16.4206]` | `[2.393183, 2.393184]` | `[2.424071, 2.424072]` | `[2.363161, 2.363162]` | 2.3627 | 16.6791 | `[0.882813, 0.882814]` | `[-0.858935, -0.858934]` |
| 13 | `perturbed_plane_wave_MI` | 1.5 | `[6.6094, 6.6095]` | `[2.393183, 2.393184]` | `[2.496294, 2.496295]` | `[2.299007, 2.299008]` | 2.2987 | 6.8494 | `[0.773457, 0.773458]` | `[-0.708591, -0.708590]` |
| 14 | `perturbed_plane_wave_MI` | 3.0 | `[3.9530, 3.9531]` | `[2.393183, 2.393184]` | `[2.617411, 2.617412]` | `[2.206835, 2.206836]` | 2.2067 | 4.5040 | `[0.648156, 0.648157]` | `[-0.542011, -0.542010]` |
| 15 | `perturbed_plane_wave_MI` | 6.0 | `[2.5363, 2.5364]` | `[2.393183, 2.393184]` | `[2.882855, 2.882856]` | `[2.052345, 2.052346]` | 2.0525 | 3.3594 | `[0.482629, 0.482630]` | `[-0.340356, -0.340355]` |

Additionally, `solve.cpp` replaces El–Tovbis Eq. (32)'s dressed density $\sigma(\lambda) = u(\lambda)^{-1}(\eta - \mathcal{K}u)$ (which decreases toward $0$ at the condensate limit) with $\sigma_{\mathrm{bad}}(\lambda) = \pi^{-1}(1 + \mathcal{K}\rho)$, which spuriously *increases* above $1/\pi$ in all 16 shards.

---

## 6. Theorem 5: Radiative Superposition Deficit, Ballistic Window Escape, and Collective Darboux Displacement

1. **Exact linear-superposition deficit.** If $\psi_s$ solves $i\partial_t\psi_s + \partial_x^2\psi_s + 2|\psi_s|^2\psi_s = 0$ and $\psi_r$ solves the free linear equation $i\partial_t\psi_r + \partial_x^2\psi_r = 0$, then $\psi = \psi_s + \psi_r$ (as implemented in `solve.cpp` lines 712–720 for all 12 radiative tasks) has exact nonzero fNLSE PDE residual
   $$R = 2\bigl(2|\psi_s|^2\psi_r + \psi_s^2\psi_r^* + 2|\psi_r|^2\psi_s + \psi_r^2\psi_s^* + |\psi_r|^2\psi_r\bigr)$$
   and nonzero mass cross-term $2\operatorname{Re}\int \psi_s^*\psi_r\,dx$ (e.g., $2\pi\varepsilon > 0$ for $\psi_s = 2\eta\operatorname{sech}(2\eta x)$ and $\psi_r = \varepsilon > 0$). Thus the radiative sector in `solve.cpp` does not represent Marchenko/Riemann–Hilbert soliton-radiation coupling.

2. **Exact closed-form ballistic window-escape survival law.** For independent free solitons with bare center $x_0 \sim \mathrm{Unif}[-a,a]$ ($a = 0.425 L_x$), measurement window $[-b,b]$ ($b = 0.5 L_x$), and velocity $v = -4\xi$ ($\xi \sim \mathcal{N}(0,\sigma_\xi^2)$), setting $s = 4\sigma_\xi t > 0$ and $z_\pm = (b \pm a)/s$ gives the exact fraction of mass remaining in $[-b,b]$ at time $t$:
   $$P_{\mathrm{surv}}(t) = \frac{b+a}{2a}\operatorname{erf}\!\left(\frac{z_+}{\sqrt{2}}\right) - \frac{b-a}{2a}\operatorname{erf}\!\left(\frac{z_-}{\sqrt{2}}\right) - \frac{s}{a\sqrt{2\pi}}\bigl(e^{-z_-^2/2} - e^{-z_+^2/2}\bigr).$$
   At $t = 6.0$ ($L_x = 56$), this yields `0.685340` (`pure_soliton_gas`, $\sigma_\xi=1.0$), `0.617692` (`soliton_plus_radiation`, $\sigma_\xi=1.2$), `0.531573` (`partially_coherent_radiative`, $\sigma_\xi=1.5$), and `0.957567` (`perturbed_plane_wave_MI`, $\sigma_\xi=0.27$). Across all 16 repaired shards, the observed ratio $M_W(6)/M_W(0)$ exceeds $P_{\mathrm{surv}}(6)$ by a uniform upward offset in `[+0.0257, +0.0750]`.

3. **Collective Darboux position-shift displacement at $t=0$.** Even at $t=0$, the repaired shards recover only $M_W(0)/M_{\mathrm{spec}} \in [0.4344, 0.7843]$ inside $[-28,28]$ (lowest on Task 12: `24.081 / 55.436 = 0.4344`). An independent 45-dps `acb` evaluation of a deterministic $N=28$ Task-12-like Darboux realization confirms this is genuine collective pairwise position-shift displacement rather than mass loss: $M_{[-28,28]} = 21.0113$ (`37.23%` of $M_{\mathrm{spec}} = 56.4364$), while $M_{[-80,80]} = 56.4056$ (`99.95%` of $M_{\mathrm{spec}}$). Both this $t=0$ boundary truncation and the $t>0$ ballistic escape confound direct interpretation of `kurtosis_I(t)` in the shards as a homogeneous soliton-gas transient.

---

## 7. Theorem 6: Forensic Audit of Original vs. Repaired 16-Shard Archives & Arbitrary-Precision Darboux Verification

- **Original double-precision Cauchy/Cholesky run** (not bundled in `data/` due to 15/16 NaN/Inf corruption and 11.6 MB raw size; manifest and raw SHA-256 digests archived in `data/orig_jobs_audit.json.gz`, `solve.cpp` `37,439` B, SHA-256 `945eafccd1736f1b46e4bf9e3ccd611c64e420d32d9e89acc43125ece840d0c3`): only `1/16` shards (Task 8) is strict finite JSON; the remaining 15 contain `1,428` `nan` tokens and `22` `inf` tokens, with `kurtosis_I` silently clamped to `0` by `write_double_vec` / `sum_I` NaN propagation. Root causes: (a) line 239 used the wrong Cauchy denominator conjugation `i*(conj(lam_j)-lam_k)` instead of `i*(conj(lam_k)-lam_j)` (wrong for all $N\ge 2$ and missed by the $N=1$ self-test), (b) exponential ill-conditioning of `N=28..40` Cauchy matrices, and (c) `std::max(NaN, 1e-12)` returning `NaN`.
- **Repaired `__float128` sequential Darboux run** (all 16 lossless shards bundled in `data/results_0..15.json.gz`: `8,182,244` B raw, `1,822,752` B `gzip -9 -n`; raw `solve.cpp` `38,209` B, SHA-256 `aca3444567da97400e883ffcf9ea20d559751c39ad62adc9a17611869a2ce432`; scrubbed `solve.cpp` `38,198` B, SHA-256 `4681fa9f02f36cae954ca68c5708ab73320c40c3e1192c0d91120e3ffdd1fde9`, one comment token removed on line 134): `16/16` strict finite JSON, `one_soliton_max_error = 7.549517e-15`, `three_soliton_nls_pde_residual = 2.752167e-08`.
- **Independent 80-dps `acb` verification (`verify.py`).** Exact port of `eval_nsoliton_field_darboux` agrees with the corrected Cauchy/Gram formula (`i*(conj(lam_k)-lam_j)`) to `<= 1e-70` at $N=1,2,3$ (observed `<= 3.55e-77` at $N=3$), while the original buggy denominator fails at $N=2$ by `1.6254`. The exact 3-soliton PDE residual is `<= 2.54e-24` at $h=10^{-12}$ and `2.532440e-08` at `solve.cpp`'s $h=10^{-4}$ stencil (matching the reported `2.752167e-08` up to `~2.2e-9` `double` roundoff from dividing by $h^2=10^{-8}$).

---

## 8. Physical-Gap Audit Matrix (What Remains Open in `PC-1568`)

| Requirement of `PC-1568` | Status in this submission | Notes |
| --- | --- | --- |
| Distinguish $S_\psi(k,t)$ vs $S_I(k,t)$ (`#2917`) | **Solved** (Theorem 1(1), 1(3), 1(4)) | Exact periodic counterexample, short-time $O(g^2)$ vs $O(g)$ separation, and finite-time BdG MI spectra. |
| Exact short-time evolution with arbitrary bandwidth & radiation | **Solved** (Theorem 1(3)) | Exact $g_1'', S_\psi'', g_2'', S_I'', \kappa''(0)$ for any circular Gaussian ensemble, no slowly varying assumption. |
| Finite-time MI (plane wave + weak noise) two-point spectra | **Solved in linear regime** (Theorem 1(4)) | Exact closed-form $S_\psi(k,t), S_I(k,t)$ for all $t$ prior to nonlinear depletion. |
| Exact soliton-collision mechanism & sign of kurtosis shift | **Solved** (Theorems 2–4) | Exact phase-independent $\mathcal{J}_N > 0$, all-orders $\Delta\kappa_{\mathrm{int}} > 0$, certified corrected EOS on all 16 regimes. |
| Initial-field $\to$ exact IST spectral statistics (incl. radiation) | **Open** | Not solved; `solve.cpp` prescribes spectral data directly. |
| Full intermediate-time $P(I,t)$, $g_1(r,t)$, $g_2(r,t)$ without sampling | **Open** | Not solved; `solve.cpp` averages $8{,}192$ realizations, omits nonlinear radiation coupling, and uses an ad-hoc `ghd_g2` kernel. |
| Proof of soliton-gas resolution conjecture | **Open** | Remains open as stated in Congy & El (2026), `arXiv:2605.06306`. |
