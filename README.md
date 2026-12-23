# PC-1568: Time-Dependent Statistics via Stochastic Inverse Scattering in Focusing NLS (Partial Result)

This repository provides a **partial result** toward [`PC-001568`](https://openrsi.foundation/openrsi-physics/#commons/p/PC-001568) (*Time-dependent statistics via stochastic inverse scattering in focusing NLS*), for the 1D focusing nonlinear Schrödinger equation
$$i\partial_t \psi + \partial_x^2 \psi + 2|\psi|^2\psi = 0.$$

It establishes six self-contained analytical theorems bearing directly on `PC-1568` (covering arbitrary-bandwidth radiative Gaussian ensembles, finite-time modulational instability, exact phase-independent $N$-soliton scattering excess, the El–Tovbis soliton-gas equation of state, radiative superposition deficits, and finite-window Darboux displacement), together with a complete forensic audit of both the original 16-shard Cauchy/Cholesky run (`1/16` strict JSON valid) and the repaired 16-shard `__float128` sequential Darboux run (`16/16` strict finite JSON, bundled losslessly in `data/`).

`PC-1568` itself remains **open**: this submission does **not** construct a general non-perturbative map from arbitrary radiative initial-field statistics to exact Zakharov–Shabat spectral statistics, prove the soliton-gas resolution conjecture, or predict intermediate-time full intensity PDFs $P(I,t)$ for strongly nonlinear mixed soliton-plus-radiation ensembles without sampling.

## Key Results

1. **Theorem 1** (`sympy` + 80-dps `arb`/`acb`): Explicit resolution of challenge `#2917` (field spectrum $S_\psi(k,t)$ vs intensity spectrum $S_I(k,t)$). Standard parts — Theorem 1(1) plane-wave family, 1(2) local conservation laws $(p_1,q_1),(p_2,q_2),(p_3,q_3)$, and 1(4) linearized BdG MI spectra — are previously established; the $O(t^2)$ kurtosis formula $\kappa(t) = 2 + 16 g P_0 \operatorname{Var}_{S_\psi}(k)\,t^2 + O(t^4)$ is equivalent (after rescaling with $u_0=0$, $P=0$) to Roberti et al. (2019, `arXiv:1901.02501`, Eq. 24; semiclassical $O(t^4)$ in Eqs. 25–27) and connects to Onorato et al. (2016, `arXiv:1601.04317`, Eq. 9). **New** in Theorem 1(3) are the exact non-semiclassical $O(t^2)$ two-point correlator and spectrum formulas for *arbitrary* circularly complex Gaussian fields (finite $g$, arbitrary bandwidth, nonzero mean wavenumber, arbitrary radiative fraction): $\partial_t^2 g_1(r,0) = 16 g^2(|g_1(r,0)|^2 - P_0^2)g_1(r,0)$, $\partial_t^2 S_\psi(k,0) = 16 g^2((S_\psi * S_\psi * \widetilde{S_\psi})_k - P_0^2 S_\psi(k))$, $\partial_t^2 g_2(r,0) = -16 g P_0\partial_r^2(|g_1(r,0)|^2)$, and $\partial_t^2 S_I(k,0) = 16 g P_0 k^2(S_\psi \star S_\psi)(k)$.
2. **Theorem 2** (`sympy` + `arb`/`acb`, **new**): Exact phase-independent $N$-soliton time-integrated quartic intensity excess $\mathcal{J}_N = 8\sum_{j<k}|\xi_j-\xi_k|\ln|(\lambda_j-\bar\lambda_k)/(\lambda_j-\lambda_k)| > 0$, proved via momentum flux $q_2$ and verified to relative error $\le 3.84\times 10^{-6}$ across $N=2,3$ Darboux collisions, matching the exact rarefied-gas limit of Congy et al. (2024) Eq. (6).
3. **Theorem 3** (80-dps `arb`): Building on the Dirichlet Green-potential NDR theory of Kuijlaars & Tovbis (2021, `arXiv:2101.03964`, Sec. 1, Thm. 1.3 & Thm. 4.3), formulates $\mathcal{L} = D_{\sigma u} + \mathcal{K}_u$ as a self-adjoint operator on $L^2(\Gamma^+, u\,|d\lambda|)$ with $\langle f,g\rangle_u = \int f g u\,|d\lambda|$ (compact logarithmic $\mathcal{K}_u$: $\sigma > 0$ a.e. gives injectivity/uniqueness, while bounded invertibility requires $\operatorname*{ess\,inf}(\sigma u) > 0$ or the Kuijlaars–Tovbis energy-space formulation); proves **new** all-orders universal acceleration and $\Delta\kappa_{\mathrm{int}} > 0$ (with rarefied-gas lower bound) for general sub-condensate El–Tovbis gases (extending beyond genus-1 circular condensates in Tovbis & Wang 2024, `arXiv:2312.16406`, Thm. 5.5); proves exact reversal in `solve.cpp`'s wrong-sign operator; and verifies a minor sign/shift-invariance typo in the arXiv HTML of `2307.08884` v2 Eq. (3).
4. **Theorem 4** (80-dps `arb` + `float64` cross-check): Certified solutions of the corrected El–Tovbis NDR/EOS on all 16 `PC-1568` spectral regimes (`16×8` certified grid + `32×16` cross-check reproducing all 16 shards' wrong-sign `rms_speed_eff` to `< 0.002`), proving strict sub-condensate admissibility and quantifying the sign flip (e.g., Task 3: `rms_true ∈ [4.630321, 4.630322]` vs `rms_bare ∈ [3.988639, 3.988640]` vs `rms_bad ∈ [3.518050, 3.518051]`, shard `3.5164`; `dk_true ∈ [0.814125, 0.814126]` vs `dk_bad ∈ [-0.611181, -0.611180]`).
5. **Theorem 5** (`sympy` + `arb`/`acb`): Exact linear-superposition PDE/mass deficit for uncoupled radiative modes, closed-form `erf` ballistic window-escape survival law across all 4 regimes, and exact `N=28` collective Darboux displacement check (`M_[-28,28]/M_spec = 0.3723` vs `M_[-80,80]/M_spec = 0.9995`).
6. **Theorem 6** (80-dps `arb`/`acb` + SHA-256 audit): Full audit of the 16 original corrupted shards (`1/16` strict valid, `1,428` `nan` and `22` `inf` tokens) vs 16 repaired shards (`16/16` strict finite JSON, `8,182,244` B raw / `1,822,752` B `gzip -9 -n`), exact Darboux vs corrected Cauchy match (`<= 3.55e-77`), reproduction of the original `N=2` conjugation bug (`1.6254`), and reproduction of the `3`-soliton PDE residual (`2.532440e-08` exact `h=1e-4` FD vs `2.752167e-08` shard value, `<= 2.54e-24` at `h=1e-12`).

## Files

- `proof.md`: Complete proofs, verified primary-source citations, physical-gap audit matrix, 16-shard tables, and `<!-- CHECK: ... -->` markers.
- `verify.py` / `verify.sh`: Standalone deterministic verifier (`sympy`, `python-flint`, `numpy`; exits `0`, byte-identical to `check_output.txt`, `10/10` fail-closed tamper tests, privacy/hygiene scan).
- `check_output.txt`: Reference stdout of `sh verify.sh`.
- `candidate.json`: Structured metadata and outward-rounded certified intervals.
- `solve.cpp`: Scrubbed copy of the repaired `__float128` sequential Darboux solver (single comment token removed on line 134; zero code changes; compile with `-std=gnu++17` or `-fext-numeric-literals` for `0.0Q` literals, plus `-fopenmp -lquadmath`).
- `data/results_0.json.gz` .. `data/results_15.json.gz`: All 16 lossless deterministic `gzip -9 -n` (`mtime=0`) repaired shards.
- `data/orig_jobs_audit.json.gz`: Verified forensic manifest of the 16 original corrupted shards (not bundled due to 15/16 NaN/Inf corruption and 11.6 MB raw size) and the 16 repaired shards.
- `log.md`: Concise work log.

## Reproducing Verification

Requires Python 3 with `sympy`, `python-flint`, and `numpy`.

```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
```

Output matches `check_output.txt` byte-for-byte.
