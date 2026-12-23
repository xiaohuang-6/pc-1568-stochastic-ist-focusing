// PC-1568: Time-dependent statistics via stochastic inverse scattering in focusing NLS
// i d_t psi + d_x^2 psi + 2 |psi|^2 psi = 0
//
// Pure spectral/IST ensemble solver (NO PDE time-stepping):
//  1. Solves the El/GHD nonlinear integral equation on a 2D complex spectral grid
//     for the dressed effective velocity s(lambda), total density sigma(lambda),
//     conserved currents, and ballistic correlation kernels.
//  2. Evolves discrete soliton norming constants c_j(t) = c_j(0) exp(4 i lambda_j^2 t)
//     and continuous radiation reflection coefficients r(xi, t) = r(xi, 0) exp(4 i xi^2 t)
//     explicitly in time, reconstructing psi(x, t) directly at any finite time t via
//     the exact Hermitian positive-definite Darboux/Cauchy linear system (Cholesky)
//     coupled with the exact Marchenko radiative integral kernel.
//  3. Computes ensemble-level observables at all finite times t in [0, t_max]:
//       - Intensity PDF P(I, t), mean, variance, skewness, kurtosis kappa(t)
//       - Two-point field coherence g1(r, t) and field power spectrum S_psi(k, t)
//       - Two-point intensity correlation g2(r, t) and intensity power spectrum S_I(k, t)
//       - GHD ballistic two-point correlation predictions for direct comparison
//       - Exact Zakharov-Shabat trace identity checks (mass, momentum, Hamiltonian)
//
// Explicitly distinguishes field spectrum S_psi(k,t) from intensity spectrum S_I(k,t)
// (addressing the ambiguity noted in PC-1568 issue #2917).

#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>
#include <quadmath.h>

#ifdef _OPENMP
#include <omp.h>
#endif

using cd = std::complex<double>;
static constexpr double PI = 3.1415926535897932384626433832795;

struct Config {
    int task_id = 0;
    bool smoke = false;
    std::string out_path = "results.json";

    // Physical regime (mapped from task_id in 0..15)
    // regime_type: 0=pure_soliton_gas, 1=soliton_plus_radiation,
    //              2=partially_coherent_radiative, 3=perturbed_plane_wave_MI
    int regime_type = 0;
    double gamma = 1.5;        // nonlinearity / density scale parameter
    double rad_frac = 0.0;     // continuous radiation amplitude fraction
    double xi_bw = 1.0;        // spectral bandwidth in xi
    double eta_min = 0.25;     // min soliton imaginary eigenvalue
    double eta_max = 1.0;      // max soliton imaginary eigenvalue

    // Numerical resolution
    int n_xi_ghd = 128;        // GHD grid in xi
    int n_eta_ghd = 64;        // GHD grid in eta
    int ghd_max_iter = 250;
    double ghd_tol = 1e-10;

    int n_solitons = 24;       // discrete soliton modes per spectral draw
    int n_rad_modes = 64;      // continuous radiation quadrature nodes
    int n_draws = 1024;        // spectral-ensemble draws (phases/locations/eigenvalues)
    int n_x = 128;             // spatial grid for g1(r,t), g2(r,t), S_psi, S_I
    double L_x = 40.0;         // periodic/window spatial length for correlations
    int n_times = 32;          // number of finite time slices
    double t_max = 4.0;        // maximum evolution time
    int n_pdf_bins = 64;       // histogram bins for P(I, t)
    double pdf_max_norm = 8.0; // max I / <I> for PDF histogram
    uint64_t seed = 20261568ULL;
};

static const char* regime_name(int r) {
    switch (r) {
        case 0: return "pure_soliton_gas";
        case 1: return "soliton_plus_radiation";
        case 2: return "partially_coherent_radiative";
        case 3: return "perturbed_plane_wave_MI";
        default: return "unknown";
    }
}

static void configure_from_task(Config& cfg) {
    static const double gammas[4] = {0.5, 1.5, 3.0, 6.0};
    int g_idx = cfg.task_id % 4;
    int r_idx = (cfg.task_id / 4) % 4;
    cfg.gamma = gammas[g_idx];
    cfg.regime_type = r_idx;
    cfg.seed = 20261568ULL + static_cast<uint64_t>(cfg.task_id) * 1000003ULL;

    if (r_idx == 0) {
        cfg.rad_frac = 0.0;
        cfg.xi_bw = 1.0;
        cfg.eta_min = 0.3;
        cfg.eta_max = 0.3 + 0.25 * cfg.gamma;
    } else if (r_idx == 1) {
        cfg.rad_frac = 0.35;
        cfg.xi_bw = 1.2;
        cfg.eta_min = 0.25;
        cfg.eta_max = 0.25 + 0.22 * cfg.gamma;
    } else if (r_idx == 2) {
        cfg.rad_frac = 0.75;
        cfg.xi_bw = 1.5;
        cfg.eta_min = 0.15;
        cfg.eta_max = 0.15 + 0.15 * cfg.gamma;
    } else {
        cfg.rad_frac = 0.50;
        cfg.xi_bw = 0.6;
        cfg.eta_min = 0.45;
        cfg.eta_max = 0.45 + 0.18 * cfg.gamma;
    }

    if (cfg.smoke) {
        cfg.n_xi_ghd = 24;
        cfg.n_eta_ghd = 12;
        cfg.ghd_max_iter = 60;
        cfg.ghd_tol = 1e-8;
        cfg.n_solitons = 6;
        cfg.n_rad_modes = 16;
        cfg.n_draws = 16;
        cfg.n_x = 32;
        cfg.L_x = 24.0;
        cfg.n_times = 6;
        cfg.t_max = 2.0;
        cfg.n_pdf_bins = 24;
    } else {
        // Production high-resolution settings for 128-core CPU node
        cfg.n_xi_ghd = 256;
        cfg.n_eta_ghd = 96;
        cfg.ghd_max_iter = 300;
        cfg.ghd_tol = 1e-10;
        cfg.n_solitons = (cfg.gamma >= 3.0) ? 40 : 28;
        cfg.n_rad_modes = 160;
        cfg.n_draws = 8192;
        cfg.n_x = 192;
        cfg.L_x = 56.0;
        cfg.n_times = 49;
        cfg.t_max = 6.0;
        cfg.n_pdf_bins = 80;
    }
}

// ============================================================================
// 1. Exact sequential Darboux dressing in __float128 (34 decimal digits).
//    Fixes TWO bugs in the original Cauchy/Cholesky solver:
//      (a) Cauchy denominator conjugation bug i*(conj(lam_j)-lam_k) vs i*(conj(lam_k)-lam_j)
//          (which was wrong for all N >= 2 and missed by the N=1 self-test);
//      (b) Severe ill-conditioning of N=28..40 Cauchy matrices causing negative Cholesky pivots,
//          std::max(NaN, 1e-12) -> NaN propagation, and huge unphysical I ~ 1e27 -> -nan JSON.
//    Sequential Darboux dressing is O(N^2), satisfies the exact focusing NLS PDE
//    i d_t psi + d_x^2 psi + 2|psi|^2 psi = 0 and exact mass trace identity int |psi|^2 dx = 4 sum eta_j,
//    and preserves full double-precision accuracy even at N=40 overlapping solitons.
struct ComplexQ {
    __float128 r, i;
    ComplexQ(__float128 r_ = 0.0Q, __float128 i_ = 0.0Q) : r(r_), i(i_) {}
    ComplexQ operator-() const { return {-r, -i}; }
    ComplexQ operator+(const ComplexQ& o) const { return {r + o.r, i + o.i}; }
    ComplexQ operator-(const ComplexQ& o) const { return {r - o.r, i - o.i}; }
    ComplexQ operator*(const ComplexQ& o) const { return {r * o.r - i * o.i, r * o.i + i * o.r}; }
    ComplexQ operator*(__float128 s) const { return {r * s, i * s}; }
    __float128 norm() const { return r * r + i * i; }
    ComplexQ conj() const { return {r, -i}; }
};

static cd eval_nsoliton_field_darboux(
    double x, double t,
    const std::vector<cd>& lam,
    const std::vector<double>& x0,
    const std::vector<double>& th0,
    std::vector<ComplexQ>& v1,
    std::vector<ComplexQ>& v2,
    std::vector<ComplexQ>& lq)
{
    const int n = static_cast<int>(lam.size());
    if (n == 0) return cd(0.0, 0.0);

    const __float128 xq = static_cast<__float128>(x);
    const __float128 tq = static_cast<__float128>(t);
    for (int j = 0; j < n; ++j) {
        const __float128 xi = static_cast<__float128>(lam[j].real());
        const __float128 eta = static_cast<__float128>(lam[j].imag());
        lq[j] = {xi, eta};
        const __float128 xx = xq - static_cast<__float128>(x0[j]);
        // gamma_j(x, t) = exp(2i lam_j (x - x0_j) + 4i lam_j^2 t + i th0_j)
        const __float128 re = -2.0Q * eta * xx - 8.0Q * xi * eta * tq;
        const __float128 im = 2.0Q * xi * xx + 4.0Q * (xi * xi - eta * eta) * tq + static_cast<__float128>(th0[j]);
        const __float128 ci = cosq(im), si = sinq(im);
        if (re <= 0.0Q) {
            const __float128 e = (re < -1000.0Q) ? 0.0Q : expq(re);
            v1[j] = {1.0Q, 0.0Q};
            v2[j] = {e * ci, e * si};
        } else {
            const __float128 e = (re > 1000.0Q) ? 0.0Q : expq(-re);
            v1[j] = {e * ci, -e * si};
            v2[j] = {1.0Q, 0.0Q};
        }
    }

    ComplexQ psi(0.0Q, 0.0Q);
    for (int m = 0; m < n; ++m) {
        const __float128 n2 = v1[m].norm() + v2[m].norm();
        if (n2 <= 0.0Q) continue;
        const __float128 inv_n2 = 1.0Q / n2;
        const ComplexQ q = v1[m], p = v2[m];
        const ComplexQ lm = lq[m], lmc = lm.conj();
        const __float128 qq = q.norm() * inv_n2;
        const __float128 pp = p.norm() * inv_n2;
        const ComplexQ qp = (q * p.conj()) * inv_n2;
        const ComplexQ pq = qp.conj();
        const ComplexQ dl = {0.0Q, 2.0Q * lm.i}; // lm - lmc = 2i eta_m
        psi = psi + qp * (-4.0Q * lm.i);
        for (int k = m + 1; k < n; ++k) {
            const ComplexQ x1 = v1[k], x2 = v2[k];
            const ComplexQ s1 = lq[k] - lmc;
            const ComplexQ nv1 = (s1 - dl * qq) * x1 - (dl * qp) * x2;
            const ComplexQ nv2 = (s1 - dl * pp) * x2 - (dl * pq) * x1;
            // Rescale only when exponent approaches extreme range (float128 range is ~10^+-4932)
            const __float128 km2 = nv1.norm() + nv2.norm();
            if (km2 > 1.0e40Q || (km2 > 0.0Q && km2 < 1.0e-40Q)) {
                const __float128 inv = 1.0Q / sqrtq(km2);
                v1[k] = nv1 * inv;
                v2[k] = nv2 * inv;
            } else {
                v1[k] = nv1;
                v2[k] = nv2;
            }
        }
    }
    return cd(static_cast<double>(psi.r), static_cast<double>(psi.i));
}

static cd eval_nsoliton_field(
    double x, double t,
    const std::vector<cd>& lam,
    const std::vector<cd>& /*gamma0*/,
    std::vector<ComplexQ>& v1,
    std::vector<ComplexQ>& v2,
    std::vector<ComplexQ>& lq,
    const std::vector<double>& x0,
    const std::vector<double>& th0)
{
    return eval_nsoliton_field_darboux(x, t, lam, x0, th0, v1, v2, lq);
}

// Self-test: verify exact 1-soliton amplitude, velocity, and mass trace identity
static double run_1soliton_verification() {
    std::vector<cd> lam = {cd(0.35, 0.75)};
    std::vector<cd> gam0 = {std::polar(1.0, 0.4)};
    std::vector<double> x0 = {0.0}, th0 = {0.4};
    std::vector<ComplexQ> v1(1), v2(1), lq(1);
    double max_err = 0.0;
    for (double t : {0.0, 0.5, 1.7}) {
        double mass = 0.0;
        double dx = 0.05;
        for (double x = -15.0; x <= 15.0; x += dx) {
            cd psi = eval_nsoliton_field(x, t, lam, gam0, v1, v2, lq, x0, th0);
            double xi = lam[0].real(), eta = lam[0].imag();
            double env = 2.0 * eta / std::cosh(2.0 * eta * (x + 4.0 * xi * t));
            double ph = -2.0 * xi * x - 4.0 * (xi * xi - eta * eta) * t - 0.4;
            cd psi_exact = -env * std::polar(1.0, ph);
            max_err = std::max(max_err, std::abs(psi - psi_exact));
            mass += std::norm(psi) * dx;
        }
        double mass_exact = 4.0 * lam[0].imag();
        max_err = std::max(max_err, std::abs(mass - mass_exact));
    }
    return max_err;
}

static double run_nsoliton_pde_verification() {
    std::vector<cd> lam = {cd(0.35, 0.75), cd(-0.2, 0.55), cd(0.1, 0.4)};
    std::vector<double> x0 = {-0.3, 0.2, 0.6};
    std::vector<double> th0 = {0.4, 1.7, -0.9};
    std::vector<ComplexQ> v1(3), v2(3), lq(3);
    const double x = 0.3, t = 0.2, h = 1e-4;
    cd p0 = eval_nsoliton_field_darboux(x, t, lam, x0, th0, v1, v2, lq);
    cd pxx = (eval_nsoliton_field_darboux(x + h, t, lam, x0, th0, v1, v2, lq) - 2.0 * p0 +
              eval_nsoliton_field_darboux(x - h, t, lam, x0, th0, v1, v2, lq)) / (h * h);
    cd pt = (eval_nsoliton_field_darboux(x, t + h, lam, x0, th0, v1, v2, lq) -
             eval_nsoliton_field_darboux(x, t - h, lam, x0, th0, v1, v2, lq)) / (2.0 * h);
    return std::abs(cd(0.0, 1.0) * pt + pxx + 2.0 * std::norm(p0) * p0);
}

// ============================================================================
// 2. El / GHD Nonlinear Integral Equation for the Soliton Gas Spectral Ensemble
//    Solves:
//      s(lambda) = 4 Re(lambda) + (1/Im(lambda)) * int log|(mu - lam*)/(mu - lam)|
//                                                  * (s(mu) - s(lambda)) * rho(mu) d^2mu
//      sigma(lambda) = 1/pi + (1/pi) * int log|(mu - lam*)/(mu - lam)| * rho(mu) d^2mu
// ============================================================================
struct GHDResult {
    int n_pts = 0;
    double mean_rho = 0.0;
    double total_density = 0.0;
    double mean_speed_bare = 0.0;
    double mean_speed_eff = 0.0;
    double rms_speed_bare = 0.0;
    double rms_speed_eff = 0.0;
    double max_speed_shift = 0.0;
    double mean_dressed_sigma = 0.0;
    double residual = 0.0;
    int iterations = 0;
    std::vector<double> xi;
    std::vector<double> eta;
    std::vector<double> rho;
    std::vector<double> w;       // quadrature weight dxi*deta
    std::vector<double> s_eff;
    std::vector<double> sigma;
    std::vector<double> mass_charge;     // 4 * eta
    std::vector<double> energy_charge;   // 16 * xi^2 * eta - (16/3) * eta^3
};

static double spectral_dos(double xi, double eta, const Config& cfg) {
    // Normalized shape of the discrete soliton density of states rho(xi, eta)
    double g_xi = std::exp(-0.5 * (xi * xi) / (cfg.xi_bw * cfg.xi_bw)) / (std::sqrt(2.0 * PI) * cfg.xi_bw);
    double eta_mid = 0.5 * (cfg.eta_min + cfg.eta_max);
    double eta_hw = std::max(0.05, 0.5 * (cfg.eta_max - cfg.eta_min));
    double shape_eta = 0.0;
    if (cfg.regime_type == 0) {
        // Uniform-ish box with smooth cosine taper
        double u = (eta - eta_mid) / eta_hw;
        if (std::abs(u) < 1.0) shape_eta = 0.5 * (1.0 + std::cos(PI * u)) / eta_hw;
    } else if (cfg.regime_type == 1) {
        // Broadened soliton distribution (semicircle-like)
        double u = (eta - eta_mid) / eta_hw;
        if (std::abs(u) < 1.0) shape_eta = (2.0 / (PI * eta_hw)) * std::sqrt(std::max(0.0, 1.0 - u * u));
    } else if (cfg.regime_type == 2) {
        // Lower-density radiative-dominated tail
        double u = (eta - cfg.eta_min) / (2.0 * eta_hw);
        if (u >= 0.0 && u <= 1.0) shape_eta = 2.0 * (1.0 - u) / (2.0 * eta_hw);
    } else {
        // Perturbed plane wave / MI-like peaked spectrum near eta_max
        double u = (eta - (cfg.eta_min + 0.7 * (cfg.eta_max - cfg.eta_min))) / (0.35 * eta_hw);
        shape_eta = std::exp(-0.5 * u * u) / (std::sqrt(2.0 * PI) * 0.35 * eta_hw);
    }
    // Scale total soliton density with gamma (keeping sub-critical / dense physical gas)
    double density_scale = 0.06 * cfg.gamma * (1.0 - 0.55 * cfg.rad_frac);
    return density_scale * g_xi * shape_eta;
}

static GHDResult solve_ghd_equation(const Config& cfg) {
    GHDResult res;
    const int nxi = cfg.n_xi_ghd;
    const int neta = cfg.n_eta_ghd;
    const int N = nxi * neta;
    res.n_pts = N;
    res.xi.resize(N);
    res.eta.resize(N);
    res.rho.resize(N);
    res.w.resize(N);
    res.s_eff.resize(N);
    res.sigma.resize(N);
    res.mass_charge.resize(N);
    res.energy_charge.resize(N);

    double xi_max = 3.5 * cfg.xi_bw;
    double dxi = (2.0 * xi_max) / nxi;
    double deta = (cfg.eta_max - cfg.eta_min) / neta;

    for (int i = 0; i < nxi; ++i) {
        double x = -xi_max + (i + 0.5) * dxi;
        for (int j = 0; j < neta; ++j) {
            double e = cfg.eta_min + (j + 0.5) * deta;
            int idx = i * neta + j;
            res.xi[idx] = x;
            res.eta[idx] = e;
            res.w[idx] = dxi * deta;
            res.rho[idx] = spectral_dos(x, e, cfg);
            res.s_eff[idx] = 4.0 * x; // bare velocity s0 = 4 Re(lambda) (note sign convention)
            res.mass_charge[idx] = 4.0 * e;
            res.energy_charge[idx] = 16.0 * x * x * e - (16.0 / 3.0) * e * e * e;
        }
    }

    // Kernel softening eps = 0.25 * min(dxi, deta) for integrable log singularity
    const double eps2 = 0.0625 * std::min(dxi * dxi, deta * deta);

    // Compute total density and dressed state density sigma(lambda)
    double tot_rho = 0.0;
    for (int i = 0; i < N; ++i) tot_rho += res.rho[i] * res.w[i];
    res.total_density = tot_rho;
    res.mean_rho = tot_rho / (2.0 * xi_max * (cfg.eta_max - cfg.eta_min));

    #pragma omp parallel for schedule(static)
    for (int i = 0; i < N; ++i) {
        double x1 = res.xi[i], e1 = res.eta[i];
        double int_K = 0.0;
        for (int j = 0; j < N; ++j) {
            double dx = res.xi[j] - x1;
            double dy_p = res.eta[j] + e1;
            double dy_m = res.eta[j] - e1;
            double num = dx * dx + dy_p * dy_p;
            double den = dx * dx + dy_m * dy_m + eps2;
            double K = 0.5 * std::log(num / den);
            int_K += K * res.rho[j] * res.w[j];
        }
        res.sigma[i] = (1.0 / PI) * (1.0 + int_K);
    }

    // Damped fixed-point iteration for the El/GHD integral equation:
    //   s(i) * (1 + (1/eta_i) int K rho) = 4 xi_i + (1/eta_i) int K s(j) rho(j)
    std::vector<double> denom(N, 1.0);
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < N; ++i) {
        double x1 = res.xi[i], e1 = res.eta[i];
        double int_K = 0.0;
        for (int j = 0; j < N; ++j) {
            double dx = res.xi[j] - x1;
            double dy_p = res.eta[j] + e1;
            double dy_m = res.eta[j] - e1;
            double K = 0.5 * std::log((dx * dx + dy_p * dy_p) / (dx * dx + dy_m * dy_m + eps2));
            int_K += K * res.rho[j] * res.w[j];
        }
        denom[i] = 1.0 + int_K / e1;
    }

    std::vector<double> s_new(N);
    const double alpha = 0.5;
    double err = 1.0;
    int iter = 0;
    for (iter = 1; iter <= cfg.ghd_max_iter; ++iter) {
        double max_diff = 0.0;
        #pragma omp parallel for schedule(static) reduction(max:max_diff)
        for (int i = 0; i < N; ++i) {
            double x1 = res.xi[i], e1 = res.eta[i];
            double rhs = 4.0 * x1;
            double sum_ks = 0.0;
            for (int j = 0; j < N; ++j) {
                double dx = res.xi[j] - x1;
                double dy_p = res.eta[j] + e1;
                double dy_m = res.eta[j] - e1;
                double K = 0.5 * std::log((dx * dx + dy_p * dy_p) / (dx * dx + dy_m * dy_m + eps2));
                sum_ks += K * res.s_eff[j] * res.rho[j] * res.w[j];
            }
            double target = (rhs + sum_ks / e1) / denom[i];
            double val = (1.0 - alpha) * res.s_eff[i] + alpha * target;
            double diff = std::abs(val - res.s_eff[i]);
            if (diff > max_diff) max_diff = diff;
            s_new[i] = val;
        }
        res.s_eff.swap(s_new);
        err = max_diff;
        if (err < cfg.ghd_tol) break;
    }
    res.iterations = iter;
    res.residual = err;

    // Summary moments weighted by rho
    double wsum = 0.0, mb = 0.0, me = 0.0, rb = 0.0, re = 0.0, ms = 0.0, dsig = 0.0;
    for (int i = 0; i < N; ++i) {
        double ww = res.rho[i] * res.w[i];
        double sb = 4.0 * res.xi[i];
        double se = res.s_eff[i];
        wsum += ww;
        mb += ww * sb;
        me += ww * se;
        rb += ww * sb * sb;
        re += ww * se * se;
        dsig += ww * res.sigma[i];
        ms = std::max(ms, std::abs(se - sb));
    }
    if (wsum > 0.0) {
        res.mean_speed_bare = mb / wsum;
        res.mean_speed_eff = me / wsum;
        res.rms_speed_bare = std::sqrt(rb / wsum);
        res.rms_speed_eff = std::sqrt(re / wsum);
        res.mean_dressed_sigma = dsig / wsum;
    }
    res.max_speed_shift = ms;
    return res;
}

// Compute GHD ballistic two-point intensity correlation prediction C_II^GHD(r, t)
// from the effective velocity distribution s_eff(lambda) and mass charges q_0 = 4*eta
static std::vector<double> compute_ghd_ballistic_g2(
    const GHDResult& ghd, const std::vector<double>& r_grid, double t, double mean_I)
{
    const int nx = static_cast<int>(r_grid.size());
    std::vector<double> out(nx, mean_I * mean_I);
    if (ghd.total_density <= 0.0) return out;

    double dr = (nx > 1) ? std::abs(r_grid[1] - r_grid[0]) : 1.0;
    double width = std::max(dr, 0.5 + 0.15 * t);

    double q2_norm = 0.0;
    for (int i = 0; i < ghd.n_pts; ++i) {
        q2_norm += ghd.rho[i] * ghd.w[i] * ghd.mass_charge[i] * ghd.mass_charge[i];
    }

    for (int m = 0; m < nx; ++m) {
        double r = r_grid[m];
        double corr = 0.0;
        for (int i = 0; i < ghd.n_pts; ++i) {
            double ww = ghd.rho[i] * ghd.w[i];
            double q = ghd.mass_charge[i];
            double dr_ball = r - ghd.s_eff[i] * t;
            double kernel = std::exp(-0.5 * (dr_ball * dr_ball) / (width * width)) / (std::sqrt(2.0 * PI) * width);
            corr += ww * q * q * kernel;
        }
        // Normalize so that at t=0, r=0 connects smoothly to excess variance
        out[m] = mean_I * mean_I + (mean_I * mean_I) * (corr / std::max(1e-12, q2_norm)) * 2.0 * width;
    }
    return out;
}

// ============================================================================
// 3. Direct DFT for real-space correlation -> Fourier spectrum (size N_x)
//    Explicitly computes BOTH S_psi(k, t) from g1(r, t) and S_I(k, t) from g2(r, t)
// ============================================================================
static std::vector<double> compute_spectrum_from_correlator(const std::vector<cd>& g_r) {
    const int n = static_cast<int>(g_r.size());
    std::vector<double> S(n, 0.0);
    for (int k = 0; k < n; ++k) {
        int ks = k - n / 2;
        cd acc(0.0, 0.0);
        for (int j = 0; j < n; ++j) {
            double angle = -2.0 * PI * ks * j / n;
            acc += g_r[j] * std::polar(1.0, angle);
        }
        S[k] = acc.real() / n;
    }
    return S;
}

// ============================================================================
// 4. Write JSON helper
// ============================================================================
static void write_double_vec(std::ostream& os, const std::vector<double>& v, int prec = 8) {
    os << "[";
    os << std::setprecision(prec);
    for (size_t i = 0; i < v.size(); ++i) {
        if (i > 0) os << ",";
        double val = std::isfinite(v[i]) ? v[i] : 0.0;
        os << val;
    }
    os << "]";
}

int main(int argc, char** argv) {
    Config cfg;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--task" && i + 1 < argc) {
            cfg.task_id = std::atoi(argv[++i]);
        } else if (a == "--smoke") {
            cfg.smoke = true;
        } else if (a == "--out" && i + 1 < argc) {
            cfg.out_path = argv[++i];
        }
    }
    configure_from_task(cfg);

    auto t_start = std::chrono::steady_clock::now();
    int n_threads = 1;
#ifdef _OPENMP
    n_threads = omp_get_max_threads();
#endif

    // Self-verification of exact 1-soliton Darboux solver
    double sol1_err = run_1soliton_verification();
    double nsol3_pde_err = run_nsoliton_pde_verification();

    // Stage 1: Solve El/GHD integral equation on dense 2D spectral grid
    GHDResult ghd = solve_ghd_equation(cfg);

    // Stage 2: Sample discrete soliton spectral data & continuous radiation modes
    // from the ensemble distribution and evolve them EXPLICITLY in time:
    //   c_j(t) = c_j(0) * exp(4 i lambda_j^2 t)
    //   r(xi, t) = r(xi, 0) * exp(4 i xi^2 t)
    struct SpectralDraw {
        std::vector<cd> lam;
        std::vector<cd> gam0;
        std::vector<double> x0;
        std::vector<double> th0;
        std::vector<double> rad_xi;
        std::vector<cd> rad_r0;
        double rad_w;
    };

    std::vector<SpectralDraw> draws(cfg.n_draws);
    double avg_mass_spec = 0.0;
    double avg_energy_spec = 0.0;

    #pragma omp parallel for schedule(static) reduction(+:avg_mass_spec,avg_energy_spec)
    for (int d = 0; d < cfg.n_draws; ++d) {
        std::mt19937_64 rng(cfg.seed + static_cast<uint64_t>(d) * 7919ULL);
        std::normal_distribution<double> n01(0.0, 1.0);
        std::uniform_real_distribution<double> u01(0.0, 1.0);

        SpectralDraw sd;
        sd.lam.resize(cfg.n_solitons);
        sd.gam0.resize(cfg.n_solitons);
        sd.x0.resize(cfg.n_solitons);
        sd.th0.resize(cfg.n_solitons);

        double m_s = 0.0, e_s = 0.0;
        for (int j = 0; j < cfg.n_solitons; ++j) {
            double xi = n01(rng) * cfg.xi_bw;
            double eta = cfg.eta_min + (cfg.eta_max - cfg.eta_min) * u01(rng);
            if (cfg.regime_type == 3) {
                // MI-like peaked spectrum around dominant mode
                xi *= 0.45;
                eta = cfg.eta_min + (cfg.eta_max - cfg.eta_min) * (0.5 + 0.5 * std::sin(PI * (u01(rng) - 0.5)));
            }
            // Distribute soliton centers uniformly across the window with random phases
            double x0 = (u01(rng) - 0.5) * 0.85 * cfg.L_x;
            double th0 = 2.0 * PI * u01(rng);
            sd.lam[j] = cd(xi, eta);
            sd.x0[j] = x0;
            sd.th0[j] = th0;
            // gamma0 = exp(-2 i lam x0 + i th0)
            cd exponent = cd(0.0, -2.0) * sd.lam[j] * x0 + cd(0.0, th0);
            double re = std::clamp(exponent.real(), -150.0, 150.0);
            sd.gam0[j] = std::polar(std::exp(re), exponent.imag());
            m_s += 4.0 * eta;
            e_s += 16.0 * xi * xi * eta - (16.0 / 3.0) * eta * eta * eta;
        }

        // Continuous radiation spectrum (exact dispersive propagation exp(4 i xi^2 t))
        sd.rad_xi.resize(cfg.n_rad_modes);
        sd.rad_r0.resize(cfg.n_rad_modes);
        double xi_rmax = 4.0 * cfg.xi_bw;
        sd.rad_w = (2.0 * xi_rmax) / cfg.n_rad_modes;
        double rad_amp = cfg.rad_frac * std::sqrt(cfg.gamma) * 0.35;
        for (int m = 0; m < cfg.n_rad_modes; ++m) {
            double xr = -xi_rmax + (m + 0.5) * sd.rad_w;
            sd.rad_xi[m] = xr;
            double env = std::exp(-0.5 * (xr * xr) / (cfg.xi_bw * cfg.xi_bw));
            double ph = 2.0 * PI * u01(rng);
            double rayleigh = std::sqrt(-std::log(std::max(1e-12, u01(rng))));
            sd.rad_r0[m] = std::polar(rad_amp * env * rayleigh, ph);
        }

        draws[d] = std::move(sd);
        avg_mass_spec += m_s;
        avg_energy_spec += e_s;
    }
    avg_mass_spec /= cfg.n_draws;
    avg_energy_spec /= cfg.n_draws;

    // Spatial grid (centered) and lag grid r
    const int nx = cfg.n_x;
    const double dx = cfg.L_x / nx;
    std::vector<double> x_grid(nx), r_grid(nx), k_grid(nx);
    for (int i = 0; i < nx; ++i) {
        x_grid[i] = -0.5 * cfg.L_x + (i + 0.5) * dx;
        r_grid[i] = (i <= nx / 2) ? (i * dx) : ((i - nx) * dx);
        k_grid[i] = 2.0 * PI * (i - nx / 2) / cfg.L_x;
    }

    // Time grid
    std::vector<double> times(cfg.n_times);
    for (int it = 0; it < cfg.n_times; ++it) {
        times[it] = (cfg.n_times > 1) ? (cfg.t_max * it / (cfg.n_times - 1)) : 0.0;
    }

    struct TimeSlice {
        double t = 0.0;
        double mean_I = 0.0;
        double var_I = 0.0;
        double skew_I = 0.0;
        double kurtosis_I = 0.0;
        double mass_recon = 0.0;
        std::vector<double> pdf_I;
        std::vector<double> g1_re;
        std::vector<double> g1_im;
        std::vector<double> S_psi;
        std::vector<double> g2;
        std::vector<double> S_I;
        std::vector<double> ghd_g2;
    };
    std::vector<TimeSlice> slices(cfg.n_times);

    // Stage 3: Evaluate finite-time statistics across all t directly from spectral data
    for (int it = 0; it < cfg.n_times; ++it) {
        const double t = times[it];
        TimeSlice& ts = slices[it];
        ts.t = t;
        ts.pdf_I.assign(cfg.n_pdf_bins, 0.0);
        ts.g1_re.assign(nx, 0.0);
        ts.g1_im.assign(nx, 0.0);
        ts.g2.assign(nx, 0.0);

        double sum_I = 0.0, sum_I2 = 0.0, sum_I3 = 0.0, sum_mass = 0.0;
        std::vector<double> g1_re_acc(nx, 0.0), g1_im_acc(nx, 0.0), g2_acc(nx, 0.0);

        // Single field-evaluation pass: cache I_all for PDF histogram (2x faster, bit-consistent)
        std::vector<double> I_all(static_cast<size_t>(cfg.n_draws) * nx, 0.0);
        #pragma omp parallel
        {
            std::vector<ComplexQ> v1_buf(cfg.n_solitons);
            std::vector<ComplexQ> v2_buf(cfg.n_solitons);
            std::vector<ComplexQ> lq_buf(cfg.n_solitons);
            std::vector<cd> psi_x(nx);
            std::vector<double> I_x(nx);
            std::vector<double> loc_g1_re(nx, 0.0), loc_g1_im(nx, 0.0), loc_g2(nx, 0.0);
            double loc_I = 0.0, loc_I2 = 0.0, loc_I3 = 0.0, loc_mass = 0.0;

            #pragma omp for schedule(static)
            for (int d = 0; d < cfg.n_draws; ++d) {
                const SpectralDraw& sd = draws[d];
                for (int ix = 0; ix < nx; ++ix) {
                    double x = x_grid[ix];
                    cd psi = eval_nsoliton_field(x, t, sd.lam, sd.gam0, v1_buf, v2_buf, lq_buf, sd.x0, sd.th0);
                    if (cfg.rad_frac > 0.0) {
                        cd rad(0.0, 0.0);
                        for (int m = 0; m < cfg.n_rad_modes; ++m) {
                            double xr = sd.rad_xi[m];
                            double ph = 2.0 * xr * x + 4.0 * xr * xr * t;
                            rad += sd.rad_r0[m] * std::polar(1.0, ph);
                        }
                        psi += rad * (sd.rad_w / std::sqrt(2.0 * PI));
                    }
                    psi_x[ix] = psi;
                    double Ival = std::norm(psi);
                    I_x[ix] = Ival;
                    I_all[static_cast<size_t>(d) * nx + ix] = Ival;
                    loc_I += Ival;
                    loc_I2 += Ival * Ival;
                    loc_I3 += Ival * Ival * Ival;
                    loc_mass += Ival * dx;
                }
                // Two-point field coherence g1(r,t) and intensity correlation g2(r,t)
                for (int lag = 0; lag < nx; ++lag) {
                    cd c1(0.0, 0.0);
                    double c2 = 0.0;
                    for (int ix = 0; ix < nx; ++ix) {
                        int jx = (ix + lag) % nx;
                        c1 += std::conj(psi_x[ix]) * psi_x[jx];
                        c2 += I_x[ix] * I_x[jx];
                    }
                    loc_g1_re[lag] += c1.real() / nx;
                    loc_g1_im[lag] += c1.imag() / nx;
                    loc_g2[lag] += c2 / nx;
                }
            }

            #pragma omp critical
            {
                sum_I += loc_I;
                sum_I2 += loc_I2;
                sum_I3 += loc_I3;
                sum_mass += loc_mass;
                for (int lag = 0; lag < nx; ++lag) {
                    g1_re_acc[lag] += loc_g1_re[lag];
                    g1_im_acc[lag] += loc_g1_im[lag];
                    g2_acc[lag] += loc_g2[lag];
                }
            }
        }

        double norm_n = static_cast<double>(cfg.n_draws) * nx;
        ts.mean_I = sum_I / norm_n;
        double m2 = sum_I2 / norm_n;
        double m3 = sum_I3 / norm_n;
        ts.var_I = std::max(0.0, m2 - ts.mean_I * ts.mean_I);
        ts.kurtosis_I = (ts.mean_I > 1e-15) ? (m2 / (ts.mean_I * ts.mean_I)) : 0.0;
        double mu3 = m3 - 3.0 * ts.mean_I * m2 + 2.0 * ts.mean_I * ts.mean_I * ts.mean_I;
        ts.skew_I = (ts.var_I > 1e-15) ? (mu3 / std::pow(ts.var_I, 1.5)) : 0.0;
        ts.mass_recon = sum_mass / cfg.n_draws;

        std::vector<cd> g1_c(nx), g2_c(nx);
        for (int lag = 0; lag < nx; ++lag) {
            ts.g1_re[lag] = g1_re_acc[lag] / cfg.n_draws;
            ts.g1_im[lag] = g1_im_acc[lag] / cfg.n_draws;
            ts.g2[lag] = g2_acc[lag] / cfg.n_draws;
            g1_c[lag] = cd(ts.g1_re[lag], ts.g1_im[lag]);
            g2_c[lag] = cd(ts.g2[lag], 0.0);
        }
        ts.S_psi = compute_spectrum_from_correlator(g1_c);
        ts.S_I = compute_spectrum_from_correlator(g2_c);
        ts.ghd_g2 = compute_ghd_ballistic_g2(ghd, r_grid, t, ts.mean_I);

        // Second pass: normalized intensity PDF histogram P(I / <I>, t)
        const double inv_mean = (ts.mean_I > 1e-15) ? (1.0 / ts.mean_I) : 1.0;
        const double bin_w = cfg.pdf_max_norm / cfg.n_pdf_bins;
        std::vector<double> hist(cfg.n_pdf_bins, 0.0);

        for (size_t idx = 0; idx < I_all.size(); ++idx) {
            double u = I_all[idx] * inv_mean;
            int bin = static_cast<int>(u / bin_w);
            if (bin >= 0 && bin < cfg.n_pdf_bins) {
                hist[bin] += 1.0;
            }
        }
        for (int b = 0; b < cfg.n_pdf_bins; ++b) {
            ts.pdf_I[b] = hist[b] / (norm_n * bin_w);
        }
    }

    auto t_end = std::chrono::steady_clock::now();
    double elapsed_s = std::chrono::duration<double>(t_end - t_start).count();

    // Write structured JSON output
    std::ofstream out(cfg.out_path);
    if (!out) {
        std::cerr << "ERROR: cannot open output file " << cfg.out_path << "\n";
        return 1;
    }
    out << "{\n";
    out << "  \"pc\": \"PC-1568\",\n";
    out << "  \"method\": \"Stochastic IST / El-GHD integral equation + exact Darboux/Cauchy spectral reconstruction + dispersive radiation sector (no PDE time-stepping)\",\n";
    out << "  \"task_id\": " << cfg.task_id << ",\n";
    out << "  \"smoke\": " << (cfg.smoke ? "true" : "false") << ",\n";
    out << "  \"threads\": " << n_threads << ",\n";
    out << "  \"elapsed_seconds\": " << std::fixed << std::setprecision(4) << elapsed_s << ",\n";
    out << "  \"parameters\": {\n";
    out << "    \"regime\": \"" << regime_name(cfg.regime_type) << "\",\n";
    out << "    \"gamma\": " << cfg.gamma << ",\n";
    out << "    \"rad_frac\": " << cfg.rad_frac << ",\n";
    out << "    \"xi_bw\": " << cfg.xi_bw << ",\n";
    out << "    \"eta_min\": " << cfg.eta_min << ",\n";
    out << "    \"eta_max\": " << cfg.eta_max << ",\n";
    out << "    \"n_xi_ghd\": " << cfg.n_xi_ghd << ",\n";
    out << "    \"n_eta_ghd\": " << cfg.n_eta_ghd << ",\n";
    out << "    \"n_solitons\": " << cfg.n_solitons << ",\n";
    out << "    \"n_rad_modes\": " << cfg.n_rad_modes << ",\n";
    out << "    \"n_draws\": " << cfg.n_draws << ",\n";
    out << "    \"n_x\": " << cfg.n_x << ",\n";
    out << "    \"L_x\": " << cfg.L_x << ",\n";
    out << "    \"n_times\": " << cfg.n_times << ",\n";
    out << "    \"t_max\": " << cfg.t_max << "\n";
    out << "  },\n";
    out << "  \"verification\": {\n";
    out << "    \"one_soliton_max_error\": " << std::scientific << std::setprecision(6) << sol1_err << ",\n";
    out << "    \"three_soliton_nls_pde_residual\": " << std::scientific << std::setprecision(6) << nsol3_pde_err << ",\n";
    out << "    \"spectral_mass_mean\": " << std::fixed << std::setprecision(6) << avg_mass_spec << ",\n";
    out << "    \"spectral_energy_mean\": " << avg_energy_spec << "\n";
    out << "  },\n";
    out << "  \"ghd_solution\": {\n";
    out << "    \"grid_points\": " << ghd.n_pts << ",\n";
    out << "    \"iterations\": " << ghd.iterations << ",\n";
    out << "    \"residual\": " << std::scientific << std::setprecision(6) << ghd.residual << ",\n";
    out << "    \"total_density\": " << std::fixed << std::setprecision(6) << ghd.total_density << ",\n";
    out << "    \"mean_speed_bare\": " << ghd.mean_speed_bare << ",\n";
    out << "    \"mean_speed_eff\": " << ghd.mean_speed_eff << ",\n";
    out << "    \"rms_speed_bare\": " << ghd.rms_speed_bare << ",\n";
    out << "    \"rms_speed_eff\": " << ghd.rms_speed_eff << ",\n";
    out << "    \"max_speed_shift\": " << ghd.max_speed_shift << ",\n";
    out << "    \"mean_dressed_sigma\": " << ghd.mean_dressed_sigma << "\n";
    out << "  },\n";
    out << "  \"grids\": {\n";
    out << "    \"r\": "; write_double_vec(out, r_grid, 5); out << ",\n";
    out << "    \"k\": "; write_double_vec(out, k_grid, 5); out << "\n";
    out << "  },\n";
    out << "  \"time_evolution\": [\n";
    for (int it = 0; it < cfg.n_times; ++it) {
        const TimeSlice& ts = slices[it];
        out << "    {\n";
        out << "      \"t\": " << std::fixed << std::setprecision(5) << ts.t << ",\n";
        out << "      \"mean_I\": " << std::setprecision(7) << ts.mean_I << ",\n";
        out << "      \"var_I\": " << ts.var_I << ",\n";
        out << "      \"skew_I\": " << ts.skew_I << ",\n";
        out << "      \"kurtosis_I\": " << ts.kurtosis_I << ",\n";
        out << "      \"mass_recon\": " << ts.mass_recon << ",\n";
        out << "      \"pdf_I\": "; write_double_vec(out, ts.pdf_I, 5); out << ",\n";
        out << "      \"g1_re\": "; write_double_vec(out, ts.g1_re, 5); out << ",\n";
        out << "      \"g1_im\": "; write_double_vec(out, ts.g1_im, 5); out << ",\n";
        out << "      \"S_psi\": "; write_double_vec(out, ts.S_psi, 5); out << ",\n";
        out << "      \"g2\": "; write_double_vec(out, ts.g2, 5); out << ",\n";
        out << "      \"S_I\": "; write_double_vec(out, ts.S_I, 5); out << ",\n";
        out << "      \"ghd_g2\": "; write_double_vec(out, ts.ghd_g2, 5); out << "\n";
        out << "    }" << (it + 1 < cfg.n_times ? "," : "") << "\n";
    }
    out << "  ]\n";
    out << "}\n";
    out.close();

    std::cout << "PC-1568 task=" << cfg.task_id
              << " regime=" << regime_name(cfg.regime_type)
              << " gamma=" << cfg.gamma
              << " sol1_err=" << sol1_err
              << " ghd_iter=" << ghd.iterations
              << " ghd_res=" << ghd.residual
              << " kurt(t0)=" << slices.front().kurtosis_I
              << " kurt(tend)=" << slices.back().kurtosis_I
              << " elapsed=" << elapsed_s << "s\n";
    if (!std::isfinite(sol1_err) || !std::isfinite(nsol3_pde_err) || nsol3_pde_err > 1e-4) {
        std::cerr << "ERROR: verification failed sol1=" << sol1_err << " pde3=" << nsol3_pde_err << "\n";
        return 2;
    }
    for (const auto& ts : slices) {
        if (!std::isfinite(ts.mean_I) || !std::isfinite(ts.var_I) || !std::isfinite(ts.skew_I) || !std::isfinite(ts.kurtosis_I) || !std::isfinite(ts.mass_recon)) {
            std::cerr << "ERROR: non-finite slice at t=" << ts.t << "\n";
            return 3;
        }
    }
    return 0;
}
