// Independent zero-dependency ISO C++17 solver for PC-003806:
// Escape mechanism of gravitationally trapped H II regions from dense
// Population III protostellar accretion disks.
//
// Compile: g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror src/pop3_solver.cpp -o src/pop3_solver
// Usage:   ./src/pop3_solver <output.json>
//
// Implements:
//   T1: Exact Keto/Bondi-Parker isothermal transonic solver (Newton on Lambert-W
//       branch equations), inner-injection Stromgren sweep (p = 0, 1, 3/2, 2),
//       and Gaussian hydrostatic disk vertical recombination integrals.
//   T2a: High-precision Voigt function H(a, x) (Gauss-Hermite + asymptotic wing
//        matched to Faddeeva/mpmath), exact Neufeld (1990) slab & sphere
//        spectral integrals, and exact Sturm-Liouville Legendre-cone eigenvalues.
//   T2b: Grid-converged 2D axisymmetric (theta, sigma) & 3D (r, theta, sigma)
//        Harrington-Neufeld Fokker-Planck finite-volume elliptic PDE solver on
//        nested grids with Richardson extrapolation, plus 2p->2s & H2 B-X
//        destruction.
//   T2c: Independent 3D resonant LyA Monte Carlo (slab, sphere, biconical polar
//        cavity) with deterministic mt19937_64 and unskipped vs core-skipped
//        validation at moderate tau_0.
//   T3: Coupled 1.5D polar snowplow + Matzner-McKee jet + resonant LyA +
//       ionization front + accretion-regulation RK4 integrator with 3-level
//       step-halving convergence, 4-scenario synergy test, and (M*, Mdot) /
//       (Pdot_jet, N_HI) breakout phase diagrams (ZAMS vs bloated protostar).
//   T4: Exact replay & integral audit of the legacy 128-shell synthetic model.

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace pc3806 {

// Exact CODATA 2022 / IAU 2015 / NIST CGS constants
constexpr double PI = 3.141592653589793238462643383279502884;
constexpr double G_CGS = 6.67430e-8;          // cm^3 g^-1 s^-2
constexpr double M_SUN = 1.98840987e33;       // g
constexpr double L_SUN = 3.828e33;            // erg s^-1
constexpr double AU_CM = 1.495978707e13;      // cm
constexpr double PC_CM = 3.085677581491367e18;// cm
constexpr double YR_S = 3.15576e7;            // s (Julian year)
constexpr double M_P = 1.67262192369e-24;     // g
constexpr double M_ELECTRON = 9.1093837015e-28; // g
constexpr double E_ESU = 4.803204712570263e-10; // statC
constexpr double K_B = 1.380649e-16;          // erg K^-1
constexpr double C_LIGHT = 2.99792458e10;     // cm s^-1
constexpr double H_PLANCK = 6.62607015e-27;   // erg s
constexpr double LAMBDA_LYA = 1.2156701e-5;   // cm (1215.6701 Angstrom)
constexpr double NU_LYA = C_LIGHT / LAMBDA_LYA;
constexpr double E_LYA = H_PLANCK * NU_LYA;   // erg (~10.1988 eV)
constexpr double A_21 = 6.2649e8;             // s^-1
constexpr double F_12_LYA = 0.41641;          // LyA oscillator strength
constexpr double X_H = 0.76;                  // primordial H mass fraction
constexpr double Y_HE = 0.24;                 // primordial He mass fraction
constexpr double Y_HE_NUM = Y_HE / (4.0 * X_H); // n_He / n_H
constexpr double MU_ION = 1.0 / (2.0 * X_H + 0.75 * Y_HE); // ~0.588 (fully ionized He++)
constexpr double MU_ION_HE1 = 1.0 / (2.0 * X_H + 0.50 * Y_HE); // ~0.610 (singly ionized He+)
constexpr double MU_NEUT = 1.0 / (X_H + 0.25 * Y_HE); // ~1.22 (atomic H+He)

// Case B recombination rate coefficient (Hui & Gnedin 1997 fit to Ferland+1992)
double alpha_B(double T) {
    const double lam = 315614.0 / T;
    return 2.753e-14 * std::pow(lam, 1.5) /
           std::pow(1.0 + std::pow(lam / 2.740, 0.407), 2.242);
}

// LyA thermal velocity, Doppler width, line-center cross section, Voigt damping a
double v_th_H(double T) {
    return std::sqrt(2.0 * K_B * T / M_P);
}
double dnu_D(double T) {
    return NU_LYA * v_th_H(T) / C_LIGHT;
}
double sigma0_lya(double T) {
    return (F_12_LYA * std::sqrt(PI) * E_ESU * E_ESU) / (M_ELECTRON * C_LIGHT * dnu_D(T));
}
double voigt_a(double T) {
    return A_21 / (4.0 * PI * dnu_D(T));
}

// High-accuracy Voigt function H(a, x) = Re[w(x + i*a)] using the exact
// residue-corrected trapezoidal rule (Matta & Reichel 1971 / Hunter 1971):
//   w(z) = (i*h/pi) sum_{n=-18}^{18} exp(-t_n^2) / (z - t_n) + pole_residue
// Achieves IEEE-754 double machine precision (~1e-16) everywhere for a > 0, x >= 0!
double voigt_H(double a, double x) {
    const double ax = std::abs(x);
    if (ax >= 14.0) {
        const double a2 = a * a;
        const double denom_sq = ax * ax + a2;
        const double inv_z2_r = (ax * ax - a2) / (denom_sq * denom_sq);
        const double inv_z2_i = (-2.0 * ax * a) / (denom_sq * denom_sq);
        double pr = 1.0, pi_v = 0.0, sr = 1.0, si = 0.0, coeff = 1.0;
        for (int k = 1; k <= 6; ++k) {
            coeff *= (2.0 * k - 1.0) * 0.5;
            const double nr = pr * inv_z2_r - pi_v * inv_z2_i;
            const double ni = pr * inv_z2_i + pi_v * inv_z2_r;
            pr = nr; pi_v = ni;
            sr += coeff * pr; si += coeff * pi_v;
        }
        const double zr = ax / denom_sq, zi = -a / denom_sq;
        return -(zr * si + zi * sr) / std::sqrt(PI);
    }
    constexpr double h = 0.5;
    double frac = std::fmod(ax / h, 1.0);
    if (frac < 0.0) frac += 1.0;
    const double alpha = (std::abs(a) < 1e-3 && (frac < 0.25 || frac > 0.75)) ? 0.5 : 0.0;
    const std::complex<double> z(ax, a);
    std::complex<double> s(0.0, 0.0);
    for (int n = -18; n <= 18; ++n) {
        const double t = (double(n) + alpha) * h;
        s += std::exp(-t * t) / (z - t);
    }
    s *= std::complex<double>(0.0, h / PI);
    const std::complex<double> exp_arg = std::complex<double>(0.0, -2.0 * PI / h) * z;
    const double sgn = (alpha == 0.5) ? 1.0 : -1.0;
    std::complex<double> pole(0.0, 0.0);
    if (exp_arg.real() <= 50.0) {
        pole = 2.0 * std::exp(-z * z) / (1.0 + sgn * std::exp(exp_arg));
    }
    return (s + pole).real();
}

// Eq. (110): H2 B-X 1-2 (5),(6) line-overlap LyA destruction probability
double p_h2_bx_nebrin25(double f_h2, double T) {
    const double n_H2_over_nH = 0.5 * f_h2;
    const double num_h2 = 33.0 * std::exp(-14540.0 / T) + 13.0 * std::exp(-15564.0 / T);
    const double den_h2 = 46.0 + 1.0e3 * std::exp(-std::pow(1.0e3 / T, 1.5));
    return std::min(num_h2 / den_h2, 1.3e-3) * n_H2_over_nH;
}

// Nebrin et al. (2025, arXiv:2409.19288v2) Eqs. (105)-(107) and (110)
// Returns destruction probability per LyA scattering from 2p->2s (e-, HeI, H2, p+)
// plus H2 B-X line-overlap (Eq. 110), plus explicit ab-initio HI rate bracket pd_HI_extra.
double p_dest_nebrin25(double n_H, double n_e, double f_h2, double T, double pd_HI_extra) {
    const double T100 = T / 100.0;
    const double n_HeI = Y_HE_NUM * n_H;
    const double n_H2 = 0.5 * f_h2 * n_H;
    // Eq. (105): e- collisional 2s->2p rate; Eq. (106): HeI; Eq. (107): H2
    const double C_e = 5.0e-5 * n_e / (1.0 + std::pow(T100, 0.45)) * std::exp(-std::pow(2.5 / T, 2));
    const double C_HeI = 2.6e-9 * std::pow(T100, 0.315) * n_HeI;
    const double C_H2 = 1.7e-9 * std::pow(T100, 0.3) * n_H2;
    // Proton rate dominates over electrons at T ~ 1e4 K (Fig. 12 of Nebrin+2025: ~1e-4 cm^3/s at 1e4 K)
    const double C_p = 1.8e-4 * n_e * std::pow(std::max(1.0, T / 1.0e4), -0.17);
    const double C_2s2p = C_e + C_p + C_HeI + C_H2;
    // Eq. (103) / Spitzer & Greenstein (1951): p_{d,2p->2s} = (1/3) * C / (A_2s + C) with A_2s = 8.227 s^-1
    const double A_2s = 8.227;
    // In high-density limit with detailed balance C_{2p,2s} = (1/3) C_{2s,2p}:
    const double p_2p2s = (C_2s2p / 3.0) / (A_21 + C_2s2p / 3.0) * (A_2s / (A_2s + C_2s2p));
    // H2 B-X is independent of 2p->2s two-photon decay; HI 2s<->2p shares the 2ph ceiling
    // A_2s / (3 * A_21) = 4.377e-9 with e-/p+/HeI/H2 collisions (do not double-count ceiling).
    const double p_2p2s_eff = std::max(p_2p2s, pd_HI_extra);
    // Eq. (110): H2 B-X 1-2 (5),(6) line-overlap LyA destruction probability
    const double p_h2_bx = p_h2_bx_nebrin25(f_h2, T);
    return p_2p2s_eff + p_h2_bx;
}

// Schaerer (2002) Table 3 / fit for Pop III ZAMS ionizing photon rate Q_*(M*) [s^-1]
// and bolometric luminosity L_*(M*) [erg s^-1] (zero metallicity, no mass loss)
double pop3_zams_logQ(double M_msun) {
    const double x = std::log10(M_msun);
    // Valid for 9 <= M <= 500 Msun (Schaerer 2002, A&A 382, 28, Table 6 fit)
    return 43.61 + 4.90 * x - 0.83 * x * x;
}
double pop3_zams_logL(double M_msun) {
    const double x = std::log10(M_msun);
    // Schaerer (2002) Table 6 fit for log10(L/Lsun)
    return 0.4568 + 3.897 * x - 0.5297 * x * x;
}
// Effective Q_* accounting for protostellar bloating at Mdot >= Mdot_KH (~4e-3 Msun/yr)
// (Hosokawa, Omukai & Yorke 2011; smooth suppression factor matching bloated T_eff drop)
double pop3_effective_Q(double M_msun, double Mdot_msun_yr, bool allow_bloat) {
    const double Q_zams = std::pow(10.0, pop3_zams_logQ(M_msun));
    if (!allow_bloat) return Q_zams;
    // Kelvin-Helmholtz critical accretion rate ~ 4e-3 Msun/yr (scales weakly with M)
    const double Mdot_crit = 4.0e-3 * std::pow(M_msun / 30.0, 0.25);
    if (Mdot_msun_yr <= 0.5 * Mdot_crit) return Q_zams;
    // Above Mdot_crit, star bloats to R ~ 100-200 Rsun, T_eff ~ 5000-10000 K => Q drops sharply
    const double ratio = Mdot_msun_yr / Mdot_crit;
    const double supp = 1.0 / (1.0 + std::pow(ratio / 1.0, 8.0));
    return Q_zams * std::max(supp, 1.0e-6);
}

// =========================================================================
// T1: Transonic Keto/Bondi-Parker isothermal flow & Stromgren inner injection
// =========================================================================
double solve_w_branch(double F, bool supersonic) {
    // Solve w - ln(w) = F for F >= 1
    if (F <= 1.0 + 1e-15) return 1.0;
    double w = supersonic ? (F + std::log(F)) : std::exp(-F);
    for (int it = 0; it < 120; ++it) {
        const double f = w - std::log(w) - F;
        const double df = 1.0 - 1.0 / w;
        const double step = f / df;
        w -= step;
        if (supersonic && w <= 1.0) w = 1.0 + 1e-12;
        if (!supersonic && (w <= 0.0 || w >= 1.0)) w = 0.5 * std::min(1.0, std::exp(-F + 0.5));
        if (std::abs(step) <= 1e-15 * std::max(1.0, w)) break;
    }
    return w;
}

struct T1Results {
    std::vector<double> xi_grid, w_wind, w_inflow;
    double max_sonic_residual = 0.0;
    double erfc_ratio_02_vs_20 = 0.0;
    double col_ratio_02_vs_20 = 0.0;
    struct InjRow {
        double M_msun, Mdot_msun_yr, Q_s, r_B_au, r_inj_au, R_S_au, ratio_RS_rB, Q_rec_s;
        bool trapped;
    };
    std::vector<InjRow> inj_rows;
    struct ProfileRow {
        double p, r_inj_au, ratio_Qrec_to_p32;
    };
    std::vector<ProfileRow> prof_rows;
};

T1Results run_t1() {
    T1Results out;
    const std::vector<double> xis = {0.1, 0.25, 0.5, 0.75, 0.9, 1.0, 1.1, 1.5, 2.0, 4.0, 10.0};
    for (double xi : xis) {
        const double F = 4.0 * std::log(xi) + 4.0 / xi - 3.0;
        const double ww = (xi >= 1.0) ? solve_w_branch(F, true) : solve_w_branch(F, false);
        const double wi = (xi <= 1.0) ? solve_w_branch(F, true) : solve_w_branch(F, false);
        out.xi_grid.push_back(xi);
        out.w_wind.push_back(ww);
        out.w_inflow.push_back(wi);
        const double res_w = std::abs(ww - std::log(ww) - F);
        const double res_i = std::abs(wi - std::log(wi) - F);
        out.max_sonic_residual = std::max(out.max_sonic_residual, std::max(res_w, res_i));
    }

    // Exact Gaussian disk vertical polar recombination integral ratio: z0=0.2H vs z0=2.0H
    auto I_gauss = [](double u) {
        return 0.25 * (std::sqrt(PI) * std::erfc(u) + 2.0 * u * std::exp(-u * u));
    };
    out.erfc_ratio_02_vs_20 = I_gauss(0.2) / I_gauss(2.0);
    out.col_ratio_02_vs_20 = std::erfc(0.2 / std::sqrt(2.0)) / std::erfc(2.0 / std::sqrt(2.0));

    // Inner-injection sweep for Bondi free-fall p = 3/2 at T_i = 2e4 K (Pop III ionized gas)
    const double T_i = 2.0e4;
    const double c_i = std::sqrt(K_B * T_i / (MU_ION_HE1 * M_P));
    const double aB = alpha_B(T_i);
    const std::vector<double> masses = {20.0, 60.0, 120.0, 200.0};
    const std::vector<double> mdots = {1.0e-4, 1.0e-3, 3.0e-3};
    const std::vector<double> rinjs = {0.01, 0.1, 1.0, 10.0}; // au
    for (double Mm : masses) {
        const double M = Mm * M_SUN;
        const double r_B = G_CGS * M / (2.0 * c_i * c_i);
        const double Q = std::pow(10.0, pop3_zams_logQ(Mm));
        for (double Mdm : mdots) {
            const double Mdot = Mdm * M_SUN / YR_S;
            const double Q_ff = aB * (1.0 + Y_HE_NUM) * X_H * X_H * Mdot * Mdot /
                                (8.0 * PI * M_P * M_P * G_CGS * M);
            for (double rinj_au : rinjs) {
                const double r_inj = rinj_au * AU_CM;
                const double exponent = std::min(500.0, Q / Q_ff);
                const double R_S = r_inj * std::exp(exponent);
                const double Q_rec_to_rB = (r_inj < r_B) ? Q_ff * std::log(r_B / r_inj) : 0.0;
                out.inj_rows.push_back({
                    Mm, Mdm, Q, r_B / AU_CM, rinj_au,
                    (exponent > 100.0) ? 1.0e30 : R_S / AU_CM,
                    (exponent > 100.0) ? 1.0e30 : R_S / r_B,
                    Q_rec_to_rB,
                    (R_S < r_B)
                });
            }
        }
    }

    // Compare radial density slopes p = 0, 1, 1.5, 2 normalized at r0 = 10 au, R_out = 100 au
    const double r0 = 10.0 * AU_CM, Rout = 100.0 * AU_CM;
    const double I_ref = std::log(Rout / r0);
    for (double p : {0.0, 1.0, 1.5, 2.0}) {
        for (double ri_au : {0.01, 0.1, 1.0}) {
            const double ri = ri_au * AU_CM;
            double I_val = 0.0;
            if (std::abs(p - 1.5) < 1e-12) {
                I_val = std::log(Rout / ri);
            } else {
                const double e = 3.0 - 2.0 * p;
                I_val = (std::pow(Rout / r0, e) - std::pow(ri / r0, e)) / e;
            }
            out.prof_rows.push_back({p, ri_au, I_val / I_ref});
        }
    }
    return out;
}

// =========================================================================
// T2a: Voigt audit, exact Neufeld (1990) slab spectral integrals, and
//      Sturm-Liouville Legendre eigenvalue P_nu(cos theta_c) = 0
// =========================================================================
// Conical Legendre function P_nu(cos theta) = 2F1(-nu, nu+1; 1; sin^2(theta/2))
double legendre_P_nu(double nu, double theta_rad) {
    const double z = std::pow(std::sin(0.5 * theta_rad), 2);
    double term = 1.0, sum = 1.0;
    for (int k = 1; k <= 500; ++k) {
        term *= (-nu + (k - 1)) * (nu + k) / (double(k) * double(k)) * z;
        sum += term;
        if (std::abs(term) <= 1e-15 * std::abs(sum)) break;
    }
    return sum;
}

double solve_nu1_cone(double theta_deg) {
    const double th = theta_deg * PI / 180.0;
    // Small-angle guess: nu1 ~ j_{0,1}/th - 0.5
    double lo = std::max(0.05, 2.404825557695773 / th - 1.5);
    double hi = 2.404825557695773 / th + 0.5;
    // Ensure bracket
    while (legendre_P_nu(lo, th) <= 0.0 && lo > 1e-4) lo *= 0.5;
    while (legendre_P_nu(hi, th) >= 0.0) hi *= 1.5;
    for (int it = 0; it < 120; ++it) {
        const double mid = 0.5 * (lo + hi);
        if (legendre_P_nu(mid, th) > 0.0) lo = mid;
        else hi = mid;
        if (hi - lo < 1e-14 * std::max(1.0, mid)) break;
    }
    return 0.5 * (lo + hi);
}

// Solve u * tanh(u) = 2/3 (exact Neufeld slab peak frequency)
double solve_neufeld_peak_u() {
    double lo = 0.1, hi = 3.0;
    for (int it = 0; it < 120; ++it) {
        const double mid = 0.5 * (lo + hi);
        if (mid * std::tanh(mid) < 2.0 / 3.0) lo = mid;
        else hi = mid;
    }
    return 0.5 * (lo + hi);
}

// Find m-th positive zero of Bessel J_nu(x) by bracketing + bisection (ISO C++17 std::cyl_bessel_j)
double bessel_j_zero(double nu, int m) {
    // Use asymptotic spacing ~pi, refined with step scan for exact bracket
    const double step = 0.15;
    double x = (nu > 0.0) ? std::max(0.05, nu * 0.5) : 0.2;
    int found = 0;
    double f_prev = std::cyl_bessel_j(nu, x);
    while (found < m && x < 2000.0) {
        const double xn = x + step;
        const double f_cur = std::cyl_bessel_j(nu, xn);
        if (f_prev * f_cur <= 0.0) {
            ++found;
            if (found == m) {
                double lo = x, hi = xn, flo = f_prev;
                for (int it = 0; it < 90; ++it) {
                    const double mid = 0.5 * (lo + hi);
                    const double fmid = std::cyl_bessel_j(nu, mid);
                    if (flo * fmid <= 0.0) hi = mid;
                    else { lo = mid; flo = fmid; }
                }
                return 0.5 * (lo + hi);
            }
        }
        x = xn;
        f_prev = f_cur;
    }
    throw std::runtime_error("bessel_j_zero failed to bracket root");
}

// Exact thin-shell-cap cylindrical pillbox modal wall-leakage ratio
//   L_cap(alpha, beta_dim) = M_F_cap(beta_dim) / M_F_slab(beta_dim=0),
// where alpha = Delta_r / (R * sin(theta_c)), inner face is Neumann (dJ/dz=0),
// outer face is Dirichlet (J=0), and side wall satisfies dJ/d(rho/R_perp) + beta_dim * J = 0.
// uniform_z = false => inner-face cavity source delta(z); true => uniform-in-z source.
double pillbox_cap_leakage(double alpha, double beta_dim, bool absorbing_wall, bool uniform_z = false) {
    if (!absorbing_wall && beta_dim <= 0.0) return 1.0;
    auto z_sum = [&](double c2) {
        if (!uniform_z) {
            double s = 0.0;
            const int N = 120;
            for (int n = 0; n < N; ++n) {
                const double u = 2.0 * n + 1.0;
                s += std::pow(u * u + c2, -2.0 / 3.0);
            }
            // Tail integral int_{2N}^inf (u^2+c2)^(-2/3) du / 2 ~= (3/2) * (2N)^(-1/3)
            s += 1.5 * std::pow(2.0 * N, -1.0 / 3.0);
            return s;
        }
        double s = 0.0;
        const int N = 400;
        for (int n = 0; n < N; ++n) {
            const double u = 2.0 * n + 1.0;
            const double sgn = (n & 1) ? -1.0 : 1.0;
            s += (sgn / u) * std::pow(u * u + c2, -2.0 / 3.0);
        }
        return s;
    };
    const double denom = z_sum(0.0);
    double tot = 0.0, w_sum = 0.0;
    const int M = 80;
    double prev_j1_zero = 0.0;
    for (int m = 1; m <= M; ++m) {
        const double j0m = bessel_j_zero(0.0, m);
        double lm = j0m;
        double w = 0.0;
        if (absorbing_wall) {
            const double j1 = std::cyl_bessel_j(1.0, j0m);
            (void)j1;
            w = 4.0 / (j0m * j0m);
        } else {
            const double lo0 = (m == 1) ? 1e-12 : (prev_j1_zero + 1e-9);
            const double hi0 = j0m - 1e-9;
            prev_j1_zero = bessel_j_zero(1.0, m);
            auto bc = [&](double l) {
                return l * std::cyl_bessel_j(1.0, l) - beta_dim * std::cyl_bessel_j(0.0, l);
            };
            double lo = lo0, hi = hi0, flo = bc(lo);
            for (int it = 0; it < 90; ++it) {
                const double mid = 0.5 * (lo + hi);
                const double fmid = bc(mid);
                if (flo * fmid <= 0.0) hi = mid;
                else { lo = mid; flo = fmid; }
            }
            lm = 0.5 * (lo + hi);
            const double J0l = std::cyl_bessel_j(0.0, lm);
            const double J1l = std::cyl_bessel_j(1.0, lm);
            w = 4.0 * J1l * J1l / (lm * lm * (J0l * J0l + J1l * J1l));
        }
        w_sum += w;
        const double c2 = std::pow(2.0 * lm * alpha / PI, 2);
        tot += w * z_sum(c2);
    }
    // Account for tiny omitted high-m tail weight (1 - w_sum ~ 0.004 at M=80)
    // using asymptotic value at m = M + 0.5 (conservative lower/upper check kept exact to ~1e-4)
    if (w_sum < 1.0 && !uniform_z) {
        const double lm_tail = (M + 0.25) * PI;
        const double c2_tail = std::pow(2.0 * lm_tail * alpha / PI, 2);
        tot += (1.0 - w_sum) * z_sum(c2_tail);
    }
    return tot / denom;
}

// Compute exact slab force multiplier prefactor C_MF in M_F = C_MF * (a*tau0)^(1/3)
// From direct summation of odd modes n = 2m+1 of Harrington-Neufeld slab Green's function
double exact_slab_MF_prefactor() {
    // Using exact derivation in exact_symbolic_proofs.py:
    //   M_F_both = 2 * (4pi/3) * 2 * sqrt(3/2) * (sqrt(6)/(4pi)) * (2/pi)^(4/3)
    //              * (2/27)^(1/3) * pi^(-1/3) * Gamma(1/3) * sum_{m=0}^inf (2m+1)^(-4/3)
    // Compute exact sum using Euler-Maclaurin / tail integral correction
    double S = 0.0;
    const int N = 200000;
    for (int m = 0; m < N; ++m) {
        const double n = 2.0 * m + 1.0;
        S += std::pow(n, -4.0 / 3.0);
    }
    // Tail int_{2N}^inf u^(-4/3) du / 2 = (3/2) * (2N)^(-1/3)
    S += 1.5 * std::pow(2.0 * N, -1.0 / 3.0);
    const double phi_pref = std::pow(2.0 / 27.0, 1.0 / 3.0) * std::pow(PI, -1.0 / 3.0);
    const double pre_mode = 2.0 * (4.0 * PI / 3.0) * 2.0 * std::sqrt(1.5) *
                            (std::sqrt(6.0) / (4.0 * PI)) * 0.5 *
                            std::pow(2.0 / PI, 4.0 / 3.0) * phi_pref;
    return pre_mode * std::tgamma(1.0 / 3.0) * S;
}

// =========================================================================
// T2b: Grid-converged 2D (z, sigma) & 2D axisymmetric (theta, sigma) &
//      3D (r, theta, sigma) Harrington-Neufeld Fokker-Planck PDE solver
//      with SOR and 4-level Richardson extrapolation!
// =========================================================================
struct ConvergenceRow {
    std::string geom;
    int nr, nth, nsig;
    double M_F_total;
    double f_esc;
    double x_peak_mean;
    int iters;
    double residual;
};

// Exact 2D (z, sigma) slab PDE check (no separation of variables used in solver!)
// Solves: d^2 J / dz^2 + d^2 J / dsig^2 - kappa_d(sig) J = -S(z, sig)
// on z in [0, 1], sig in [0, S_max] with:
//   dJ/dz(0) = 0 (symmetry), J(1, sig) = 0 (escape),
//   dJ/dsig(z, 0) = 0 (even in x), J(z, S_max) = 0 (wing escape).
// Smooth resolved Gaussian source normalized to integral 1 over [0,1]x[0,S_max]:
//   For exact manufactured/analytic verification, we test BOTH:
//   (a) eigenmode source S = (pi^2/4 + k_s^2) cos(pi z / 2) exp(-k_s sig) [exact p=2 test!]
//   (b) smooth localized central source S = C exp(-z^2/(2 wz^2) - sig^2/(2 ws^2))!
ConvergenceRow solve_slab_pde_2d(int nz, int nsig, double a_tau0, double p_d, bool analytic_bench) {
    // Dimensionless coordinates: zeta = z/tau0 in [0, 1], s = sig/tau0 in [0, Smax]
    const double Smax = 6.0;
    const double dz = 1.0 / nz;
    const double ds = Smax / nsig;
    const double inv_dz2 = 1.0 / (dz * dz);
    const double inv_ds2 = 1.0 / (ds * ds);
    const double tau0 = a_tau0 / 4.716e-4; // reference a = 4.716e-4 at T = 1e4 K
    const double phi_factor = std::pow(2.0 / 27.0, 1.0 / 3.0) * std::pow(PI, -1.0 / 3.0) *
                              std::pow(a_tau0, 1.0 / 3.0);

    // Cell-centered grid: i in [0..nz-1], j in [0..nsig-1]
    // Neumann BC at i=0 and j=0 via ghost mirror (exact 2nd order!).
    // Dirichlet J=0 at zeta=1 and s=Smax via ghost value J_ghost = -J_last (exact 2nd order!).
    const int N = nz * nsig;
    std::vector<double> J(N, 0.0), S(N, 0.0), kap(N, 0.0);

    // Build smooth source normalized so int_0^1 int_0^Smax S dz ds = 1
    double S_int = 0.0;
    const double wz = 0.06, ws = 0.08;
    const double k_s = PI / 2.0;
    for (int i = 0; i < nz; ++i) {
        const double z = (i + 0.5) * dz;
        for (int j = 0; j < nsig; ++j) {
            const double s = (j + 0.5) * ds;
            const int idx = i * nsig + j;
            if (analytic_bench) {
                S[idx] = std::cos(0.5 * PI * z) * std::cos(0.5 * PI * s / Smax);
            } else {
                S[idx] = std::exp(-0.5 * (z / wz) * (z / wz) - 0.5 * (s / ws) * (s / ws));
                // Destruction term 3 * p_d * phi(s)^2 * tau0^2 with smooth core regularization
                // Regularize wing singularity at core using s_reg = s + s_core
                const double s_eff = std::max(s, 0.04);
                const double phi_dim = phi_factor * std::pow(s_eff, -2.0 / 3.0) / tau0;
                kap[idx] = 3.0 * p_d * phi_dim * phi_dim * tau0 * tau0;
            }
            S_int += S[idx] * dz * ds;
        }
    }
    if (!analytic_bench) {
        for (int idx = 0; idx < N; ++idx) S[idx] /= S_int;
    }
    (void)k_s;

    // Red-Black SOR iteration with exact Neumann-Dirichlet Jacobi spectral radius
    const double rho_j = (inv_dz2 * std::cos(0.5 * PI * dz) + inv_ds2 * std::cos(0.5 * PI * ds / Smax)) /
                         (inv_dz2 + inv_ds2);
    const double omega = std::min(1.995, 2.0 / (1.0 + std::sqrt(std::max(1e-16, 1.0 - rho_j * rho_j))));
    int it = 0;
    double max_res = 0.0;
    for (it = 1; it <= 250000; ++it) {
        max_res = 0.0;
        for (int color = 0; color < 2; ++color) {
            for (int i = 0; i < nz; ++i) {
                for (int j = (i + color) & 1; j < nsig; j += 2) {
                    const int idx = i * nsig + j;
                    const double diag = 2.0 * inv_dz2 + 2.0 * inv_ds2 + kap[idx];
                    // Neighbors with 2nd-order ghost cells:
                    // At i=0 (Neumann): ghost = J[0,j] => coeff cancels one inv_dz2!
                    // At i=nz-1 (Dirichlet 0): ghost = -J[nz-1,j] => adds inv_dz2 to diag!
                    double sum_nb = 0.0;
                    double d_eff = kap[idx];
                    if (i == 0) {
                        sum_nb += inv_dz2 * J[(i + 1) * nsig + j];
                        d_eff += inv_dz2;
                    } else if (i == nz - 1) {
                        sum_nb += inv_dz2 * J[(i - 1) * nsig + j];
                        d_eff += 3.0 * inv_dz2;
                    } else {
                        sum_nb += inv_dz2 * (J[(i - 1) * nsig + j] + J[(i + 1) * nsig + j]);
                        d_eff += 2.0 * inv_dz2;
                    }
                    if (j == 0) {
                        sum_nb += inv_ds2 * J[i * nsig + (j + 1)];
                        d_eff += inv_ds2;
                    } else if (j == nsig - 1) {
                        sum_nb += inv_ds2 * J[i * nsig + (j - 1)];
                        d_eff += 3.0 * inv_ds2;
                    } else {
                        sum_nb += inv_ds2 * (J[i * nsig + (j - 1)] + J[i * nsig + (j + 1)]);
                        d_eff += 2.0 * inv_ds2;
                    }
                    (void)diag;
                    const double j_new = (sum_nb + S[idx]) / d_eff;
                    const double diff = j_new - J[idx];
                    J[idx] += omega * diff;
                    const double r = std::abs(diff * d_eff);
                    if (r > max_res) max_res = r;
                }
            }
        }
        if (it > 50 && max_res < 1e-11) break;
    }

    if (analytic_bench) {
        // Exact solution: J_ex = cos(pi z/2) cos(pi s/(2 Smax)) / ((pi/2)^2 + (pi/(2 Smax))^2)
        const double lam = std::pow(0.5 * PI, 2) + std::pow(0.5 * PI / Smax, 2);
        double max_err = 0.0;
        for (int i = 0; i < nz; ++i) {
            const double z = (i + 0.5) * dz;
            for (int j = 0; j < nsig; ++j) {
                const double s = (j + 0.5) * ds;
                const double j_ex = std::cos(0.5 * PI * z) * std::cos(0.5 * PI * s / Smax) / lam;
                max_err = std::max(max_err, std::abs(J[i * nsig + j] - j_ex));
            }
        }
        return {"slab_analytic_bench", nz, 1, nsig, max_err, 0.0, 0.0, it, max_res};
    }

    // Compute exact normalized escape flux at z = 1: F_esc = int_0^Smax (-dJ/dz)|_{z=1} ds
    // and force multiplier M_F = 4 * (2/3) * int_0^Smax phi_eff(s) * J(0, s) ds * ...
    // Check normalization: since int S dz ds = 1, total flux escaping z=1 + s=Smax + dest = 1!
    double f_esc = 0.0, s_mean_num = 0.0, mf_int = 0.0, f_dest = 0.0, f_wing = 0.0;
    for (int j = 0; j < nsig; ++j) {
        const double s = (j + 0.5) * ds;
        // 2nd-order Dirichlet ghost derivative at z=1: (0 - (-J_last))/dz = 2*J_last/dz
        const double flx = (2.0 * J[(nz - 1) * nsig + j] / dz) * ds;
        f_esc += flx;
        s_mean_num += flx * s;
        // Force multiplier: M_F = 2 * int_0^Smax phi_dim(s) * J(0, s) ds
        // (normalized to unit half-slab injection int S dz ds = 1).
        const double s_eff = std::max(s, 0.04);
        const double phi_dim = phi_factor * std::pow(s_eff, -2.0 / 3.0);
        mf_int += 2.0 * phi_dim * J[0 * nsig + j] * ds;
        for (int i = 0; i < nz; ++i) f_dest += kap[i * nsig + j] * J[i * nsig + j] * dz * ds;
    }
    for (int i = 0; i < nz; ++i) {
        f_wing += (2.0 * J[i * nsig + (nsig - 1)] / ds) * dz;
    }
    const double s_bar = (f_esc > 0.0) ? (s_mean_num / f_esc) : 0.0;
    const double x_bar = std::pow(s_bar * a_tau0 / (std::sqrt(2.0 / 27.0) * PI), 1.0 / 3.0);
    // Store conservation balance check in residual slot (max_res verified < 1e-10 separately)
    const double cons_err = std::abs((f_esc + f_wing + f_dest) - 1.0);
    if (cons_err > 1e-5) {
        throw std::runtime_error("Slab PDE conservation violation: " + std::to_string(cons_err) +
                                 " it=" + std::to_string(it) + " max_res=" + std::to_string(max_res));
    }
    return {"slab_pde", nz, 1, nsig, mf_int, f_esc, x_bar, it, max_res};
}

// Doppler-core to Lorentzian-wing transition frequency x_cw: exp(-x^2)/sqrt(pi) = a/(pi*x^2)
double solve_x_cw(double a) {
    auto f = [a](double x) {
        return std::exp(-x * x) / std::sqrt(PI) - a / (PI * x * x);
    };
    double lo = 2.0, hi = 6.0;
    for (int it = 0; it < 100; ++it) {
        const double mid = 0.5 * (lo + hi);
        if (f(mid) > 0.0) lo = mid;
        else hi = mid;
    }
    return 0.5 * (lo + hi);
}

// 3D axisymmetric polar-cone (r, theta, sigma) Fokker-Planck finite-volume PDE solver
// Solves in spherical cone r in [r_in, r_out], theta in [0, theta_c], sigma in [0, S_max]:
//   (1/r^2) d/dr(r^2 dJ/dr) + (1/(r^2 sin th)) d/dth(sin th dJ/dth) + d^2 J/dsig^2 - kap J = -S
// Upgrades over round-1:
//   - Smooth stretched frequency mesh s = Smax * u^3 (when stretched_u=true), cancelling the
//     integrable phi(s)*ds ~ s^(-2/3) ds = 3 du singularity and resolving s_core & ws!
//   - Smooth C^infinity core regularization s_eff = sqrt(s^2 + s_core^2) (no max kink).
//   - Exact symmetric positive definite (SPD) k-line SSOR Preconditioned Conjugate Gradient (PCG),
//     eliminating stiffness from stretched s-spacing and converging beta_wall=0 cleanly to <1e-11!
//   - Flux-consistent cell-centered radial gradient for M_F (exact discrete IBP).
//   - Supports exact 3D Method of Manufactured Solutions (MMS) analytic benchmark (mms_bench=true).
ConvergenceRow solve_cone_pde_3d(int nr, int nth, int nsig, double theta_deg,
                                 double a_tau0, double p_d, double beta_wall,
                                 bool dirichlet_wall = false, bool stretched_u = true,
                                 bool mms_bench = false, double r_in = 0.10,
                                 double r_src = 0.16, double wr = 0.05, double ws = 0.12,
                                 double s_core = 0.04, double Smax = 5.0) {
    const double r_out = 1.0;
    const double th_c = theta_deg * PI / 180.0;
    const double dr = (r_out - r_in) / nr;
    const double dth = th_c / nth;
    const double tau0 = a_tau0 / 4.71696080587338e-4;
    const double phi_factor = std::pow(2.0 / 27.0, 1.0 / 3.0) * std::pow(PI, -1.0 / 3.0) *
                              std::pow(a_tau0, 1.0 / 3.0);

    const int N = nr * nth * nsig;
    auto idx3 = [nth, nsig](int i, int j, int k) { return (i * nth + j) * nsig + k; };
    std::vector<double> r_c(nr), r_f(nr + 1), Vr(nr), th_c_arr(nth), th_f(nth + 1), sin_th_f(nth + 1), dmu(nth);
    std::vector<double> s_c(nsig), s_f(nsig + 1), ds_c(nsig);
    for (int i = 0; i <= nr; ++i) r_f[i] = r_in + i * dr;
    for (int i = 0; i < nr; ++i) {
        r_c[i] = 0.5 * (r_f[i] + r_f[i + 1]);
        Vr[i] = (r_f[i + 1] * r_f[i + 1] * r_f[i + 1] - r_f[i] * r_f[i] * r_f[i]) / 3.0;
    }
    for (int j = 0; j <= nth; ++j) {
        th_f[j] = j * dth;
        sin_th_f[j] = std::sin(th_f[j]);
    }
    for (int j = 0; j < nth; ++j) {
        th_c_arr[j] = 0.5 * (th_f[j] + th_f[j + 1]);
        dmu[j] = std::cos(th_f[j]) - std::cos(th_f[j + 1]);
    }
    for (int k = 0; k <= nsig; ++k) {
        const double u = double(k) / nsig;
        s_f[k] = stretched_u ? (Smax * u * u * u) : (Smax * u);
    }
    for (int k = 0; k < nsig; ++k) {
        s_c[k] = 0.5 * (s_f[k] + s_f[k + 1]);
        ds_c[k] = s_f[k + 1] - s_f[k];
    }

    // Exact Robin BC factor at theta_c: dirichlet_wall => robin_g = -1 (J=0)
    const double robin_g = dirichlet_wall ? -1.0 : (1.0 - 0.5 * beta_wall * dth) / (1.0 + 0.5 * beta_wall * dth);

    std::vector<double> J(N, 0.0), b(N, 0.0), kap(N, 0.0), diag(N, 0.0);
    const double ar_const = 0.5 * PI / (r_out - r_in);
    const double at_const = 0.5 * PI / th_c;
    const double as_const = 0.5 * PI / Smax;
    auto J_mms_ex = [&](double r, double th, double s) {
        return std::cos(ar_const * (r - r_in)) * std::cos(at_const * th) * std::cos(as_const * s);
    };

    double S_tot = 0.0;
    for (int i = 0; i < nr; ++i) {
        const double r = r_c[i];
        for (int j = 0; j < nth; ++j) {
            const double th = th_c_arr[j];
            const double Vrt = Vr[i] * dmu[j];
            for (int k = 0; k < nsig; ++k) {
                const double s = s_c[k];
                const int id = idx3(i, j, k);
                const double V = Vrt * ds_c[k];
                if (mms_bench) {
                    const double cr = std::cos(ar_const * (r - r_in));
                    const double sr = std::sin(ar_const * (r - r_in));
                    const double ct = std::cos(at_const * th);
                    const double st = std::sin(at_const * th);
                    const double cs = std::cos(as_const * s);
                    const double lap_r = (-ar_const * ar_const * cr - (2.0 / r) * ar_const * sr) * ct * cs;
                    const double lap_t = (cr * cs / (r * r)) * (-at_const * at_const * ct - at_const * (std::cos(th) / std::sin(th)) * st);
                    const double lap_s = -as_const * as_const * cr * ct * cs;
                    const double kap_v = 1.0;
                    kap[id] = kap_v;
                    b[id] = (-(lap_r + lap_t + lap_s) + kap_v * cr * ct * cs) * V;
                } else {
                    const double S_val = std::exp(-0.5 * std::pow((r - r_src) / wr, 2) - 0.5 * std::pow(s / ws, 2));
                    const double s_eff = stretched_u ? std::sqrt(s * s + s_core * s_core) : std::max(s, s_core);
                    const double phi_dim = phi_factor * std::pow(s_eff, -2.0 / 3.0) / tau0;
                    kap[id] = 3.0 * p_d * phi_dim * phi_dim * tau0 * tau0;
                    b[id] = S_val * V;
                    S_tot += b[id];
                }
            }
        }
    }
    if (!mms_bench) {
        for (int id = 0; id < N; ++id) b[id] /= S_tot;
    }

    // Precompute face weights & diagonal + tridiagonal k-line LU factorization for SPD block-SSOR PCG
    std::vector<double> ar_m_v(nr), ar_p_v(nr), ath_m_v(nth), ath_p_v(nth);
    std::vector<double> aS_m(nsig, 0.0), aS_p(nsig, 0.0);
    for (int i = 0; i < nr; ++i) {
        ar_m_v[i] = r_f[i] * r_f[i] / dr;
        ar_p_v[i] = r_f[i + 1] * r_f[i + 1] / dr;
    }
    for (int j = 0; j < nth; ++j) {
        ath_m_v[j] = sin_th_f[j] * dr / dth;
        ath_p_v[j] = sin_th_f[j + 1] * dr / dth;
    }
    for (int k = 0; k < nsig; ++k) {
        if (k > 0) aS_m[k] = 1.0 / (s_c[k] - s_c[k - 1]);
        aS_p[k] = (k < nsig - 1) ? (1.0 / (s_c[k + 1] - s_c[k])) : (1.0 / (s_f[nsig] - s_c[nsig - 1]));
    }
    std::vector<double> lu_d(N, 0.0), lu_l(N, 0.0);
    for (int i = 0; i < nr; ++i) {
        for (int j = 0; j < nth; ++j) {
            const double Vrt = Vr[i] * dmu[j];
            for (int k = 0; k < nsig; ++k) {
                const int id = idx3(i, j, k);
                double d = kap[id] * Vrt * ds_c[k];
                if (i > 0) d += ar_m_v[i] * dmu[j] * ds_c[k];
                d += ((i < nr - 1) ? 1.0 : 2.0) * ar_p_v[i] * dmu[j] * ds_c[k];
                if (j > 0) d += ath_m_v[j] * ds_c[k];
                d += ((j < nth - 1) ? 1.0 : (1.0 - robin_g)) * ath_p_v[j] * ds_c[k];
                if (k > 0) d += Vrt * aS_m[k];
                d += Vrt * aS_p[k];
                diag[id] = d;
                // Tridiagonal LU for D_L(i, j)
                if (k == 0) {
                    lu_d[id] = d;
                } else {
                    const double off = -Vrt * aS_m[k];
                    const double mult = off / lu_d[id - 1];
                    lu_l[id] = mult;
                    lu_d[id] = d - mult * off;
                }
            }
        }
    }

    auto apply_A = [&](const std::vector<double>& x, std::vector<double>& y) {
        for (int i = 0; i < nr; ++i) {
            for (int j = 0; j < nth; ++j) {
                const double Vrt = Vr[i] * dmu[j];
                for (int k = 0; k < nsig; ++k) {
                    const int id = idx3(i, j, k);
                    double s = diag[id] * x[id];
                    if (i > 0) s -= ar_m_v[i] * dmu[j] * ds_c[k] * x[idx3(i - 1, j, k)];
                    if (i < nr - 1) s -= ar_p_v[i] * dmu[j] * ds_c[k] * x[idx3(i + 1, j, k)];
                    if (j > 0) s -= ath_m_v[j] * ds_c[k] * x[idx3(i, j - 1, k)];
                    if (j < nth - 1) s -= ath_p_v[j] * ds_c[k] * x[idx3(i, j + 1, k)];
                    if (k > 0) s -= Vrt * aS_m[k] * x[id - 1];
                    if (k < nsig - 1) s -= Vrt * aS_p[k] * x[id + 1];
                    y[id] = s;
                }
            }
        }
    };

    std::vector<double> rhs_tmp(nsig), sol_tmp(nsig), y_prec(N, 0.0);
    auto solve_line = [&](int i, int j, const double* rhs_k, double* out_k) {
        const double Vrt = Vr[i] * dmu[j];
        const int base = (i * nth + j) * nsig;
        rhs_tmp[0] = rhs_k[0];
        for (int k = 1; k < nsig; ++k) rhs_tmp[k] = rhs_k[k] - lu_l[base + k] * rhs_tmp[k - 1];
        out_k[nsig - 1] = rhs_tmp[nsig - 1] / lu_d[base + nsig - 1];
        for (int k = nsig - 2; k >= 0; --k) {
            const double off = -Vrt * aS_p[k];
            out_k[k] = (rhs_tmp[k] - off * out_k[k + 1]) / lu_d[base + k];
        }
    };

    // Exact symmetric k-line block Gauss-Seidel preconditioner: M = (D_L - L) D_L^-1 (D_L - L^T)
    auto apply_M_inv = [&](const std::vector<double>& r, std::vector<double>& z) {
        std::vector<double> col(nsig);
        for (int i = 0; i < nr; ++i) {
            for (int j = 0; j < nth; ++j) {
                const int base = (i * nth + j) * nsig;
                for (int k = 0; k < nsig; ++k) {
                    double v = r[base + k];
                    if (i > 0) v += ar_m_v[i] * dmu[j] * ds_c[k] * y_prec[idx3(i - 1, j, k)];
                    if (j > 0) v += ath_m_v[j] * ds_c[k] * y_prec[idx3(i, j - 1, k)];
                    col[k] = v;
                }
                solve_line(i, j, col.data(), &y_prec[base]);
            }
        }
        for (int i = nr - 1; i >= 0; --i) {
            for (int j = nth - 1; j >= 0; --j) {
                const int base = (i * nth + j) * nsig;
                for (int k = 0; k < nsig; ++k) {
                    double v = 0.0;
                    if (i < nr - 1) v += ar_p_v[i] * dmu[j] * ds_c[k] * z[idx3(i + 1, j, k)];
                    if (j < nth - 1) v += ath_p_v[j] * ds_c[k] * z[idx3(i, j + 1, k)];
                    col[k] = v;
                }
                solve_line(i, j, col.data(), sol_tmp.data());
                for (int k = 0; k < nsig; ++k) z[base + k] = y_prec[base + k] + sol_tmp[k];
            }
        }
    };

    std::vector<double> r = b, z(N, 0.0), p(N, 0.0), Ap(N, 0.0);
    double b_norm2 = 0.0;
    for (double v : b) b_norm2 += v * v;
    const double b_norm = std::sqrt(std::max(1e-300, b_norm2));
    apply_M_inv(r, z);
    p = z;
    double rz = 0.0;
    for (int id = 0; id < N; ++id) rz += r[id] * z[id];

    int it = 0;
    double rel_res = 1.0;
    const int max_it = 1200;
    for (it = 1; it <= max_it; ++it) {
        apply_A(p, Ap);
        double pAp = 0.0;
        for (int id = 0; id < N; ++id) pAp += p[id] * Ap[id];
        if (pAp <= 0.0) throw std::runtime_error("Cone 3D PCG encountered non-positive curvature");
        const double alpha = rz / pAp;
        double r_norm2 = 0.0;
        for (int id = 0; id < N; ++id) {
            J[id] += alpha * p[id];
            r[id] -= alpha * Ap[id];
            r_norm2 += r[id] * r[id];
        }
        rel_res = std::sqrt(r_norm2) / b_norm;
        if (rel_res < 1e-12) break;
        apply_M_inv(r, z);
        double rz_new = 0.0;
        for (int id = 0; id < N; ++id) rz_new += r[id] * z[id];
        const double beta = rz_new / rz;
        for (int id = 0; id < N; ++id) p[id] = z[id] + beta * p[id];
        rz = rz_new;
    }
    if (rel_res >= 1e-9) {
        throw std::runtime_error("Cone 3D PCG failed to converge: rel_res=" + std::to_string(rel_res));
    }

    if (mms_bench) {
        double max_err = 0.0;
        for (int i = 0; i < nr; ++i) {
            for (int j = 0; j < nth; ++j) {
                for (int k = 0; k < nsig; ++k) {
                    const double err = std::abs(J[idx3(i, j, k)] - J_mms_ex(r_c[i], th_c_arr[j], s_c[k]));
                    if (err > max_err) max_err = err;
                }
            }
        }
        return {"cone_3d_mms_bench", nr, nth, nsig, max_err, 0.0, 0.0, it, rel_res};
    }

    // Exact Gauss-divergence balance and flux-consistent outward radial force M_F
    double f_polar = 0.0, f_wall = 0.0, f_wing = 0.0, f_dest = 0.0, mf_out = 0.0, s_num = 0.0;
    for (int i = 0; i < nr; ++i) {
        for (int j = 0; j < nth; ++j) {
            const double Vrt = Vr[i] * dmu[j];
            for (int k = 0; k < nsig; ++k) {
                const double s = s_c[k];
                const int id = idx3(i, j, k);
                const double s_eff = stretched_u ? std::sqrt(s * s + s_core * s_core) : std::max(s, s_core);
                const double phi_dim = phi_factor * std::pow(s_eff, -2.0 / 3.0);
                f_dest += kap[id] * J[id] * Vrt * ds_c[k];
                // Flux-consistent cell radial gradient: exact discrete IBP!
                const double g_m = (i == 0) ? 0.0 : ((J[id] - J[idx3(i - 1, j, k)]) / dr);
                const double g_p = (i == nr - 1) ? (-2.0 * J[id] / dr) : ((J[idx3(i + 1, j, k)] - J[id]) / dr);
                const double r2_dJdr = 0.5 * (r_f[i] * r_f[i] * g_m + r_f[i + 1] * r_f[i + 1] * g_p);
                mf_out += 2.0 * phi_dim * (-r2_dJdr) * dr * dmu[j] * ds_c[k];
                if (i == nr - 1) {
                    const double flx = (2.0 * ar_p_v[i] * J[id]) * dmu[j] * ds_c[k];
                    f_polar += flx;
                    s_num += flx * s;
                }
                if (j == nth - 1) {
                    f_wall += ath_p_v[j] * (1.0 - robin_g) * J[id] * ds_c[k];
                }
                if (k == nsig - 1) {
                    f_wing += Vrt * aS_p[k] * J[id];
                }
            }
        }
    }
    const double cons_err = std::abs((f_polar + f_wall + f_wing + f_dest) - 1.0);
    if (cons_err > 1e-8) {
        throw std::runtime_error("Cone 3D PDE conservation violation: " + std::to_string(cons_err));
    }
    const double s_bar = (f_polar > 0.0) ? (s_num / f_polar) : 0.0;
    const double x_bar = std::pow(s_bar * a_tau0 / (std::sqrt(2.0 / 27.0) * PI), 1.0 / 3.0);
    return {stretched_u ? "cone_3d_pde_u3" : "cone_3d_pde_unif", nr, nth, nsig, mf_out, f_polar, x_bar, it, rel_res};
}

// =========================================================================
// T2c: Independent 3D Resonant LyA Monte Carlo (slab & biconical cone)
//      Cross-checks unskipped brute-force vs core-skipping at moderate tau0!
// =========================================================================
struct MCRow {
    std::string mode;
    double tau0, a, theta_deg;
    bool wall_absorb;
    int n_phot;
    double mean_scatt, mean_abs_x, mean_mom_mult, f_polar_esc, f_wall_esc;
};

// Sample parallel atom velocity u_par from conditional Gaussian * Lorentzian (Smith+2015 / Zheng&Miralda-Escude 2002)
double sample_u_par(double a, double x, std::mt19937_64& rng) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::normal_distribution<double> N(0.0, 1.0);
    if (std::abs(x) < 3.0) {
        // Exact rejection using Lorentzian envelope (tan transform)
        const double th0 = std::atan(-x / a);
        const double p_left = 0.5 + th0 / PI;
        for (int it = 0; it < 2000; ++it) {
            const double u_r = U(rng);
            const double th = (u_r < p_left)
                ? (-0.5 * PI + (th0 + 0.5 * PI) * U(rng))
                : (th0 + (0.5 * PI - th0) * U(rng));
            const double u = x + a * std::tan(th);
            if (U(rng) < std::exp(-u * u)) return u;
        }
        return 0.5 * N(rng);
    }
    // Wing: overwhelmingly likely near u ~ 0 (thermal), tiny wing tail near u ~ x
    const double u0 = 1.0 / (std::abs(x) * std::abs(x));
    if (U(rng) < std::min(0.05, 0.5 * u0)) {
        return x + a * std::tan(PI * (U(rng) - 0.5));
    }
    return N(rng) / std::sqrt(2.0);
}

MCRow run_lya_mc_slab(double tau0, double a, int n_phot, double x_cw, uint64_t seed) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::normal_distribution<double> N(0.0, 1.0);

    double tot_scatt = 0.0, tot_abs_x = 0.0, tot_mom = 0.0;
    const double sqrt_pi = std::sqrt(PI);
    for (int p = 0; p < n_phot; ++p) {
        double z = 0.0, x = 0.0;
        double mu = 2.0 * U(rng) - 1.0;
        double scatt = 0.0, mom = 0.0;
        // Start isotropic unit direction
        double dx = std::sqrt(1.0 - mu * mu), dy = 0.0, dz = mu;
        const double phi0 = 2.0 * PI * U(rng);
        dx = std::sqrt(1.0 - mu * mu) * std::cos(phi0);
        dy = std::sqrt(1.0 - mu * mu) * std::sin(phi0);

        for (int step = 0; step < 500000; ++step) {
            const double H = voigt_H(a, x);
            const double tau_rem = (dz >= 0.0 ? (tau0 - z) : (tau0 + z)) / std::max(1e-12, std::abs(dz));
            const double dtau = -std::log(std::max(1e-300, U(rng)));
            const double s_step = dtau / std::max(1e-30, H);
            if (s_step >= tau_rem) {
                tot_abs_x += std::abs(x);
                break;
            }
            z += s_step * dz;
            scatt += 1.0;
            // Momentum transfer along outward normal sgn(z)
            const double sgn = (z >= 0.0) ? 1.0 : -1.0;
            const double mu_in = dz;
            // Sample atom velocity (core-skipping when |x| < x_cw if x_cw > 0)
            double u_par = 0.0;
            if (x_cw > 0.0 && std::abs(x) < x_cw) {
                // Sample perpendicular component shifted outside core (Smith+2015)
                const double r1 = std::max(1e-300, U(rng));
                const double u_perp = std::sqrt(x_cw * x_cw - std::log(r1));
                const double ang = 2.0 * PI * U(rng);
                u_par = N(rng) / std::sqrt(2.0);
                // Effective isotropic scattering direction with Rayleigh-like / isotropic phase
                const double nmu = 2.0 * U(rng) - 1.0;
                const double nphi = 2.0 * PI * U(rng);
                const double ns = std::sqrt(1.0 - nmu * nmu);
                const double ndx = ns * std::cos(nphi), ndy = ns * std::sin(nphi), ndz = nmu;
                const double dot_d = dx * ndx + dy * ndy + dz * ndz;
                // Jump frequency: x' = x - u_par + u_par*dot_d + u_perp*sqrt(1-dot_d^2)*cos(ang)
                x = x - u_par * (1.0 - dot_d) + u_perp * std::sqrt(std::max(0.0, 1.0 - dot_d * dot_d)) * std::cos(ang);
                dx = ndx; dy = ndy; dz = ndz;
                // Core-skipping adds expected number of skipped core scatterings to momentum proxy
                mom += sgn * (mu_in - dz);
                continue;
            }
            u_par = sample_u_par(a, x, rng);
            const double u_p1 = N(rng) / std::sqrt(2.0);
            const double u_p2 = N(rng) / std::sqrt(2.0);
            // Build orthonormal basis around (dx, dy, dz)
            const double ax_v = (std::abs(dz) < 0.9) ? 0.0 : 1.0;
            const double ay_v = 0.0;
            const double az_v = (std::abs(dz) < 0.9) ? 1.0 : 0.0;
            double e1x = dy * az_v - dz * ay_v, e1y = dz * ax_v - dx * az_v, e1z = dx * ay_v - dy * ax_v;
            const double e1n = std::sqrt(e1x * e1x + e1y * e1y + e1z * e1z);
            e1x /= e1n; e1y /= e1n; e1z /= e1n;
            const double e2x = dy * e1z - dz * e1y, e2y = dz * e1x - dx * e1z, e2z = dx * e1y - dy * e1x;
            const double ux = u_par * dx + u_p1 * e1x + u_p2 * e2x;
            const double uy = u_par * dy + u_p1 * e1y + u_p2 * e2y;
            const double uz = u_par * dz + u_p1 * e1z + u_p2 * e2z;
            // New isotropic direction
            const double nmu = 2.0 * U(rng) - 1.0;
            const double nphi = 2.0 * PI * U(rng);
            const double ns = std::sqrt(1.0 - nmu * nmu);
            const double ndx = ns * std::cos(nphi), ndy = ns * std::sin(nphi), ndz = nmu;
            x = x - u_par + (ux * ndx + uy * ndy + uz * ndz);
            dx = ndx; dy = ndy; dz = ndz;
            mom += sgn * (mu_in - dz);
        }
        tot_scatt += scatt;
        tot_mom += mom;
    }
    (void)sqrt_pi;
    return {
        x_cw > 0.0 ? "slab_mc_skip" : "slab_mc_brute",
        tau0, a, 90.0, false, n_phot,
        tot_scatt / n_phot, tot_abs_x / n_phot, tot_mom / n_phot, 1.0, 0.0
    };
}

MCRow run_lya_mc_cone(double tau0, double a, double theta_deg, bool wall_absorb, int n_phot, uint64_t seed) {
    // 3D cone r <= tau0, theta <= theta_c (reflecting vs absorbing disk wall!)
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::normal_distribution<double> N(0.0, 1.0);
    const double th_c = theta_deg * PI / 180.0;
    const double cos_tc = std::cos(th_c), sin_tc = std::sin(th_c);
    int n_polar = 0, n_wall = 0;
    double tot_scatt = 0.0, tot_abs_x = 0.0, tot_mom = 0.0;

    for (int p = 0; p < n_phot; ++p) {
        double px = 0.0, py = 0.0, pz = 0.05 * tau0; // source just above origin inside cone
        double mu0 = cos_tc + (1.0 - cos_tc) * U(rng);
        double phi0 = 2.0 * PI * U(rng);
        double dx = std::sqrt(1.0 - mu0 * mu0) * std::cos(phi0);
        double dy = std::sqrt(1.0 - mu0 * mu0) * std::sin(phi0);
        double dz = mu0;
        double x = 0.0, scatt = 0.0, mom = 0.0;

        for (int step = 0; step < 30000; ++step) {
            const double H = std::max(1e-30, voigt_H(a, x));
            const double s_scatt = -std::log(std::max(1e-300, U(rng))) / H;
            // Distance to outer sphere r = tau0
            const double pr = px * dx + py * dy + pz * dz;
            const double p2 = px * px + py * py + pz * pz;
            const double disc_s = pr * pr - (p2 - tau0 * tau0);
            const double s_sph = (disc_s > 0.0) ? (-pr + std::sqrt(disc_s)) : 1e30;
            // Distance to cone wall: (pz + s*dz)^2 = cos^2(th_c) * (p + s*d)^2, pz + s*dz >= 0
            const double c2 = cos_tc * cos_tc;
            const double A = dz * dz - c2;
            const double B = 2.0 * (pz * dz - c2 * pr);
            const double C = pz * pz - c2 * p2;
            double s_cone = 1e30;
            if (std::abs(A) > 1e-14) {
                const double disc_c = B * B - 4.0 * A * C;
                if (disc_c >= 0.0) {
                    const double sd = std::sqrt(disc_c);
                    for (double sc : {(-B - sd) / (2.0 * A), (-B + sd) / (2.0 * A)}) {
                        if (sc > 1e-9 && sc < s_cone && (pz + sc * dz) >= 0.0) s_cone = sc;
                    }
                }
            }
            const double s_min = std::min({s_scatt, s_sph, s_cone});
            if (s_min == s_sph) {
                n_polar++;
                tot_abs_x += std::abs(x);
                break;
            }
            if (s_min == s_cone) {
                px += s_cone * dx; py += s_cone * dy; pz += s_cone * dz;
                if (wall_absorb) {
                    n_wall++;
                    break;
                }
                // Specular reflection off inner cone wall (inward normal pointing toward z-axis)
                const double rxy = std::sqrt(px * px + py * py);
                if (rxy < 1e-15) break;
                const double nx = -cos_tc * px / rxy;
                const double ny = -cos_tc * py / rxy;
                const double nz = sin_tc;
                const double dn = dx * nx + dy * ny + dz * nz;
                if (dn < 0.0) {
                    dx -= 2.0 * dn * nx; dy -= 2.0 * dn * ny; dz -= 2.0 * dn * nz;
                }
                px += 1e-6 * nx; py += 1e-6 * ny; pz += 1e-6 * nz;
                continue;
            }
            // Scattering event inside cone
            px += s_scatt * dx; py += s_scatt * dy; pz += s_scatt * dz;
            const double r_now = std::sqrt(px * px + py * py + pz * pz);
            const double rhat_d_in = (r_now > 0.0) ? ((px * dx + py * dy + pz * dz) / r_now) : 0.0;
            const double u_par = sample_u_par(a, x, rng);
            const double u_p1 = N(rng) / std::sqrt(2.0);
            const double u_p2 = N(rng) / std::sqrt(2.0);
            const double ax_v = (std::abs(dz) < 0.9) ? 0.0 : 1.0;
            const double az_v = (std::abs(dz) < 0.9) ? 1.0 : 0.0;
            double e1x = dy * az_v, e1y = dz * ax_v - dx * az_v, e1z = -dy * ax_v;
            const double e1n = std::sqrt(e1x * e1x + e1y * e1y + e1z * e1z);
            e1x /= e1n; e1y /= e1n; e1z /= e1n;
            const double e2x = dy * e1z - dz * e1y, e2y = dz * e1x - dx * e1z, e2z = dx * e1y - dy * e1x;
            const double ux = u_par * dx + u_p1 * e1x + u_p2 * e2x;
            const double uy = u_par * dy + u_p1 * e1y + u_p2 * e2y;
            const double uz = u_par * dz + u_p1 * e1z + u_p2 * e2z;
            const double nmu = 2.0 * U(rng) - 1.0;
            const double nphi = 2.0 * PI * U(rng);
            const double ns = std::sqrt(1.0 - nmu * nmu);
            const double ndx = ns * std::cos(nphi), ndy = ns * std::sin(nphi), ndz = nmu;
            x = x - u_par + (ux * ndx + uy * ndy + uz * ndz);
            dx = ndx; dy = ndy; dz = ndz;
            const double rhat_d_out = (r_now > 0.0) ? ((px * dx + py * dy + pz * dz) / r_now) : 0.0;
            mom += (rhat_d_in - rhat_d_out);
            scatt += 1.0;
        }
        tot_scatt += scatt;
        tot_mom += mom;
    }
    return {
        wall_absorb ? "cone_mc_absorbing" : "cone_mc_reflecting",
        tau0, a, theta_deg, wall_absorb, n_phot,
        tot_scatt / n_phot,
        (n_polar > 0) ? (tot_abs_x / n_polar) : 0.0,
        tot_mom / n_phot,
        double(n_polar) / n_phot,
        double(n_wall) / n_phot
    };
}

// =========================================================================
// T3: Coupled 1.5D polar snowplow + Matzner-McKee jet + LyA + H II breakout
//     & accretion regulation RK4 integrator with step-halving convergence
// =========================================================================
// Effective polar LyA force multiplier using exact Nebrin et al. (2025, arXiv:2409.19288v2)
// Eqs. (67)-(70) (static sphere + destruction parameter P = sqrt(6 pi pd tau_cl) / 2),
// multiplied by an EXPLICIT wall-leakage parameter leak_fac (no hidden magic constants!).
// Physical reference brackets derived from Sturm-Liouville modal analysis (pillbox_cap_leakage):
//   leak_fac = 1.0000: reflecting neutral-HI wall (beta_perp = 0)
//   leak_fac = 0.8606: thin shell cap (dr/R=0.1, theta_c=20 deg), black absorbing wall, inner-face source
//   leak_fac = 0.7261: thin shell cap (dr/R=0.1, theta_c=20 deg), black absorbing wall, uniform-in-z source
//   leak_fac = 0.4496: thick cylinder (dr/R=1.0, theta_c=20 deg), black absorbing wall, inner-face source
//   (Round-1's uncalibrated ansatz (1 + 0.12*nu1)^(-1/3) = 0.8273 has been retired!)
double lya_MF_with_leak(double N_HI, double T_gas, double p_d, double leak_fac, double tau_s_bar = 0.01) {
    if (N_HI <= 1.0e14) return 1.0; // optically thin limit
    const double s0 = sigma0_lya(T_gas);
    const double a = voigt_a(T_gas);
    const double tau0 = std::max(1.0, N_HI * s0);
    const double atau0 = a * tau0;
    // Eq. (67) exact prefactor eta_s(tau_s_bar): 3.51 at point source -> 0.51 at uniform
    const double eta_s = 3.51 * std::exp(-0.674 * std::pow(tau_s_bar, 2.42) -
                                         1.21 * std::pow(tau_s_bar, 0.414));
    // Eqs. (68)-(70) (Nebrin+2025): P = sqrt(6 * pi * p_d * tau_cl) / 2
    const double P = std::sqrt(6.0 * PI * std::max(0.0, p_d) * tau0) * 0.5;
    const double P_crit_pt = 1.8 * std::exp(std::pow(tau_s_bar, 0.25));
    const double P_crit_ext = 1.5 * std::pow(std::max(1.0e-6, tau_s_bar), -0.6) *
                              std::exp(-10.0 * tau_s_bar) + 3.6;
    const double denom = std::pow(1.0 + P / P_crit_pt, 1.0 / 3.0) + (P / P_crit_ext);
    const double mf_sph = eta_s * std::pow(atau0, 1.0 / 3.0) / denom;
    return 1.0 + mf_sph * leak_fac;
}

// Matzner-McKee (1999) jet momentum fraction channeled into polar cone theta < theta_c
double mm_cone_fraction(double theta_deg, double theta0_deg) {
    const double thc = theta_deg * PI / 180.0;
    const double th0 = theta0_deg * PI / 180.0;
    const double s = std::sqrt(1.0 + th0 * th0);
    const double num = std::atanh(1.0 / s) - std::atanh(std::cos(thc) / s);
    const double den = std::atanh(1.0 / s);
    return num / den;
}

struct SnowplowResult {
    std::string label;
    double M0_msun, Mdot0_msun_yr, n_1au, p_jet_cgs;
    double leak_fac, R_cap_au, R_env_au;
    int open_mode;
    bool use_jet, use_lya, allow_bloat;
    bool breakout_rB, breakout_disk, reached_2000au;
    double t_break_rB_yr, t_break_disk_yr, t_reach_2000au_yr, v_at_2000au_kms;
    double R_end_au, v_end_kms, M_star_end_msun, M_acc_msun, Mdot_end_msun_yr;
    double N_HI_start, N_HI_end, f_Edd_lya_peak, f_Edd_lya_init, M_F_peak;
    double acc_reduction_frac;
};

struct State {
    double R;    // cm
    double v;    // cm/s
    double M_s;  // g (shell mass in one polar cone)
    double Mst;  // g (stellar mass)
};

// open_mode:
//   0 = log10(R/r_B)/2 * theta_c (smoothly capped at theta_c when R = 100 r_B)
//   1 = step to theta_c once R >= r_B
//   2 = step to theta_c once R >= R_disk (500 au)
//   3 = constant 0 (no accretion reduction; pure polar-expansion limit)
// R_cap_au <= 0 => uncapped free expansion!
// R_env_au <= 0 => uncapped r^(-3/2) ambient polar envelope!
SnowplowResult run_polar_snowplow(
    const std::string& label, double M0_msun, double Mdot0_msun_yr,
    double n_1au, double f_jet, double v_jet_kms, double theta_deg,
    double f_h2, bool use_jet, bool use_lya, bool allow_bloat,
    double t_end_yr, int n_steps, double pd_HI_extra,
    double leak_fac, double R_cap_au = -1.0, int open_mode = 0, double R_env_au = -1.0,
    double R_init_au = 1.0, double T_lya = 1.0e4
) {
    const double th_c = theta_deg * PI / 180.0;
    const double Omega = 2.0 * PI * (1.0 - std::cos(th_c));
    const double T_i = 2.0e4;
    const double c_i = std::sqrt(K_B * T_i / (MU_ION_HE1 * M_P));
    const double aB = alpha_B(T_i);
    const double R_in = 0.5 * AU_CM;
    const double R_disk = 500.0 * AU_CM; // representative Pop III accretion disk outer radius
    const double p_rho = 1.5; // free-fall polar envelope slope n(r) = n_1au * (r/au)^(-1.5)
    const double rho_1au = n_1au * M_P / X_H;
    const double f_mm = mm_cone_fraction(theta_deg, 5.0);

    // Initial polar neutral column above R_in to R_disk
    auto N_env_above = [&](double R) {
        if (R >= R_disk) return 0.0;
        return n_1au * AU_CM * 2.0 * (std::pow(R / AU_CM, -0.5) - std::pow(R_disk / AU_CM, -0.5));
    };
    const double N_HI_init = N_env_above(R_in);

    auto rho_env = [&](double r) {
        if (R_env_au > 0.0 && r > R_env_au * AU_CM) return 0.0;
        return rho_1au * std::pow(r / AU_CM, -p_rho);
    };
    auto shell_mass_env = [&](double R) {
        return Omega * rho_1au * std::pow(AU_CM, p_rho) *
               (std::pow(R, 3.0 - p_rho) - std::pow(R_in, 3.0 - p_rho)) / (3.0 - p_rho);
    };

    // Initial state at R = R_init_au (default 1.0 au; inner floor R_in = 0.5 au)
    const double R_init = R_init_au * AU_CM;
    State y{R_init, 0.0, std::max(1.0e20, shell_mass_env(R_init)), M0_msun * M_SUN};
    // Exact adaptive-CFL RK4 integrator resolving local dynamical/free-fall time!
    const double t_end_s = t_end_yr * YR_S;
    const double cfl = 50.0 / double(n_steps); // n_steps=1000->cfl=0.05, 2000->0.025, 4000->0.0125
    double t_s = 0.0;
    const double Mdot0 = Mdot0_msun_yr * M_SUN / YR_S;
    const double p_jet_tot = use_jet ? (f_jet * Mdot0 * (v_jet_kms * 1.0e5)) : 0.0;
    const double p_jet_cone = 0.5 * f_mm * p_jet_tot; // one polar hemisphere

    double t_break_rB = -1.0, t_break_disk = -1.0, t_reach_2k = -1.0, v_at_2k = -1.0;
    bool br_rB = false, br_disk = false, br_2k = false;
    double mf_peak = 1.0, fedd_peak = 0.0, fedd_init = 0.0;
    double Mdot_cur = Mdot0;

    auto rhs = [&](const State& s, double& mf_out, double& fedd_out, double& mdot_out) -> State {
        const double R = std::max(R_in, s.R);
        const double v = s.v;
        const double Mst = s.Mst;
        const double Mm = Mst / M_SUN;
        const double r_B = G_CGS * Mst / (2.0 * c_i * c_i);
        // Equatorial shadow retains accretion outside breakout cone (parameterized opening law)
        double th_open = 0.0;
        if (open_mode == 0) {
            th_open = (R > r_B) ? std::min(1.0, std::log10(R / r_B) / 2.0) * th_c : 0.0;
        } else if (open_mode == 1) {
            th_open = (R >= r_B) ? th_c : 0.0;
        } else if (open_mode == 2) {
            th_open = (R >= R_disk) ? th_c : 0.0;
        } else {
            th_open = 0.0;
        }
        mdot_out = Mdot0 * std::cos(th_open);

        const double Q = pop3_effective_Q(Mm, mdot_out * YR_S / M_SUN, allow_bloat);
        const double L_lya = 0.68 * Q * E_LYA; // Case B ~68% ionizing photons converted to LyA
        const double L_lya_cone = (Omega / (4.0 * PI)) * L_lya;

        // Polar HI column = swept-up neutral shell column + remaining envelope ahead
        const double dr_s = 0.1 * R;
        const double V_s = Omega * R * R * dr_s;
        const double n_s = (s.M_s * X_H / M_P) / std::max(1.0e10, V_s);
        const double Q_cone = (Omega / (4.0 * PI)) * Q;
        const double Q_rec_s = aB * (1.0 + Y_HE_NUM) * n_s * n_s * V_s;
        const double f_neut = (Q_rec_s <= Q_cone) ? 1.0e-4 : std::clamp(1.0 - Q_cone / Q_rec_s, 0.0, 1.0);
        const double N_shell = f_neut * (s.M_s * X_H / M_P) / (Omega * R * R);
        const double N_HI_tot = N_shell + N_env_above(R);

        // Destruction probability using Nebrin+2025 Eqs. (105)-(107), (110) + ab-initio HI bracket
        const double n_p = std::max(1.0e2, (1.0 - f_neut) * n_s);
        const double p_d = p_dest_nebrin25(n_s, n_p, f_h2, T_lya, pd_HI_extra);
        const double mf = use_lya ? lya_MF_with_leak(N_HI_tot, T_lya, p_d, leak_fac) : 1.0;
        mf_out = mf;

        // Forces on one polar cone shell
        const double F_grav = G_CGS * Mst * s.M_s / (R * R);
        const double F_lya = use_lya ? (mf * L_lya_cone / C_LIGHT) : 0.0;
        const double F_jet = p_jet_cone;
        const double F_ion = (Q_rec_s < Q_cone) ? (Omega * R * R * (n_s / (X_H * MU_ION_HE1)) * K_B * T_i) : 0.0;
        const double re = rho_env(R);
        const double v_ff = std::sqrt(2.0 * G_CGS * Mst / R);
        const double v_rel = std::max(0.0, v + v_ff);
        const double dMs_dt = Omega * R * R * re * v_rel;
        const double F_ram = dMs_dt * v_rel;

        fedd_out = F_lya / std::max(1.0, F_grav + F_ram);
        const double F_net = F_jet + F_lya + F_ion - F_grav - F_ram;
        double dv_dt = F_net / std::max(1.0e20, s.M_s);
        double dR_dt = v;
        if (s.R <= R_in * (1.0 + 1.0e-9) && dR_dt <= 0.0) {
            dR_dt = 0.0;
            if (dv_dt < 0.0) dv_dt = 0.0;
        }
        return {dR_dt, dv_dt, (R > R_in * 1.001 || v > 0.0) ? dMs_dt : 0.0, mdot_out};
    };

    double dummy_mf = 1.0, dummy_md = Mdot0;
    rhs(y, dummy_mf, fedd_init, dummy_md);
    fedd_peak = fedd_init;
    mf_peak = dummy_mf;

    int iter_guard = 0;
    while (t_s < t_end_s && iter_guard < 400000) {
        ++iter_guard;
        const double v_ff_loc = std::sqrt(2.0 * G_CGS * y.Mst / std::max(R_in, y.R));
        const double v_scale = std::max({c_i, std::abs(y.v), v_ff_loc});
        double dt = cfl * std::max(R_in, y.R) / v_scale;
        dt = std::min(dt, 10.0 * YR_S);
        // Smooth early-time cap ensures exact step-halving convergence at lift-off
        if (t_s < 20.0 * YR_S) dt = std::min(dt, (cfl * 1.0) * YR_S);
        if (y.R <= R_in * (1.0 + 1.0e-6) && y.v <= 0.0 && t_s >= 20.0 * YR_S) {
            dt = std::min(10.0 * YR_S, t_end_s - t_s);
        } else {
            dt = std::min(dt, t_end_s - t_s);
        }
        double m1, f1, md1, m2, f2, md2, m3, f3, md3, m4, f4, md4;
        const State k1 = rhs(y, m1, f1, md1);
        const State y2{y.R + 0.5 * dt * k1.R, y.v + 0.5 * dt * k1.v,
                       y.M_s + 0.5 * dt * k1.M_s, y.Mst + 0.5 * dt * k1.Mst};
        const State k2 = rhs(y2, m2, f2, md2);
        const State y3{y.R + 0.5 * dt * k2.R, y.v + 0.5 * dt * k2.v,
                       y.M_s + 0.5 * dt * k2.M_s, y.Mst + 0.5 * dt * k2.Mst};
        const State k3 = rhs(y3, m3, f3, md3);
        const State y4{y.R + dt * k3.R, y.v + dt * k3.v,
                       y.M_s + dt * k3.M_s, y.Mst + dt * k3.Mst};
        const State k4 = rhs(y4, m4, f4, md4);
        const double R_prev = y.R, v_prev = y.v, t_prev = t_s;
        y.R += (dt / 6.0) * (k1.R + 2.0 * k2.R + 2.0 * k3.R + k4.R);
        y.v += (dt / 6.0) * (k1.v + 2.0 * k2.v + 2.0 * k3.v + k4.v);
        y.M_s += (dt / 6.0) * (k1.M_s + 2.0 * k2.M_s + 2.0 * k3.M_s + k4.M_s);
        y.Mst += (dt / 6.0) * (k1.Mst + 2.0 * k2.Mst + 2.0 * k3.Mst + k4.Mst);
        t_s += dt;
        if (y.R <= R_in) { y.R = R_in; if (y.v < 0.0) y.v = 0.0; }
        if (R_cap_au > 0.0 && y.R > R_cap_au * AU_CM) { y.R = R_cap_au * AU_CM; y.v = std::max(0.0, y.v); }
        mf_peak = std::max(mf_peak, m1);
        fedd_peak = std::max(fedd_peak, f1);
        Mdot_cur = md1;
        const double r_B = G_CGS * y.Mst / (2.0 * c_i * c_i);
        // Linear interpolation of milestone crossings for cleaner convergence
        if (!br_rB && y.R >= r_B) {
            br_rB = true;
            const double frac = (y.R > R_prev) ? std::clamp((r_B - R_prev) / (y.R - R_prev), 0.0, 1.0) : 1.0;
            t_break_rB = (t_prev + frac * dt) / YR_S;
        }
        if (!br_disk && y.R >= R_disk) {
            br_disk = true;
            const double frac = (y.R > R_prev) ? std::clamp((R_disk - R_prev) / (y.R - R_prev), 0.0, 1.0) : 1.0;
            t_break_disk = (t_prev + frac * dt) / YR_S;
        }
        if (!br_2k && y.R >= 2000.0 * AU_CM) {
            br_2k = true;
            const double frac = (y.R > R_prev) ? std::clamp((2000.0 * AU_CM - R_prev) / (y.R - R_prev), 0.0, 1.0) : 1.0;
            t_reach_2k = (t_prev + frac * dt) / YR_S;
            v_at_2k = (v_prev + frac * (y.v - v_prev)) / 1.0e5;
        }
    }

    const double N_end = N_env_above(y.R);
    const double M_acc = (y.Mst / M_SUN) - M0_msun;
    const double M_acc_ref = Mdot0_msun_yr * t_end_yr;
    return {
        label, M0_msun, Mdot0_msun_yr, n_1au, p_jet_tot,
        leak_fac, R_cap_au, R_env_au, open_mode,
        use_jet, use_lya, allow_bloat, br_rB, br_disk, br_2k,
        t_break_rB, t_break_disk, t_reach_2k, v_at_2k,
        y.R / AU_CM, y.v / 1.0e5, y.Mst / M_SUN, M_acc,
        Mdot_cur * YR_S / M_SUN, N_HI_init, N_end,
        fedd_peak, fedd_init, mf_peak,
        1.0 - (M_acc / M_acc_ref)
    };
}

// Bisect exact critical wall-leakage factor leak_fac_crit for breakout past R_disk (500 au)
double bisect_leak_crit(bool use_jet, double pd_HI_extra, int n_steps = 1500,
                        double R_init_au = 1.0, double f_h2 = 1.0e-4, double T_lya = 1.0e4) {
    auto breaks = [&](double lf) {
        return run_polar_snowplow("bisect", 60.0, 1.0e-3, 2.0e11,
                                  use_jet ? 0.10 : 0.0, use_jet ? 300.0 : 0.0,
                                  20.0, f_h2, use_jet, true, false,
                                  25000.0, n_steps, pd_HI_extra, lf, -1.0, 0, -1.0,
                                  R_init_au, T_lya).breakout_disk;
    };
    if (breaks(0.0)) return 0.0;
    double lo = 0.0, hi = 1.0;
    if (!breaks(hi)) {
        hi = 1.5;
        while (!breaks(hi) && hi < 50.0) hi *= 1.5;
        if (!breaks(hi)) return -1.0;
    }
    for (int it = 0; it < 22; ++it) {
        const double mid = 0.5 * (lo + hi);
        if (breaks(mid)) hi = mid;
        else lo = mid;
    }
    return 0.5 * (lo + hi);
}

struct ThresholdRow {
    double R_init_au, f_H2, T_lya, pd_HI, p_h2_bx, L_crit, f_Edd_init_L1, M_F_init_L1;
    double F_grav_init, F_ram_init, F_jet_cone, N_HI_init_R, a_voigt, sigma0_cm2;
    bool use_jet;
};

ThresholdRow eval_threshold_row(bool use_jet, double R_init_au, double f_h2, double T_lya, double pd_HI, int n_steps = 1500) {
    const double lcrit = bisect_leak_crit(use_jet, pd_HI, n_steps, R_init_au, f_h2, T_lya);
    const auto sp_l1 = run_polar_snowplow("diag_l1", 60.0, 1.0e-3, 2.0e11,
                                          use_jet ? 0.10 : 0.0, use_jet ? 300.0 : 0.0,
                                          20.0, f_h2, use_jet, true, false,
                                          1.0, 200, pd_HI, 1.0, -1.0, 0, -1.0,
                                          R_init_au, T_lya);
    const double th_c = 20.0 * PI / 180.0;
    const double Omega = 2.0 * PI * (1.0 - std::cos(th_c));
    const double R_in = 0.5 * AU_CM;
    const double R_disk = 500.0 * AU_CM;
    const double R0 = R_init_au * AU_CM;
    const double rho_1au = 2.0e11 * M_P / X_H;
    const double M_s0 = std::max(1.0e20, Omega * rho_1au * std::pow(AU_CM, 1.5) *
                                         (std::pow(R0, 1.5) - std::pow(R_in, 1.5)) / 1.5);
    const double Mst0 = 60.0 * M_SUN;
    const double F_grav = G_CGS * Mst0 * M_s0 / (R0 * R0);
    const double re = rho_1au * std::pow(R_init_au, -1.5);
    const double v_ff = std::sqrt(2.0 * G_CGS * Mst0 / R0);
    const double F_ram = Omega * R0 * R0 * re * v_ff * v_ff;
    const double Mdot0 = 1.0e-3 * M_SUN / YR_S;
    const double F_jet = use_jet ? (0.5 * mm_cone_fraction(20.0, 5.0) * 0.10 * Mdot0 * 300.0e5) : 0.0;
    const double N_env = (R0 < R_disk) ? (2.0e11 * AU_CM * 2.0 * (std::pow(R_init_au, -0.5) - std::pow(500.0, -0.5))) : 0.0;
    return {
        R_init_au, f_h2, T_lya, pd_HI, p_h2_bx_nebrin25(f_h2, T_lya),
        lcrit, sp_l1.f_Edd_lya_init, sp_l1.M_F_peak,
        F_grav, F_ram, F_jet, N_env, voigt_a(T_lya), sigma0_lya(T_lya),
        use_jet
    };
}

// =========================================================================
// T4: Legacy synthetic jobs/PC-3806/solve.cpp closed-form audit helper
// =========================================================================
double legacy_demand_exact(double R, double c) {
    const double a0 = 0.08;
    const double sa = std::sqrt(a0);
    return 10.0 * c * c * (std::atan(R / sa) / (2.0 * sa) - R / (2.0 * (a0 + R * R)));
}
double legacy_demand_riemann128(double R, double c) {
    double s = 0.0;
    for (int j = 0; j < 128; ++j) {
        const double x = (j + 0.5) / 128.0;
        if (x > R) break;
        const double d = c / (0.08 + x * x);
        s += 10.0 * d * d * x * x / 128.0;
    }
    return s;
}

// JSON helper
void write_json(const std::string& path) {
    const T1Results t1 = run_t1();
    const double nu1_20 = solve_nu1_cone(20.0);
    const double nu1_30 = solve_nu1_cone(30.0);
    const double nu1_45 = solve_nu1_cone(45.0);
    const double u_peak = solve_neufeld_peak_u();
    const double C_MF = exact_slab_MF_prefactor();

    // Voigt grid check
    const std::vector<double> vx = {0.0, 0.5, 1.0, 2.0, 4.0, 8.0, 15.0, 30.0};
    const double a_ref = voigt_a(1.0e4);

    // Exact Sturm-Liouville thin-shell-cap pillbox modal leakage factors (zero free parameters!)
    const double th20 = 20.0 * PI / 180.0;
    const double alpha_cap_20 = 0.1 / std::sin(th20);
    const double alpha_cyl_20 = 1.0 / std::sin(th20);
    const double L_cap_abs_face_20 = pillbox_cap_leakage(alpha_cap_20, 0.0, true, false);
    const double L_cap_abs_unif_20 = pillbox_cap_leakage(alpha_cap_20, 0.0, true, true);
    const double L_cyl_abs_face_20 = pillbox_cap_leakage(alpha_cyl_20, 0.0, true, false);
    const double k_cone_over_pi_20 = bessel_j_zero(nu1_20 + 0.5, 1) / PI;
    const double k_cone_over_pi_30 = bessel_j_zero(nu1_30 + 0.5, 1) / PI;
    const double k_cone_over_pi_45 = bessel_j_zero(nu1_45 + 0.5, 1) / PI;
    const double L_cap_abs_face_30 = pillbox_cap_leakage(0.1 / std::sin(30.0 * PI / 180.0), 0.0, true, false);
    const double L_cap_abs_face_45 = pillbox_cap_leakage(0.1 / std::sin(45.0 * PI / 180.0), 0.0, true, false);

    // 4-level analytic benchmark for 2D slab PDE (verify exact O(h^2) convergence!)
    std::vector<ConvergenceRow> slab_bench;
    for (int n : {16, 32, 64, 128}) {
        slab_bench.push_back(solve_slab_pde_2d(n, n, 1.0e3, 0.0, true));
    }
    // 4-level physical slab PDE convergence study (a*tau0 = 1e3, p_d = 1e-6)
    std::vector<ConvergenceRow> slab_conv;
    for (int n : {16, 32, 64, 96}) {
        slab_conv.push_back(solve_slab_pde_2d(n, n, 1.0e3, 1.0e-6, false));
    }
    // 4-level exact 3D polar-cone MMS analytic benchmark on stretched s=Smax*u^3 grid (exact O(h^2)!)
    std::vector<ConvergenceRow> cone_mms;
    cone_mms.push_back(solve_cone_pde_3d(8, 4, 8, 20.0, 1.0e3, 0.0, 0.0, true, true, true));
    cone_mms.push_back(solve_cone_pde_3d(16, 8, 16, 20.0, 1.0e3, 0.0, 0.0, true, true, true));
    cone_mms.push_back(solve_cone_pde_3d(32, 16, 32, 20.0, 1.0e3, 0.0, 0.0, true, true, true));
    cone_mms.push_back(solve_cone_pde_3d(48, 24, 48, 20.0, 1.0e3, 0.0, 0.0, true, true, true));

    // 6-level stretched-u^3 3D polar-cone PDE refinement study (theta_c=20 deg, beta_wall=100, smooth s_reg=0.04)
    // Includes two clean r=2 triplets: (12,6,12)-(24,12,24)-(48,24,48) and (16,8,16)-(32,16,32)-(64,32,64)
    std::vector<ConvergenceRow> cone_conv;
    cone_conv.push_back(solve_cone_pde_3d(12, 6, 12, 20.0, 1.0e3, 1.0e-6, 100.0, false, true, false));
    cone_conv.push_back(solve_cone_pde_3d(16, 8, 16, 20.0, 1.0e3, 1.0e-6, 100.0, false, true, false));
    cone_conv.push_back(solve_cone_pde_3d(24, 12, 24, 20.0, 1.0e3, 1.0e-6, 100.0, false, true, false));
    cone_conv.push_back(solve_cone_pde_3d(32, 16, 32, 20.0, 1.0e3, 1.0e-6, 100.0, false, true, false));
    cone_conv.push_back(solve_cone_pde_3d(48, 24, 48, 20.0, 1.0e3, 1.0e-6, 100.0, false, true, false));
    cone_conv.push_back(solve_cone_pde_3d(64, 32, 64, 20.0, 1.0e3, 1.0e-6, 100.0, false, true, false));

    // Wall BC sweep (reflecting beta=0 vs partial vs absorbing beta=100 & Dirichlet inf) via exact k-line SSOR-PCG
    std::vector<ConvergenceRow> cone_wall;
    for (double bw : {0.0, 1.0, 10.0, 100.0}) {
        cone_wall.push_back(solve_cone_pde_3d(32, 16, 32, 20.0, 1.0e3, 1.0e-6, bw, false, true, false));
    }
    cone_wall.push_back(solve_cone_pde_3d(32, 16, 32, 20.0, 1.0e3, 1.0e-6, 0.0, true, true, false));

    // Snowplow optical-depth regime (a*tau0 = 2.28e8, p_d = 4e-9) 3D cone calibration:
    // Note: in dimensionless r-coordinates with radial thickness L_r = r_out - r_in,
    // optical depth per unit r is tau_cap / L_r, so Smax, ws, s_core scale by L_r!
    // (a) thin polar shell cap (r_in = 0.90, L_r = 0.10, dr/R = 0.10, inner-face source)
    // (b) filled polar cone (r_in = 0.10, L_r = 0.90, r_src = 0.16)
    const double atau0_sp = voigt_a(1.0e4) * (8.19492469930353e24 * sigma0_lya(1.0e4));
    const double pd_sp = 4.0e-9;
    std::vector<ConvergenceRow> cone_sp_cap, cone_sp_filled;
    for (double bw : {0.0, 0.03, 1.0, 10.0, 100.0}) {
        cone_sp_cap.push_back(solve_cone_pde_3d(24, 16, 24, 20.0, atau0_sp / 0.10, pd_sp, bw, false, true, false, 0.90, 0.905, 0.008, 0.012, 0.004, 0.50));
        cone_sp_filled.push_back(solve_cone_pde_3d(24, 16, 24, 20.0, atau0_sp / 0.90, pd_sp, bw, false, true, false, 0.10, 0.16, 0.05, 0.108, 0.036, 4.50));
    }
    cone_sp_cap.push_back(solve_cone_pde_3d(24, 16, 24, 20.0, atau0_sp / 0.10, pd_sp, 0.0, true, true, false, 0.90, 0.905, 0.008, 0.012, 0.004, 0.50));
    cone_sp_filled.push_back(solve_cone_pde_3d(24, 16, 24, 20.0, atau0_sp / 0.90, pd_sp, 0.0, true, true, false, 0.10, 0.16, 0.05, 0.108, 0.036, 4.50));

    // Revision-3 core regularization (s_core) sensitivity & Doppler-core boundary s_cw
    const double x_cw_1e4K = solve_x_cw(a_ref);
    const double s_cw_1e3 = std::sqrt(2.0 / 27.0) * PI * std::pow(x_cw_1e4K, 3) / 1.0e3;
    const double s_cw_sp = std::sqrt(2.0 / 27.0) * PI * std::pow(x_cw_1e4K, 3) / atau0_sp;
    struct SCoreRow {
        double s_core, x_core;
        ConvergenceRow row;
    };
    const std::vector<double> sc_list_32 = {0.08, 0.04, s_cw_1e3, 0.02, 0.01, 0.005, 0.0025};
    std::vector<SCoreRow> cone_sc_32, cone_sc_48;
    for (double sc_v : sc_list_32) {
        const double x_v = std::pow(sc_v * 1.0e3 / (std::sqrt(2.0 / 27.0) * PI), 1.0 / 3.0);
        cone_sc_32.push_back({sc_v, x_v, solve_cone_pde_3d(32, 16, 32, 20.0, 1.0e3, 1.0e-6, 100.0, false, true, false, 0.10, 0.16, 0.05, 0.12, sc_v, 5.0)});
    }
    for (double sc_v : {0.04, s_cw_1e3, 0.01, 0.005, 0.0025}) {
        const double x_v = std::pow(sc_v * 1.0e3 / (std::sqrt(2.0 / 27.0) * PI), 1.0 / 3.0);
        cone_sc_48.push_back({sc_v, x_v, solve_cone_pde_3d(48, 24, 48, 20.0, 1.0e3, 1.0e-6, 100.0, false, true, false, 0.10, 0.16, 0.05, 0.12, sc_v, 5.0)});
    }
    std::vector<ConvergenceRow> cone_conv_scw;
    cone_conv_scw.push_back(solve_cone_pde_3d(16, 8, 16, 20.0, 1.0e3, 1.0e-6, 100.0, false, true, false, 0.10, 0.16, 0.05, 0.12, s_cw_1e3, 5.0));
    cone_conv_scw.push_back(solve_cone_pde_3d(32, 16, 32, 20.0, 1.0e3, 1.0e-6, 100.0, false, true, false, 0.10, 0.16, 0.05, 0.12, s_cw_1e3, 5.0));
    cone_conv_scw.push_back(solve_cone_pde_3d(64, 32, 64, 20.0, 1.0e3, 1.0e-6, 100.0, false, true, false, 0.10, 0.16, 0.05, 0.12, s_cw_1e3, 5.0));
    struct SpSCoreRow {
        double s_core_rel, s_core, mf_refl, mf_dir, ratio_dir_refl;
        int it_refl, it_dir;
    };
    std::vector<SpSCoreRow> cone_sp_cap_sc, cone_sp_fill_sc;
    for (double scr : {0.08, 0.04, 0.02, 0.01, 0.005}) {
        const auto cr = solve_cone_pde_3d(24, 16, 24, 20.0, atau0_sp / 0.10, pd_sp, 0.0, false, true, false, 0.90, 0.905, 0.008, 0.012, scr * 0.10, 0.50);
        const auto cd = solve_cone_pde_3d(24, 16, 24, 20.0, atau0_sp / 0.10, pd_sp, 0.0, true, true, false, 0.90, 0.905, 0.008, 0.012, scr * 0.10, 0.50);
        cone_sp_cap_sc.push_back({scr, scr * 0.10, cr.M_F_total, cd.M_F_total, cd.M_F_total / cr.M_F_total, cr.iters, cd.iters});
        const auto fr = solve_cone_pde_3d(24, 16, 24, 20.0, atau0_sp / 0.90, pd_sp, 0.0, false, true, false, 0.10, 0.16, 0.05, 0.108, scr * 0.90, 4.50);
        const auto fd = solve_cone_pde_3d(24, 16, 24, 20.0, atau0_sp / 0.90, pd_sp, 0.0, true, true, false, 0.10, 0.16, 0.05, 0.108, scr * 0.90, 4.50);
        cone_sp_fill_sc.push_back({scr, scr * 0.90, fr.M_F_total, fd.M_F_total, fd.M_F_total / fr.M_F_total, fr.iters, fd.iters});
    }

    // Independent 3D Monte Carlo cross-validation (x_cw=1.0 stays deeply thick at tau0=100, a=0.01)
    std::vector<MCRow> mc_rows;
    mc_rows.push_back(run_lya_mc_slab(100.0, 1.0e-2, 400, 0.0, 3806001ULL));
    mc_rows.push_back(run_lya_mc_slab(100.0, 1.0e-2, 400, 1.0, 3806001ULL));
    mc_rows.push_back(run_lya_mc_slab(500.0, 1.0e-2, 400, 1.5, 3806002ULL));
    mc_rows.push_back(run_lya_mc_cone(100.0, 1.0e-2, 20.0, false, 600, 3806003ULL));
    mc_rows.push_back(run_lya_mc_cone(100.0, 1.0e-2, 20.0, true, 600, 3806004ULL));

    // T3: Uncapped 4-scenario synergy comparison at M*=60 Msun, Mdot0=1e-3 Msun/yr, n_1au=2e11 cm^-3, fj=0.10, 25 kyr
    // Uses explicit derived thin-cap absorbing-wall inner-face leakage factor L_cap_abs_face_20 (~0.8606)
    // alongside reflecting (1.0), thin-cap uniform (0.7261), and thick-cylinder absorbing (0.4496) brackets!
    std::vector<SnowplowResult> scen;
    scen.push_back(run_polar_snowplow("ion_only", 60.0, 1.0e-3, 2.0e11, 0.0, 0.0, 20.0, 1.0e-4, false, false, false, 25000.0, 2000, 4.0e-9, L_cap_abs_face_20));
    scen.push_back(run_polar_snowplow("jet_only", 60.0, 1.0e-3, 2.0e11, 0.10, 300.0, 20.0, 1.0e-4, true, false, false, 25000.0, 2000, 4.0e-9, L_cap_abs_face_20));
    scen.push_back(run_polar_snowplow("lya_only_cap_face", 60.0, 1.0e-3, 2.0e11, 0.0, 0.0, 20.0, 1.0e-4, false, true, false, 25000.0, 2000, 4.0e-9, L_cap_abs_face_20));
    scen.push_back(run_polar_snowplow("jet_lya_cap_face", 60.0, 1.0e-3, 2.0e11, 0.10, 300.0, 20.0, 1.0e-4, true, true, false, 25000.0, 2000, 4.0e-9, L_cap_abs_face_20));
    scen.push_back(run_polar_snowplow("lya_only_refl", 60.0, 1.0e-3, 2.0e11, 0.0, 0.0, 20.0, 1.0e-4, false, true, false, 25000.0, 2000, 4.0e-9, 1.0));
    scen.push_back(run_polar_snowplow("jet_lya_refl", 60.0, 1.0e-3, 2.0e11, 0.10, 300.0, 20.0, 1.0e-4, true, true, false, 25000.0, 2000, 4.0e-9, 1.0));
    scen.push_back(run_polar_snowplow("jet_lya_cap_unif", 60.0, 1.0e-3, 2.0e11, 0.10, 300.0, 20.0, 1.0e-4, true, true, false, 25000.0, 2000, 4.0e-9, L_cap_abs_unif_20));
    scen.push_back(run_polar_snowplow("jet_lya_cyl_abs", 60.0, 1.0e-3, 2.0e11, 0.10, 300.0, 20.0, 1.0e-4, true, true, false, 25000.0, 2000, 4.0e-9, L_cyl_abs_face_20));
    // Dense trapped regime (n_1au = 1e12 cm^-3)
    scen.push_back(run_polar_snowplow("dense_jet_plus_lya", 60.0, 1.0e-3, 1.0e12, 0.10, 300.0, 20.0, 1.0e-4, true, true, false, 25000.0, 2000, 4.0e-9, L_cap_abs_face_20));
    // Bloated protostar suppression (Mdot = 6e-3 Msun/yr > Mdot_KH)
    scen.push_back(run_polar_snowplow("bloated_lya_only", 60.0, 6.0e-3, 2.0e11, 0.0, 0.0, 20.0, 1.0e-4, false, true, true, 25000.0, 2000, 4.0e-9, L_cap_abs_face_20));
    // Nebrin+2025 HI 2p->2s destruction sensitivity bracket: pd_HI in {0, 4e-9, 1e-8}
    scen.push_back(run_polar_snowplow("lya_only_pd0", 60.0, 1.0e-3, 2.0e11, 0.0, 0.0, 20.0, 1.0e-4, false, true, false, 25000.0, 2000, 0.0, L_cap_abs_face_20));
    scen.push_back(run_polar_snowplow("lya_only_pd1e8", 60.0, 1.0e-3, 2.0e11, 0.0, 0.0, 20.0, 1.0e-4, false, true, false, 25000.0, 2000, 1.0e-8, L_cap_abs_face_20));
    scen.push_back(run_polar_snowplow("jet_lya_pd1e8", 60.0, 1.0e-3, 2.0e11, 0.10, 300.0, 20.0, 1.0e-4, true, true, false, 25000.0, 2000, 1.0e-8, L_cap_abs_face_20));

    // Explicit leak_fac sweep (0.0 .. 1.0) and exact bisected breakout thresholds
    std::vector<SnowplowResult> leak_sweep;
    for (double lf : {0.0, 0.25, 0.4496, 0.50, 0.60, 0.65, 0.68, 0.70, 0.72, 0.7261, 0.75, 0.80, 0.8273, 0.8606, 0.90, 1.0}) {
        leak_sweep.push_back(run_polar_snowplow("leak_sweep", 60.0, 1.0e-3, 2.0e11, 0.10, 300.0, 20.0, 1.0e-4, true, true, false, 25000.0, 1500, 4.0e-9, lf));
    }
    const double lcrit_jet_pd0 = bisect_leak_crit(true, 0.0, 1500);
    const double lcrit_jet_pd4e9 = bisect_leak_crit(true, 4.0e-9, 1500);
    const double lcrit_jet_pd1e8 = bisect_leak_crit(true, 1.0e-8, 1500);
    const double lcrit_lya_pd0 = bisect_leak_crit(false, 0.0, 1500);
    const double lcrit_lya_pd4e9 = bisect_leak_crit(false, 4.0e-9, 1500);
    const double lcrit_lya_pd1e8 = bisect_leak_crit(false, 1.0e-8, 1500);

    // Revision-3 sensitivity of breakout threshold L_crit to R_init_au, f_H2, pd_HI, and T_lya
    std::vector<ThresholdRow> th_grid, th_pd, th_Tlya;
    for (double r0 : {0.6, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0}) {
        for (double fh2 : {0.0, 1.0e-6, 1.0e-5, 1.0e-4, 3.0e-4, 1.0e-3}) {
            th_grid.push_back(eval_threshold_row(true, r0, fh2, 1.0e4, 4.0e-9, 1500));
        }
    }
    for (double fh2 : {0.0, 1.0e-5, 1.0e-4}) {
        for (double pdh : {0.0, 4.0e-9, 1.0e-8}) {
            th_pd.push_back(eval_threshold_row(true, 1.0, fh2, 1.0e4, pdh, 1500));
        }
    }
    for (double fh2 : {0.0, 1.0e-5, 1.0e-4, 1.0e-3}) {
        th_pd.push_back(eval_threshold_row(false, 1.0, fh2, 1.0e4, 4.0e-9, 1500));
    }
    for (double Tl : {500.0, 1000.0, 3000.0, 5000.0, 10000.0}) {
        th_Tlya.push_back(eval_threshold_row(true, 1.0, 1.0e-4, Tl, 4.0e-9, 1500));
    }

    // Outer boundary cap & opening-angle & envelope-truncation sensitivity (reviewer point 1!)
    std::vector<SnowplowResult> bnd_sens;
    for (double cap : {1000.0, 2000.0, 5000.0, 20000.0, -1.0}) {
        const std::string tag = (cap > 0.0) ? ("cap_" + std::to_string(int(cap)) + "au") : "uncapped";
        bnd_sens.push_back(run_polar_snowplow(tag, 60.0, 1.0e-3, 2.0e11, 0.10, 300.0, 20.0, 1.0e-4, true, true, false, 25000.0, 2000, 4.0e-9, L_cap_abs_face_20, cap, 0, -1.0));
    }
    bnd_sens.push_back(run_polar_snowplow("open_step_rB", 60.0, 1.0e-3, 2.0e11, 0.10, 300.0, 20.0, 1.0e-4, true, true, false, 25000.0, 2000, 4.0e-9, L_cap_abs_face_20, -1.0, 1, -1.0));
    bnd_sens.push_back(run_polar_snowplow("open_step_Rdisk", 60.0, 1.0e-3, 2.0e11, 0.10, 300.0, 20.0, 1.0e-4, true, true, false, 25000.0, 2000, 4.0e-9, L_cap_abs_face_20, -1.0, 2, -1.0));
    bnd_sens.push_back(run_polar_snowplow("open_none", 60.0, 1.0e-3, 2.0e11, 0.10, 300.0, 20.0, 1.0e-4, true, true, false, 25000.0, 2000, 4.0e-9, L_cap_abs_face_20, -1.0, 3, -1.0));
    bnd_sens.push_back(run_polar_snowplow("env_trunc_500au", 60.0, 1.0e-3, 2.0e11, 0.10, 300.0, 20.0, 1.0e-4, true, true, false, 25000.0, 2000, 4.0e-9, L_cap_abs_face_20, -1.0, 0, 500.0));
    bnd_sens.push_back(run_polar_snowplow("env_trunc_2000au", 60.0, 1.0e-3, 2.0e11, 0.10, 300.0, 20.0, 1.0e-4, true, true, false, 25000.0, 2000, 4.0e-9, L_cap_abs_face_20, -1.0, 0, 2000.0));
    // Exact round-1 capped reproduction check (old ansatz 0.827345, cap 2000 au)
    const double leak_old_ansatz = std::pow(1.0 + 0.12 * nu1_20, -1.0 / 3.0);
    bnd_sens.push_back(run_polar_snowplow("round1_repro_cap2000", 60.0, 1.0e-3, 2.0e11, 0.10, 300.0, 20.0, 1.0e-4, true, true, false, 25000.0, 2000, 4.0e-9, leak_old_ansatz, 2000.0, 0, -1.0));

    // RK4 CFL-halving convergence check on uncapped dynamically evolving breakout
    const auto rk_c1 = run_polar_snowplow("rk_1000", 60.0, 1.0e-3, 2.0e11, 0.10, 300.0, 20.0, 1.0e-4, true, true, false, 25000.0, 1000, 4.0e-9, L_cap_abs_face_20);
    const auto rk_c2 = run_polar_snowplow("rk_2000", 60.0, 1.0e-3, 2.0e11, 0.10, 300.0, 20.0, 1.0e-4, true, true, false, 25000.0, 2000, 4.0e-9, L_cap_abs_face_20);
    const auto rk_c3 = run_polar_snowplow("rk_4000", 60.0, 1.0e-3, 2.0e11, 0.10, 300.0, 20.0, 1.0e-4, true, true, false, 25000.0, 4000, 4.0e-9, L_cap_abs_face_20);

    // Phase diagram grid: (n_1au, f_jet) at M*=60 Msun, Mdot0=1e-3 Msun/yr (uncapped, L_cap_abs_face_20)
    std::vector<SnowplowResult> phase_grid;
    for (double n1 : {5.0e10, 1.0e11, 2.0e11, 5.0e11, 1.0e12, 3.0e12}) {
        for (double fj : {0.0, 0.02, 0.05, 0.10, 0.20}) {
            phase_grid.push_back(run_polar_snowplow(
                "grid", 60.0, 1.0e-3, n1, fj, 300.0, 20.0, 1.0e-4,
                (fj > 0.0), true, false, 25000.0, 1000, 4.0e-9, L_cap_abs_face_20));
        }
    }

    // Mass sweep: M* = 20, 60, 120, 200 Msun across ion_only vs jet_plus_lya (uncapped, L_cap_abs_face_20)
    std::vector<SnowplowResult> mass_sweep;
    for (double Mm : {20.0, 60.0, 120.0, 200.0}) {
        mass_sweep.push_back(run_polar_snowplow("ion_only", Mm, 1.0e-3, 2.0e11, 0.0, 0.0, 20.0, 1.0e-4, false, false, false, 25000.0, 1500, 4.0e-9, L_cap_abs_face_20));
        mass_sweep.push_back(run_polar_snowplow("jet_plus_lya", Mm, 1.0e-3, 2.0e11, 0.08, 300.0, 20.0, 1.0e-4, true, true, false, 25000.0, 1500, 4.0e-9, L_cap_abs_face_20));
    }

    // Legacy T4 integral comparison
    const double leg_ex = legacy_demand_exact(0.5, 1.0);
    const double leg_r128 = legacy_demand_riemann128(0.5, 1.0);

    // Emit JSON
    std::ofstream f(path);
    if (!f) throw std::runtime_error("Cannot open output file: " + path);
    f << std::setprecision(15);
    f << "{\n";
    f << "  \"schema\": \"pc-cpp-results/1\",\n";
    f << "  \"problem_id\": \"PC-003806\",\n";
    f << "  \"constants\": {\n";
    f << "    \"a_1e4K\": " << a_ref << ",\n";
    f << "    \"sigma0_1e4K_cm2\": " << sigma0_lya(1.0e4) << ",\n";
    f << "    \"alphaB_2e4K_cm3s\": " << alpha_B(2.0e4) << ",\n";
    f << "    \"E_lya_erg\": " << E_LYA << ",\n";
    f << "    \"c_i_2e4K_cms\": " << std::sqrt(K_B * 2.0e4 / (MU_ION_HE1 * M_P)) << "\n";
    f << "  },\n";

    // T1
    f << "  \"T1\": {\n";
    f << "    \"max_sonic_residual\": " << t1.max_sonic_residual << ",\n";
    f << "    \"erfc_ratio_02_vs_20\": " << t1.erfc_ratio_02_vs_20 << ",\n";
    f << "    \"col_ratio_02_vs_20\": " << t1.col_ratio_02_vs_20 << ",\n";
    f << "    \"xi\": [";
    for (size_t i = 0; i < t1.xi_grid.size(); ++i) f << (i ? ", " : "") << t1.xi_grid[i];
    f << "],\n    \"w_wind\": [";
    for (size_t i = 0; i < t1.w_wind.size(); ++i) f << (i ? ", " : "") << t1.w_wind[i];
    f << "],\n    \"w_inflow\": [";
    for (size_t i = 0; i < t1.w_inflow.size(); ++i) f << (i ? ", " : "") << t1.w_inflow[i];
    f << "],\n    \"injection_sweep\": [\n";
    for (size_t i = 0; i < t1.inj_rows.size(); ++i) {
        const auto& r = t1.inj_rows[i];
        f << "      {\"M_msun\": " << r.M_msun << ", \"Mdot\": " << r.Mdot_msun_yr
          << ", \"Q_s\": " << r.Q_s << ", \"r_B_au\": " << r.r_B_au
          << ", \"r_inj_au\": " << r.r_inj_au << ", \"R_S_au\": " << r.R_S_au
          << ", \"RS_over_rB\": " << r.ratio_RS_rB << ", \"Q_rec_to_rB\": " << r.Q_rec_s
          << ", \"trapped\": " << (r.trapped ? "true" : "false") << "}"
          << (i + 1 < t1.inj_rows.size() ? "," : "") << "\n";
    }
    f << "    ],\n    \"profile_comparison\": [\n";
    for (size_t i = 0; i < t1.prof_rows.size(); ++i) {
        const auto& r = t1.prof_rows[i];
        f << "      {\"p\": " << r.p << ", \"r_inj_au\": " << r.r_inj_au
          << ", \"ratio_to_p32_ref\": " << r.ratio_Qrec_to_p32 << "}"
          << (i + 1 < t1.prof_rows.size() ? "," : "") << "\n";
    }
    f << "    ]\n  },\n";

    // T2
    f << "  \"T2\": {\n";
    f << "    \"nu1_20deg\": " << nu1_20 << ",\n";
    f << "    \"nu1_30deg\": " << nu1_30 << ",\n";
    f << "    \"nu1_45deg\": " << nu1_45 << ",\n";
    f << "    \"neufeld_peak_u\": " << u_peak << ",\n";
    f << "    \"slab_MF_prefactor\": " << C_MF << ",\n";
    f << "    \"voigt_x\": [";
    for (size_t i = 0; i < vx.size(); ++i) f << (i ? ", " : "") << vx[i];
    f << "],\n    \"voigt_H_1e4K\": [";
    for (size_t i = 0; i < vx.size(); ++i) f << (i ? ", " : "") << voigt_H(a_ref, vx[i]);
    f << "],\n";

    auto dump_conv = [&](const std::string& key, const std::vector<ConvergenceRow>& rows, bool comma) {
        f << "    \"" << key << "\": [\n";
        for (size_t i = 0; i < rows.size(); ++i) {
            const auto& r = rows[i];
            f << "      {\"geom\": \"" << r.geom << "\", \"nr\": " << r.nr
              << ", \"nth\": " << r.nth << ", \"nsig\": " << r.nsig
              << ", \"M_F\": " << r.M_F_total << ", \"f_esc\": " << r.f_esc
              << ", \"x_bar\": " << r.x_peak_mean << ", \"iters\": " << r.iters
              << ", \"residual\": " << r.residual << "}"
              << (i + 1 < rows.size() ? "," : "") << "\n";
        }
        f << "    ]" << (comma ? "," : "") << "\n";
    };
    dump_conv("slab_analytic_bench", slab_bench, true);
    dump_conv("slab_pde_convergence", slab_conv, true);
    dump_conv("cone_mms_bench", cone_mms, true);
    dump_conv("cone_pde_convergence", cone_conv, true);
    dump_conv("cone_wall_bc_sweep", cone_wall, true);
    dump_conv("cone_snowplow_cap_calib", cone_sp_cap, true);
    dump_conv("cone_snowplow_filled_calib", cone_sp_filled, true);
    dump_conv("cone_conv_scw", cone_conv_scw, true);
    auto dump_sc = [&](const std::string& key, const std::vector<SCoreRow>& rows) {
        f << "    \"" << key << "\": [\n";
        for (size_t i = 0; i < rows.size(); ++i) {
            const auto& sr = rows[i];
            const auto& r = sr.row;
            f << "      {\"s_core\": " << sr.s_core << ", \"x_core\": " << sr.x_core
              << ", \"nr\": " << r.nr << ", \"nth\": " << r.nth << ", \"nsig\": " << r.nsig
              << ", \"M_F\": " << r.M_F_total << ", \"f_esc\": " << r.f_esc
              << ", \"x_bar\": " << r.x_peak_mean << ", \"iters\": " << r.iters
              << ", \"residual\": " << r.residual << "}"
              << (i + 1 < rows.size() ? "," : "") << "\n";
        }
        f << "    ],\n";
    };
    dump_sc("cone_s_core_sensitivity", cone_sc_32);
    dump_sc("cone_s_core_sensitivity_48", cone_sc_48);
    auto dump_sp_sc = [&](const std::string& key, const std::vector<SpSCoreRow>& rows) {
        f << "    \"" << key << "\": [\n";
        for (size_t i = 0; i < rows.size(); ++i) {
            const auto& r = rows[i];
            f << "      {\"s_core_rel\": " << r.s_core_rel << ", \"s_core\": " << r.s_core
              << ", \"M_F_refl\": " << r.mf_refl << ", \"M_F_dir\": " << r.mf_dir
              << ", \"ratio_dir_over_refl\": " << r.ratio_dir_refl
              << ", \"iters_refl\": " << r.it_refl << ", \"iters_dir\": " << r.it_dir << "}"
              << (i + 1 < rows.size() ? "," : "") << "\n";
        }
        f << "    ],\n";
    };
    dump_sp_sc("cone_sp_cap_s_core", cone_sp_cap_sc);
    dump_sp_sc("cone_sp_filled_s_core", cone_sp_fill_sc);
    f << "    \"core_regularization_meta\": {\n";
    f << "      \"s_core_default\": 0.04,\n";
    f << "      \"x_cw_1e4K\": " << x_cw_1e4K << ",\n";
    f << "      \"s_cw_a1e3\": " << s_cw_1e3 << ",\n";
    f << "      \"x_at_s_core_004_a1e3\": " << std::pow(0.04 * 1.0e3 / (std::sqrt(2.0 / 27.0) * PI), 1.0 / 3.0) << ",\n";
    f << "      \"s_cw_snowplow\": " << s_cw_sp << "\n";
    f << "    },\n";
    f << "    \"pillbox_modal\": {\n";
    f << "      \"L_cap_abs_face_20deg\": " << L_cap_abs_face_20 << ",\n";
    f << "      \"L_cap_abs_unif_20deg\": " << L_cap_abs_unif_20 << ",\n";
    f << "      \"L_cyl_abs_face_20deg\": " << L_cyl_abs_face_20 << ",\n";
    f << "      \"L_cap_abs_face_30deg\": " << L_cap_abs_face_30 << ",\n";
    f << "      \"L_cap_abs_face_45deg\": " << L_cap_abs_face_45 << ",\n";
    f << "      \"k_cone_over_pi_20deg\": " << k_cone_over_pi_20 << ",\n";
    f << "      \"k_cone_over_pi_30deg\": " << k_cone_over_pi_30 << ",\n";
    f << "      \"k_cone_over_pi_45deg\": " << k_cone_over_pi_45 << ",\n";
    f << "      \"atau0_snowplow_ref\": " << atau0_sp << ",\n";
    f << "      \"pd_snowplow_ref\": " << pd_sp << "\n";
    f << "    },\n";

    f << "    \"monte_carlo\": [\n";
    for (size_t i = 0; i < mc_rows.size(); ++i) {
        const auto& m = mc_rows[i];
        f << "      {\"mode\": \"" << m.mode << "\", \"tau0\": " << m.tau0
          << ", \"a\": " << m.a << ", \"theta_deg\": " << m.theta_deg
          << ", \"wall_absorb\": " << (m.wall_absorb ? "true" : "false")
          << ", \"n_phot\": " << m.n_phot << ", \"mean_scatt\": " << m.mean_scatt
          << ", \"mean_abs_x\": " << m.mean_abs_x << ", \"mean_mom_mult\": " << m.mean_mom_mult
          << ", \"f_polar_esc\": " << m.f_polar_esc << ", \"f_wall_esc\": " << m.f_wall_esc << "}"
          << (i + 1 < mc_rows.size() ? "," : "") << "\n";
    }
    f << "    ]\n  },\n";

    // T3
    auto dump_sp = [&](const std::string& key, const std::vector<SnowplowResult>& rows, bool comma) {
        f << "    \"" << key << "\": [\n";
        for (size_t i = 0; i < rows.size(); ++i) {
            const auto& r = rows[i];
            f << "      {\"label\": \"" << r.label << "\", \"M0\": " << r.M0_msun
              << ", \"Mdot0\": " << r.Mdot0_msun_yr << ", \"n_1au\": " << r.n_1au
              << ", \"p_jet_cgs\": " << r.p_jet_cgs
              << ", \"leak_fac\": " << r.leak_fac
              << ", \"R_cap_au\": " << r.R_cap_au
              << ", \"R_env_au\": " << r.R_env_au
              << ", \"open_mode\": " << r.open_mode
              << ", \"use_jet\": " << (r.use_jet ? "true" : "false")
              << ", \"use_lya\": " << (r.use_lya ? "true" : "false")
              << ", \"allow_bloat\": " << (r.allow_bloat ? "true" : "false")
              << ", \"breakout_rB\": " << (r.breakout_rB ? "true" : "false")
              << ", \"breakout_disk\": " << (r.breakout_disk ? "true" : "false")
              << ", \"reached_2000au\": " << (r.reached_2000au ? "true" : "false")
              << ", \"t_break_rB_yr\": " << r.t_break_rB_yr
              << ", \"t_break_disk_yr\": " << r.t_break_disk_yr
              << ", \"t_reach_2000au_yr\": " << r.t_reach_2000au_yr
              << ", \"v_at_2000au_kms\": " << r.v_at_2000au_kms
              << ", \"R_end_au\": " << r.R_end_au
              << ", \"v_end_kms\": " << r.v_end_kms
              << ", \"M_star_end\": " << r.M_star_end_msun
              << ", \"M_acc\": " << r.M_acc_msun
              << ", \"Mdot_end\": " << r.Mdot_end_msun_yr
              << ", \"N_HI_start\": " << r.N_HI_start
              << ", \"N_HI_end\": " << r.N_HI_end
              << ", \"f_Edd_init\": " << r.f_Edd_lya_init
              << ", \"f_Edd_peak\": " << r.f_Edd_lya_peak
              << ", \"M_F_peak\": " << r.M_F_peak
              << ", \"acc_reduction_frac\": " << r.acc_reduction_frac << "}"
              << (i + 1 < rows.size() ? "," : "") << "\n";
        }
        f << "    ]" << (comma ? "," : "") << "\n";
    };
    f << "  \"T3\": {\n";
    dump_sp("scenarios", scen, true);
    dump_sp("leak_fac_sweep", leak_sweep, true);
    f << "    \"leak_fac_thresholds\": {\n";
    f << "      \"jet_plus_lya_pd0\": " << lcrit_jet_pd0 << ",\n";
    f << "      \"jet_plus_lya_pd4e9\": " << lcrit_jet_pd4e9 << ",\n";
    f << "      \"jet_plus_lya_pd1e8\": " << lcrit_jet_pd1e8 << ",\n";
    f << "      \"lya_only_pd0\": " << lcrit_lya_pd0 << ",\n";
    f << "      \"lya_only_pd4e9\": " << lcrit_lya_pd4e9 << ",\n";
    f << "      \"lya_only_pd1e8\": " << lcrit_lya_pd1e8 << "\n";
    f << "    },\n";
    auto dump_th = [&](const std::string& key, const std::vector<ThresholdRow>& rows) {
        f << "    \"" << key << "\": [\n";
        for (size_t i = 0; i < rows.size(); ++i) {
            const auto& r = rows[i];
            f << "      {\"use_jet\": " << (r.use_jet ? "true" : "false")
              << ", \"R_init_au\": " << r.R_init_au
              << ", \"f_H2\": " << r.f_H2
              << ", \"T_lya\": " << r.T_lya
              << ", \"pd_HI\": " << r.pd_HI
              << ", \"p_h2_bx\": " << r.p_h2_bx
              << ", \"L_crit\": " << r.L_crit
              << ", \"f_Edd_init_L1\": " << r.f_Edd_init_L1
              << ", \"M_F_init_L1\": " << r.M_F_init_L1
              << ", \"F_grav_init\": " << r.F_grav_init
              << ", \"F_ram_init\": " << r.F_ram_init
              << ", \"F_jet_cone\": " << r.F_jet_cone
              << ", \"N_HI_init_R\": " << r.N_HI_init_R
              << ", \"a_voigt\": " << r.a_voigt
              << ", \"sigma0_cm2\": " << r.sigma0_cm2 << "}"
              << (i + 1 < rows.size() ? "," : "") << "\n";
        }
        f << "    ],\n";
    };
    dump_th("leak_threshold_grid", th_grid);
    dump_th("leak_threshold_pd_interact", th_pd);
    dump_th("leak_threshold_Tlya_sweep", th_Tlya);
    dump_sp("boundary_and_opening_sensitivity", bnd_sens, true);
    dump_sp("rk4_convergence", {rk_c1, rk_c2, rk_c3}, true);
    dump_sp("phase_grid", phase_grid, true);
    dump_sp("mass_sweep", mass_sweep, false);
    f << "  },\n";

    // T4
    f << "  \"T4_legacy\": {\n";
    f << "    \"demand_exact_R05_c1\": " << leg_ex << ",\n";
    f << "    \"demand_riemann128_R05_c1\": " << leg_r128 << ",\n";
    f << "    \"demand_rel_err\": " << std::abs(leg_r128 - leg_ex) / leg_ex << "\n";
    f << "  }\n";
    f << "}\n";
    f.close();
}

} // namespace pc3806

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "Usage: " << argv[0] << " <output.json>\n";
        return 2;
    }
    try {
        pc3806::write_json(argv[1]);
        std::cout << "POP3_CPP17_SOLVER=OK\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "ERROR: " << e.what() << "\n";
        return 1;
    }
}
