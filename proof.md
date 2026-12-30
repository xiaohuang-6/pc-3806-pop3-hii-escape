# Rigorous Analysis and Certified Partial Result for PC-003806

**Problem:** *Escape mechanism of gravitationally trapped H II regions from dense Population III protostellar accretion disks* (`PC-003806`).

**Scope:** Partial result (Revision 3 addressing both round-2 review points on `#13668`, plus all three round-1 points). We establish exact analytical theorems, 80-dps `mpmath` / `python-flint` Arb certificates, a zero-warning ISO C++17 multi-method solver (transonic Keto–Bondi–Parker flow, 2D slab & stretched-grid SPD `k`-line SSOR-PCG 3D polar-cone Fokker–Planck PDEs with exact 3D MMS verification, fixed-regularization Roache GCI, and explicit `s_core` core-regularization sensitivity, exact cylindrical-pillbox & conical-Legendre modal wall-leakage calibrations, independent 3D resonant Ly$\alpha$ Monte Carlo, and uncapped adaptive-CFL RK4 coupled polar snowplow with explicit `(L, R_init, f_H2, T_lya, pd_HI)` threshold grids and opening-angle/boundary sensitivity), an exact audit of the legacy synthetic archive, and a dynamic primary-source literature audit. Self-consistent 3D non-ideal RMHD with sub-au jet launching, disk fragmentation, core-resolved 3D Ly$\alpha$ RT neutral-wall albedo, and time-dependent multi-frequency ionizing + Ly$\alpha$ RHD over $10\text{--}100\,\mathrm{kyr}$ remain open.

---

## Theorem 1 — Transonic Keto–Bondi–Parker Flow and Resolved Inner Injection

Consider steady isothermal spherical flow of ionized primordial gas ($T_i = 2\times 10^4\,\mathrm{K}$, $X = 0.76$, $Y = 0.24$, singly ionized He mean molecular weight $\mu_i = (2X + 0.50Y)^{-1} \approx 0.610$, sound speed $c_i = \sqrt{k_B T_i/(\mu_i m_p)} = 16.4543\,\mathrm{km\,s}^{-1}$, Hui & Gnedin 1997 Case B $\alpha_B = 1.42768\times 10^{-13}\,\mathrm{cm}^3\,\mathrm{s}^{-1}$) around a protostar of mass $M_*$. Define the Bondi–Parker sonic radius $r_B = GM_*/(2c_i^2)$ (note the factor-of-4 literature gap relative to escape-speed radius $r_{\rm esc} = 2GM_*/c_i^2 = 4 r_B$; at $M_* = 60\,M_\odot$, $r_B = 98.299\,\mathrm{au}$ and $r_{\rm esc} = 393.195\,\mathrm{au}$), dimensionless radius $\xi = r/r_B$, and squared Mach number $w = (v/c_i)^2$.

**Proposition 1a (Exact Lambert-$W$ branches & sonic Taylor expansion).**
Verified by `src/exact_symbolic_proofs.py` (`SymPy 1.14.0`):

$$w - \ln w = 4\ln\xi + \frac{4}{\xi} - 3 \equiv \mathcal{F}(\xi), \qquad (-w)e^{-w} = -e^{-\mathcal{F}(\xi)}.$$

Because $\mathcal{F}'(\xi) = 4(\xi - 1)/\xi^2$ and $\mathcal{F}''(1) = 4 > 0$, $\mathcal{F}$ has a unique global minimum $\mathcal{F}(1) = 1$ matching the unique minimum of $g(w) = w - \ln w$ at $w = 1$, where $\ln(\rho_B/\rho_\infty) = 3/2$. The two real branches are $w_0(\xi) = -W_0(-e^{-\mathcal{F}(\xi)})$ (subsonic) and $w_{-1}(\xi) = -W_{-1}(-e^{-\mathcal{F}(\xi)})$ (supersonic): outflow selects $(w_0 \text{ for }\xi<1,\; w_{-1}\text{ for }\xi>1)$ and Bondi inflow selects the reverse. Expanding $\xi = 1 + \delta$ through $\mathcal{O}(\delta^5)$ yields:
- Outflow wind: $w = 1 + 2\delta - \frac{1}{2}\delta^3 + \frac{3}{5}\delta^4 + \mathcal{O}(\delta^5)$ (exact vanishing quadratic term $c_2 = 0$).
- Bondi inflow: $w = 1 - 2\delta + \frac{8}{3}\delta^2 - \frac{55}{18}\delta^3 + \frac{443}{135}\delta^4 + \mathcal{O}(\delta^5)$.

Cross-checking the ISO C++17 Newton solver against 80-dps `mpmath.lambertw` over $\xi \in [0.1, 10]$ yields maximum relative error **`2.83e-15`** (Arb residual $< 10^{-65}$).

**Proposition 1b (Inner-injection recombination divergence & hydrostatic disk scale height).**
For power-law density $n_H(r) = n_0 (r/r_0)^{-p}$, the spherical recombination integral is $4\pi n_0^2 r_0^{2p}(R^{3-2p}-r_{\rm inj}^{3-2p})/(3-2p)$, whose exact limit as $p \to 3/2$ (Bondi free-fall) is logarithmic:

$$Q_{\rm rec}(r_{\rm inj}, R) = \frac{\alpha_B (1 + y_{\rm He}) X^2 \dot{M}^2}{8\pi m_p^2 G M_*} \ln\!\left(\frac{R}{r_{\rm inj}}\right), \qquad R_S = r_{\rm inj}\exp\!\left(\frac{Q_*}{Q_{\rm ff}}\right).$$

(For $p=2$, divergence strengthens to $r_{\rm inj}^{-1}$.) At $M_* = 60\,M_\odot$, $\dot{M} = 10^{-3}\,M_\odot\,\mathrm{yr}^{-1}$, and Schaerer (2002) ZAMS $Q_* = 4.9961\times 10^{49}\,\mathrm{s}^{-1}$, $R_S = 1.0824\,r_{\rm inj}$ ($R_S/r_B$ spans `1.10e-4` at `0.01 au` to `0.1101` at `10 au` — trapped for all four injection radii, while $Q_{\rm rec}(r_{\rm inj}, r_B)$ spans `5.80e51` to `1.44e51 s^-1`). Along a vertical Gaussian hydrostatic disk $n(z) = n_0 e^{-z^2/(2H^2)}$, SymPy proves:

$$\int_{z_0}^\infty z^2 e^{-z^2/H^2}\,dz = \frac{H^3}{4}\left[\sqrt{\pi}\,\operatorname{erfc}\!\left(\frac{z_0}{H}\right) + \frac{2z_0}{H}e^{-z_0^2/H^2}\right], \qquad \int_{z_0}^\infty e^{-z^2/(2H^2)}\,dz = H\sqrt{\frac{\pi}{2}}\operatorname{erfc}\!\left(\frac{z_0}{\sqrt{2}H}\right).$$

Injecting at $z_0 = 0.2H$ (analogous to Jaura et al. 2022 `RTP`) imposes **`21.6059x`** larger polar $z^2$-weighted recombination load (and **`18.4940x`** larger column density) than injecting at $z_0 = 2.0H$ (analogous to `RTPr`).

---

## Theorem 2 — Resonant Ly$\alpha$ Transfer, Modal Wall-Leakage Derivation, Regularized 3D Cone PDE (GCI & `s_core`), and 3D Monte Carlo

**Proposition 2a (Voigt profile & Harrington–Neufeld exact slab theory).**
For $H(a, x) = (a/\pi)\int_{-\infty}^\infty e^{-y^2}/[(x-y)^2 + a^2]\,dy = \operatorname{Re}[w(x+ia)]$, SymPy certifies the wing moment sequence $[1, 0, 3/2, 0, 15/4, 0, 105/8]$. Our ISO C++17 residue-corrected trapezoidal Faddeeva rule (Matta & Reichel 1971) matches 80-dps `mpmath` across $x \in [0, 30]$ ($a = 4.71696\times 10^{-4}$ at $T = 10^4\,\mathrm{K}$) to **`5.63e-13`**.

With $\phi(x) = a/(\pi x^2)$ and $\sigma(x) = \sqrt{2/27}\,\pi x^3/a$, SymPy verifies the exact reduction of $\frac{1}{3}\partial_\tau(\phi^{-1}\partial_\tau J) + \frac{1}{2}\partial_x(\phi\,\partial_x J) = -\delta(\tau)\delta(x)/(4\pi)$ to $J_{\tau\tau} + J_{\sigma\sigma} = -\frac{\sqrt{6}}{4\pi}\delta(\tau)\delta(\sigma)$, Leibniz photon conservation ($1/2$ per face), WKB destruction integrand $\sqrt{2p_d}\,dx$, peak equation $u\tanh u = 2/3$ ($u = 0.91900173338143$, $x_p/(a\tau_0)^{1/3} = 0.8811932363$), and exact both-sides slab force-multiplier prefactor $C_{M_F} = \frac{4\cdot 2^{2/3}}{3\pi^{5/3}}\Gamma(1/3)(1-2^{-4/3})\zeta(4/3) = 1.82745118594663$.

**Proposition 2b (Conical Sturm–Liouville eigenvalues & derived wall-leakage factors).**
Round-1 used an uncalibrated heuristic `(1 + 0.12*nu1)^(-1/3) = 0.827315` at $\theta_c = 20^\circ$ without derivation. **We retire that ansatz** and derive exact modal leakage factors in both canonical geometries (all SymPy-certified in `src/exact_symbolic_proofs.py` and 80-dps `mpmath`-verified against C++17 `std::cyl_bessel_j` in `data/arb_certificates.json`):

1. **Filled spherical cone** ($0 \le r \le R$, $0 \le \theta < \theta_c$, absorbing disk wall $J(\theta_c) = 0$): separation gives $P_{\nu_m}(\cos\theta) j_{\nu_m}(k_{mn} r) e^{-k_{mn}|\sigma|}$ with $P_{\nu_m}(\cos\theta_c) = 0$ and $j_{\nu_m}(k_{mn} R) = 0$ (SymPy verifies the spherical-Bessel radial PDE identically). Fundamental eigenvalues and sphere-relative wavenumbers $k_1(\text{cone})/\pi = j_{\nu_1+1/2,1}/\pi$:

| Half-angle $\theta_c$ | $\nu_1$ (50-dps) | $k_1(\text{cone})/\pi$ | Thin-cap $\mathcal{L}_{\rm cap,face}$ ($\Delta r/R=0.1$, abs. wall) |
|---:|---:|---:|---:|
| $20^\circ$ | `6.38323468328431` | `3.48635` | `0.86155` |
| $30^\circ$ | `4.08368706702811` | `2.63608` | `0.90283` |
| $45^\circ$ | `2.54789919266718` | `2.04952` | `0.93030` |

   Because a point source at $r_s \ll R$ couples as $j_{\nu_1}(k r_s) \propto (r_s/R)^{\nu_1}$, the exact 4-mode conical-Legendre / spherical-Bessel Green's function (`modal_64184555.out`, $\theta_c = 20^\circ$, $\nu_m = [6.383, 15.311, 24.289, 33.279]$, angular weights summing to `0.9061`) yields severe suppression for a **filled cone with a black absorbing wall**: `L_cone(r_s/R = 0.05) = 0.000103`, **`0.16 -> 0.03031`**, `0.50 -> 0.08803`, `0.80 -> 0.19750`.

2. **Thin polar shell cap (cylindrical pillbox)** of thickness $\Delta r$ and transverse radius $R_\perp = R\sin\theta_c$ ($\alpha = \Delta r / (R\sin\theta_c) = 0.29238$ at $\Delta r/R = 0.1, \theta_c = 20^\circ$), Neumann inner face ($\partial_z J = 0$), Dirichlet outer face ($J = 0$), and side-wall Robin BC $\partial_{\rho/R_\perp} J + \beta_\perp J = 0$ (SymPy verifies separation $\kappa = \sqrt{k^2+\lambda^2}$, $\lambda J_1(\lambda) = \beta_\perp J_0(\lambda)$, and uniform projection):

$$\mathcal{L}_{\rm cap,abs}(\alpha) = \frac{\sum_{m=1}^\infty \frac{4}{j_{0,m}^2} \sum_{n=0}^\infty \left[(2n+1)^2 + \left(\frac{2 j_{0,m}\alpha}{\pi}\right)^2\right]^{-2/3}}{\sum_{n=0}^\infty (2n+1)^{-4/3}}.$$

   At $\theta_c = 20^\circ$ (zero destruction wing-PDE limit):
   - Reflecting neutral-HI wall ($\beta_\perp = 0$): **`1.00000`**.
   - Absorbing wall ($\beta_\perp \to \infty$), thin cap $\Delta r/R = 0.1$, inner-face source: **`0.86155`**.
   - Absorbing wall, thin cap $\Delta r/R = 0.1$, uniform-in-$z$ source: **`0.72608`**.
   - Absorbing wall, thick cylinder $\Delta r/R = 1.0$, inner-face source: **`0.44974`**.

3. **Direct 3D cone PDE calibration at the snowplow's optical depth** ($N_{\rm HI} = 8.195\times 10^{24}\,\mathrm{cm}^{-2}$, $a\tau_0 = 2.280\times 10^8$, $p_d = 4\times 10^{-9}$, `(24,16,24)` stretched-$u^3$ grid, `rel_res < 1e-12`):

| Wall $\beta_{\rm wall}$ ($\approx \beta_\perp/\theta_c$) | Thin cap ($r_{\rm in}=0.90$, $\Delta r/R=0.1$) $M_F$ / ratio | Filled cone ($r_{\rm in}=0.10$, $r_s=0.16$) $M_F$ / ratio |
|---:|---:|---:|
| `0` (reflecting HI wall) | `829.74` / **`1.0000`** | `999.81` / **`1.0000`** |
| `0.03` (pure wing-loss HI wall) | `829.35` / **`0.9995`** | `871.10` / **`0.8713`** |
| `1.0` | `817.50` / **`0.9852`** | `165.77` / **`0.1658`** |
| `10.0` | `750.97` / **`0.9051`** | `29.06` / **`0.0291`** |
| `100.0` | `653.34` / **`0.7874`** | `14.92` / **`0.0149`** |
| $\infty$ (Dirichlet black wall) | `623.07` / **`0.7509`** | `13.37` / **`0.0134`** |

   Notice two crucial physical findings: (i) the wing-PDE leakage ratio is nearly scale-invariant from $a\tau_0 = 10^3$ (`0.1969/15.361 = 0.0128`) to $a\tau_0 = 2.28\times 10^8$ (`0.0134`); (ii) the thin-cap absorbing-wall 3D PDE ratio (`0.7509`, with finite source width $w_r = 0.08\Delta r$ and spherical $r^2$) sits cleanly between the modal inner-face (`0.86155`) and uniform-in-$z$ (`0.72608`) limits. **Important caveat:** `beta_dim(wing) = sqrt(3 p_d) phi(sigma_p) tau_perp = 0.0094` ($\beta_{\rm wall} \approx 0.027$) accounts only for *wing* destruction at $x_p \approx 538$, omitting Doppler-core scatterings; establishing the true core-resolved neutral-HI wall albedo at $\tau_0 = 4.83\times 10^{11}$ requires full 2D/3D resonant Ly$\alpha$ RT coupled to hydro.

**Numerical verification 2c (2D slab PDE, round-1 diagnosis, and stretched-$u^3$ SPD PCG 3D polar-cone PDE with Roache GCI).**
- **2D analytic benchmark (`N = 16, 32, 64, 128`):** observed convergence orders **`[1.9979, 1.9995, 1.9999]`** (`N=128` stopped at `250001` iters with `res = 4.49e-11`, still matching exact $O(h^2)$ to 4 digits).
- **2D physical slab PDE ($a\tau_0 = 10^3$, $p_d = 10^{-6}$):** `M_F = 11.4359, 13.9592, 15.8429, 15.7010` (`0.90%` finest pair; `N=96` stopped at `250001` iters with `res = 6.31e-11`), `f_esc = 0.99966`, `x_bar = 9.5417`.
- **Diagnosis of round-1 uniform-grid 3D cone drift:** On round-1's uniform $\sigma\in[0,5]$ grid (`diag_64184431.out`), `M_F` rose monotonically `0.1370 -> 0.1654 -> 0.1937 -> 0.2135 -> 0.2334 -> 0.2484` (hitting `25001` iters at `(64,34,64)`), because (a) the first cell midpoint $s_0 = 2.5/N_\sigma$ stayed above `s_core = 0.04` until $N_\sigma > 62$, under-integrating the $s^{-2/3}$ kernel at $\mathcal{O}(h^{1/3})$ alongside the kinked `max(s, 0.04)` and unresolved `w_s = 0.12`, (b) `dJ/dr` used 1st-order boundary differencing at `r_in`, and (c) fixed-`omega = 1.82` point-SOR stalled at `beta_wall = 0`.
- **Upgraded 3D cone PDE numerics:** (1) smooth $C^\infty$ frequency mapping $s = S_{\max} u^3$ ($u$ uniform), cancelling $\phi(s)\,ds \propto s^{-2/3}\,ds = 3\,du$ exactly and placing multiple cells inside $s < 0.04$; (2) smooth $C^\infty$ regularization $s_{\rm eff} = \sqrt{s^2 + 0.04^2}$; (3) flux-consistent radial gradient (exact discrete integration by parts); and (4) **exact SPD $k$-line SSOR Preconditioned Conjugate Gradient (PCG)** converging every single run to `rel_res < 1e-12` (zero iteration-cap hits, Gauss-divergence flux conservation `< 1e-8`).
- **Exact 3D polar-cone MMS analytic benchmark** ($J_{\rm ex} = \cos(\frac{\pi(r-r_{\rm in})}{2(r_{\rm out}-r_{\rm in})})\cos(\frac{\pi\theta}{2\theta_c})\cos(\frac{\pi s}{2S_{\max}})$ on stretched $s = S_{\max} u^3$, SymPy axis limit $-2a^2$): `L_inf = [0.06074, 0.01985, 0.005735, 0.002657]` on `(8,4,8), (16,8,16), (32,16,32), (48,24,48)` (`15, 29, 55, 82` PCG iters, `rel_res < 1e-12`), observed orders **`[1.6137, 1.7913, 1.8973]`** cleanly approaching second order.
- **6-level stretched-$u^3$ 3D polar-cone PDE refinement of the $s_{\rm core} = 0.04$-regularized problem** ($\theta_c = 20^\circ$, $\beta_{\rm wall} = 100$, $a\tau_0 = 10^3$, $p_d = 10^{-6}$, fixed $s_{\rm core} = 0.04$):

| Grid $(N_r, N_\theta, N_\sigma)$ | $M_F$ ($s_{\rm core}=0.04$) | $f_{\rm polar, esc}$ | $\bar{x}_{\rm esc}$ | PCG iters | `rel_res` |
|---:|---:|---:|---:|---:|---:|
| `(12, 6, 12)` | `0.230006` | `7.585e-5` | `6.3075` | `27` | `5.47e-13` |
| `(16, 8, 16)` | `0.225431` | `6.591e-5` | `6.3149` | `35` | `9.56e-13` |
| `(24, 12, 24)` | `0.221505` | `5.912e-5` | `6.3227` | `53` | `6.23e-13` |
| `(32, 16, 32)` | `0.219794` | `5.680e-5` | `6.3259` | `70` | `8.04e-13` |
| `(48, 24, 48)` | `0.218359` | `5.516e-5` | `6.3283` | `105` | `7.25e-13` |
| `(64, 32, 64)` | `0.217789` | `5.458e-5` | `6.3292` | `139` | `9.65e-13` |

- **Formal Richardson extrapolation & Roache GCI (discretization error of the fixed $s_{\rm core}=0.04$-regularized problem only):**
  - `(12, 24, 48)`: $p_{\rm obs} = 1.434$, $M_F^\infty(s_{\rm core}=0.04) = 0.21651$, **`GCI_fine = 1.06%`**.
  - `(16, 32, 64)`: $p_{\rm obs} = 1.491$, $M_F^\infty(s_{\rm core}=0.04) = 0.21668$, **`GCI_fine = 0.635%`** (finest pair `48->64` differs by `0.262%`; the two extrapolated limits agree to **`0.08%`**).
  - **Scope caveat (Revision 3):** $M_F^\infty = 0.21668$ and `GCI_fine = 0.635%` quantify **only the spatial/frequency grid error of the $s_{\rm core} = 0.04$-regularized problem** and do **not** bound the dependence on $s_{\rm core}$.
- **Core regularization (`s_core`) justification, sensitivity, and $s_{\rm core}\to 0$ scaling (`cone_s_core_sensitivity`, `cone_s_core_sensitivity_48`, `cone_conv_scw`):**
  In the pure-wing coordinate $s = \sqrt{2/27}\,\pi x^3 / (a\tau_0)$, the Voigt profile obeys $\phi(s)\propto s^{-2/3}$ and destruction obeys $\kappa(s) = 3p_d\phi^2\tau_0^2 \propto s^{-4/3}$ (non-integrable at $s=0$), so a finite Doppler-core cutoff is mandatory. Solving $e^{-x^2}/\sqrt{\pi} = a/(\pi x^2)$ at $T = 10^4\,\mathrm{K}$ ($a = 4.71696\times 10^{-4}$) gives **`x_cw = 3.254474`**; at $a\tau_0 = 10^3$, **`s_cw = 0.029473`** (so $s_{\rm core} = 0.04$ sits at $x = 3.6032$, `10.7%` above $x_{\rm cw}$). However, at the snowplow optical depth $a\tau_0 = 2.280\times 10^8$, **`s_cw = 1.2924e-7`** $\ll 0.04$. Holding all other parameters fixed ($\theta_c=20^\circ, \beta_{\rm wall}=100, a\tau_0=10^3, p_d=10^{-6}$, all `rel_res <= 8.05e-13`):

| $s_{\rm core}$ | $x_{\rm core}$ | $M_F$ `(32,16,32)` | $M_F$ `(48,24,48)` | $f_{\rm polar, esc}$ `(32)` | $\bar{x}_{\rm esc}$ `(32)` |
|---:|---:|---:|---:|---:|---:|
| `0.080000` | `4.5398` | `0.174923` | — | `5.6797e-5` | `6.3259` |
| `0.040000` | `3.6032` | `0.219794` | `0.218359` | `5.6796e-5` | `6.3259` |
| `0.029473` ($s_{\rm cw}$) | `3.2545` | `0.237878` | `0.236388` | `5.6796e-5` | `6.3259` |
| `0.020000` | `2.8599` | `0.258939` | — | `5.6796e-5` | `6.3259` |
| `0.010000` | `2.2699` | `0.291117` | `0.289667` | `5.6795e-5` | `6.3259` |
| `0.005000` | `1.8016` | `0.316773` | `0.315553` | `5.6795e-5` | `6.3259` |
| `0.002500` | `1.4299` | `0.336874` | `0.336050` | `5.6794e-5` | `6.3259` |

  - Because wall diffusion dominates over $\kappa$ at $a\tau_0 = 10^3, p_d = 10^{-6}$, `f_polar,esc` and `x_bar` vary by `< 0.006%` across a `32x` change in $s_{\rm core}$, while $M_F(s_{\rm core})$ obeys the exact near-source integral deficit $\int_0^\infty [t^{-2/3} - (t^2+1)^{-1/3}]\,dt = 2.2405026 \Rightarrow M_F(0) - M_F(s_{\rm core}) \propto s_{\rm core}^{1/3}$. Extrapolating the finest dyadic pair `(0.005, 0.0025)` by $s_{\rm core}^{1/3}$ gives **$M_F(s_{\rm core}\to 0) \approx 0.4142$** at `(32,16,32)` and **`0.4149`** at `(48,24,48)` (nearly double the $s_{\rm core}=0.04$ value).
  - Repeating `r=2` refinement `(16,8,16)-(32,16,32)-(64,32,64)` right at the physical Doppler-core cutoff **$s_{\rm core} = s_{\rm cw}(10^3) = 0.029473$** gives `0.243642 -> 0.237878 -> 0.235794` ($p_{\rm obs} = 1.467$, $M_F^\infty(s_{\rm cw}) = 0.23461$, `GCI_fine = 0.626%` for that fixed-$s_{\rm cw}$ problem).
  - **Snowplow-regime `s_core` sensitivity of dimensionless wall-leakage ratios (`cone_sp_cap_s_core`, `cone_sp_filled_s_core`, $a\tau_0 = 2.280\times 10^8, p_d = 4\times 10^{-9}$, `(24,16,24)`):** as $s_{\rm core}/L_r$ decreases `16x` (`0.08 -> 0.04 -> 0.02 -> 0.01 -> 0.005`), absolute $M_F$ rises substantially (`730.6 -> 1023.3` refl / `543.9 -> 778.7` dir for the thin cap; `863.0 -> 1270.7` refl / `10.66 -> 19.18` dir for the filled cone), whereas the **Dirichlet/reflecting leakage ratios** move by only `2.2%` for the thin cap (`0.74450 -> 0.75092 -> 0.75546 -> 0.75867 -> 0.76096`) and stay within `0.01235 -> 0.01509` for the filled cone (`0.01338` at `0.04`). Reaching the physical snowplow cutoff $s_{\rm cw} = 1.292\times 10^{-7}$ requires core-resolved 3D Ly$\alpha$ RT rather than a wing-only PDE.
- **Wall BC sweep at `(32, 16, 32)`, $s_{\rm core}=0.04$** (all `rel_res < 1e-12`, including `beta_wall = 0` in `427` PCG iters): `M_F = 15.3610` ($\beta=0$) $\to$ `2.4984` (`1`) $\to$ `0.4298` (`10`) $\to$ `0.2198` (`100`, **`69.9x`**) $\to$ `0.1969` ($\infty$, **`78.0x`**).

**Independent verification 2d (3D resonant Ly$\alpha$ Monte Carlo, $\tau_0 = 100$, $a = 0.01$).**
- Cone $\theta_c = 20^\circ$, reflecting wall: `N_scatt = 216.7`, `<|x|> = 1.942`, `M_F = 12.72`, `f_polar = 1.000`, `f_wall = 0.000`.
- Cone $\theta_c = 20^\circ$, absorbing wall: `N_scatt = 4.4`, `M_F = 1.37`, `f_polar = 0.000`, `f_wall = 1.000` (independently confirming order-of-magnitude absorbing-wall suppression in a filled cone).
- Slab brute-force vs core-skip (`x_cw = 1.0`): `N_scatt = 445.5` vs `20.6` (`21.6x` speedup), `<|x|> = 2.191` vs `2.820`, `M_F = 10.50` vs `2.41` (core-skipping omits random-walk core flips at moderate $a\tau_0 = 1$).

---

## Theorem 3 — Non-Monotonic Destruction Window, Snowplow Scaling, Conditional Breakout, and Boundary Sensitivity

**Proposition 3a (Exact analytic laws).**
Verified by SymPy:
- Matzner & McKee (1999) angular outflow normalization: $\int_0^1 (1-\mu^2+\theta_0^2)^{-1}\,d\mu = \operatorname{atanh}(1/\sqrt{1+\theta_0^2})/\sqrt{1+\theta_0^2}$.
- **Non-monotonic destruction peak & Lambert-$W$ breakout window:** For $f_{\rm Edd}(y) = \eta y e^{-\beta y}$ ($y = N_{\rm HI}^{1/3}$), the unique global maximum is at $y_* = 1/\beta$, $f_{\max} = \eta/(\beta e)$ ($f''(y_*) = -\eta\beta/e < 0$), with super-Eddington window $[-W_0(-\beta/\eta)/\beta,\; -W_{-1}(-\beta/\eta)/\beta]$ whenever $\eta/(\beta e) \ge 1$ (demo $\eta=12,\beta=2$: $f_{\max} = 2.2073$, column span `2659.78x`).
- Snowplow similarity exponents in $\rho \propto r^{-p}$: momentum-driven $R \propto t^{2/(4-p)}$; energy-driven $R \propto t^{3/(5-p)}$ ($p=0 \Rightarrow 3/5$, Weaver et al. 1977).
- Equatorial shadow: isotropic infall fraction surviving outside a bipolar cone of half-angle $\theta_{\rm break}$ is $\cos\theta_{\rm break}$ (max geometric cut $1 - \cos 20^\circ = 6.03\%$).

**Proposition 3b (Uncapped snowplow milestones, conditional wall-leakage threshold, and boundary/opening sensitivity).**
Using exact Nebrin et al. (2025, `arXiv:2409.19288v2`) Eqs. (67)–(70), (105)–(107), (110) with $\mathcal{P} = \sqrt{6\pi p_d \tau_{\rm cl}}/2$ and two-photon equilibrium ceiling $A_{2s}/(3A_{21}) = 4.37730\times 10^{-9}$, we parameterize $M_{F,\rm eff} = 1 + M_{F,\rm sph}\cdot\mathcal{L}$ explicitly by `leak_fac` $\mathcal{L}$ (no hidden magic constants), **remove the round-1 `2000 au` radius cap**, and linearly interpolate separate milestone crossings $t_{\rm break}(r_B)$, $t_{\rm break}(R_{\rm disk} = 500\,\mathrm{au})$, and $t(2000\,\mathrm{au}), v(2000\,\mathrm{au})$.

**Correction of round-1 headline snowplow numbers (`round1_repro_cap2000` & `diag_64184431.out`):**
In round-1 (`leak_fac = 0.827315` retired ansatz, `R_cap = 2000 au`), `3.424 yr` was the crossing of **`r_B = 98.3 au`**, whereas **`R_disk = 500 au`** was crossed at **`21.836 yr`** (`21.460 yr` linearly interpolated), **`2000 au`** was first reached at **`113.484 yr`** with **`v = 69.541 km/s`**, and **`42.267 km/s`** was the 25-kyr speed held artificially at the `2000 au` cap. Likewise, **`2.31%`** accretion reduction was a cap artifact freezing `theta_open`. Both `42.27 km/s` and `2.31%` are **withdrawn** as headline claims.

**Exact conditional breakout threshold (`leak_fac_thresholds`, `leak_threshold_grid`, past $R_{\rm disk} = 500\,\mathrm{au}$):**
At the baseline reference point **$R_{\rm init} = 1.0\,\mathrm{au}$** (`R_in = 0.5 au`), **$f_{\rm H_2} = 10^{-4}$**, **$T_{\rm Ly\alpha} = 10^4\,\mathrm{K}$**, $M_0 = 60\,M_\odot$, $\dot{M}_0 = 10^{-3}\,M_\odot\,\mathrm{yr}^{-1}$, $n_{1\,\mathrm{au}} = 2\times 10^{11}\,\mathrm{cm}^{-3}$, $f_{\rm jet} = 0.10$, $v_{\rm jet} = 300\,\mathrm{km\,s}^{-1}$, $\theta_c = 20^\circ$:
- **`jet_plus_lya`:** breaks out **only conditional on $(R_{\rm init}, f_{\rm H_2}, T_{\rm Ly\alpha}, p_{d,\rm HI})$** — specifically, at $(1.0\,\mathrm{au}, 10^{-4}, 10^4\,\mathrm{K})$, **if and only if** $\mathcal{L} \ge \mathbf{0.6891}$ at $p_{d,\rm HI} \in \{0, 4\times 10^{-9}\}$ (**$\mathbf{0.7119}$** at $p_{d,\rm HI} = 10^{-8}$). Across `leak_fac_sweep`, `0.00..0.68` stay trapped (`0.50 au`) and `0.70..1.00` break out past $r_B$, $R_{\rm disk}$, and $2000\,\mathrm{au}$.
- **`lya_only` (no jet):** at $(1.0\,\mathrm{au}, 10^{-4}, 10^4\,\mathrm{K})$, requires $\mathcal{L} \ge 1.6102$ ($1.6634$ at $10^{-8}$), so Ly$\alpha$ alone stays trapped (`f_Edd,init = 0.9986`). However, in **fully dissociated HI gas ($f_{\rm H_2} = 0$)** at $1.0\,\mathrm{au}$, `lya_only` breaks out for **$\mathcal{L} \ge 0.5597$** ($0.7757$ at $f_{\rm H_2} = 10^{-5}$; $4.2865$ at $10^{-3}$).
- **Dependence of $\mathcal{L}_{\rm crit}$ on initial shell radius $R_{\rm init}$ and $f_{\rm H_2}$ (`leak_threshold_grid`, `jet_plus_lya`, $p_{d,\rm HI} = 4\times 10^{-9}$, $T_{\rm Ly\alpha} = 10^4\,\mathrm{K}$, `R_in = 0.5 au`):**

| $R_{\rm init}$ (au) | $f_{\rm H_2}=0$ | $10^{-6}$ | $10^{-5}$ | $10^{-4}$ (ref.) | $3\times 10^{-4}$ | $10^{-3}$ | $F_{\rm jet}/F_{\rm bind,init}$ ($10^{-4}$) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.60` | `0.3628` | `0.3810` | `0.5055` | **`1.0585`** | `1.6660` | `2.8376` | `0.7775` |
| `0.75` | `0.3095` | `0.3249` | `0.4303` | **`0.8979`** | `1.4112` | `2.4009` | `0.8149` |
| `1.00` (ref.) | **`0.2395`** | `0.2513` | `0.3319` | **`0.6891`** | `1.0808` | **`1.8351`** | `0.8917` |
| `1.50` | `0.1465` | `0.1536` | `0.2021` | `0.4161` | `0.6502` | `1.1005` | `1.0459` |
| `2.00` | `0.0873` | `0.0915` | `0.1200` | **`0.2456`** | `0.3826` | `0.6459` | `1.1867` |
| `3.00` | `0.0146` | `0.0153` | `0.0199` | `0.0404` | `0.0627` | `0.1054` | `1.4323` |
| `5.00` | `0.0000` | `0.0000` | `0.0000` | **`0.0000`** | `0.0000` | `0.0000` | `1.8321` |

- **Physical origin & justification (and honest caveats) of $R_{\rm init} = 1.0\,\mathrm{au}$ and $f_{\rm H_2} = 10^{-4}$:**
  1. **Why $\mathcal{L}_{\rm crit}$ drops sharply with $R_{\rm init}$:** For $n\propto r^{-3/2}$, $F_{\rm ram} \propto R^{-1/2}$ drops monotonically while $F_{\rm jet}$ is constant, and $F_{\rm grav}\propto (R^{3/2}-R_{\rm in}^{3/2})/R^2$ peaks near $4^{2/3} R_{\rm in} = 1.260\,\mathrm{au}$ (`8.73e27 dyn` at `1.5 au`) before falling as $R^{-1/2}$ (so even though $F_{\rm jet}/F_{\rm bind,init} = 1.0459$ at `1.5 au`, subsequent shell mass growth keeps $\mathcal{L}_{\rm crit} > 0$ until $R_{\rm init} \gtrsim 3.2\,\mathrm{au}$). Physically, $R_{\rm init} = 1.0\,\mathrm{au} \approx 215\,R_\odot$ is of order the bloated Pop III protostellar radius ($100\text{--}200\,R_\odot$) / inner disk scale height rather than a uniquely fixed launch radius; **therefore we do not claim $\mathcal{L}_{\rm crit} = 0.6891$ is independent of $R_{\rm init}$**.
  2. **Why $f_{\rm H_2} = 10^{-4}$ dominates destruction (and interacts with $p_{d,\rm HI}$ & $T_{\rm Ly\alpha}$):** At $T_{\rm Ly\alpha} = 10^4\,\mathrm{K}$ (and $5000\,\mathrm{K}$), Nebrin et al. (2025) Eq. (110) hits its saturation cap $p_{{\rm H}_2,B\text{--}X}/f_{\rm H_2} = 6.500\times 10^{-4}$. Thus $f_{\rm H_2} = 10^{-4}$ (a representative *upper/conservative* primordial residual fraction, not guaranteed in hot $10^4\,\mathrm{K}$ collisionally/photodissociated gas) yields $p_{{\rm H}_2,B\text{--}X} = 6.500\times 10^{-8}$, **`14.8x`** above the two-photon collisional ceiling $A_{2s}/(3A_{21}) = 4.377\times 10^{-9}$. In `leak_threshold_pd_interact` ($R_{\rm init}=1.0\,\mathrm{au}, T_{\rm Ly\alpha}=10^4\,\mathrm{K}$), $p_{d,\rm HI}=0$ and $4\times 10^{-9}$ give identical $\mathcal{L}_{\rm crit}$ because dense-gas collisions already saturate at `4.377e-9`, while $p_{d,\rm HI}=10^{-8}$ raises $\mathcal{L}_{\rm crit}$ by `+34.4%` at $f_{\rm H_2}=0$ (`0.2395 -> 0.3219`), `+17.0%` at $10^{-5}$ (`0.3319 -> 0.3884`), and only `+3.3%` at $10^{-4}$ (`0.6891 -> 0.7119`). Across $T_{\rm Ly\alpha}$ at $(1.0\,\mathrm{au}, 10^{-4}, 4\times 10^{-9})$ (`leak_threshold_Tlya_sweep`), Eq. (110) collapses exponentially below `3000 K`: `500 K -> 0.1526` ($p_{{\rm H}_2}=3.87\times 10^{-18}$), `1000 K -> 0.1685` ($2.21\times 10^{-12}$), `3000 K -> 0.3782` ($1.90\times 10^{-8}$), `5000 K -> 0.6325` ($6.50\times 10^{-8}$), `10000 K -> 0.6891` ($6.50\times 10^{-8}$, higher than `5000 K` because $a\tau_0\propto T^{-1}$).
- **Combined conditional statement:** At the conservative reference point $(R_{\rm init}=1.0\,\mathrm{au}, f_{\rm H_2}=10^{-4}, T_{\rm Ly\alpha}=10^4\,\mathrm{K})$, `jet_plus_lya` breakout requires $\mathcal{L} \ge 0.6891$ (`0.7119` at $p_{d,\rm HI}=10^{-8}$): it succeeds for a reflecting HI wall (`1.000`), pure wing-loss HI wall (`0.871–0.9995`), or thin shell cap even with a black wall (`0.745–0.761` across $s_{\rm core}/L_r\in[0.005,0.08]$; `0.726–0.862` modal), and fails for a thick cylinder (`0.450`) or filled cone with absorbing walls (`0.166` at $\beta_{\rm wall}=1$, `0.012–0.015` at $\beta_{\rm wall}=\infty$). Moving to larger $R_{\rm init} \gtrsim 1.5\,\mathrm{au}$, lower $f_{\rm H_2} \lesssim 10^{-5}$, or cooler gas $T_{\rm Ly\alpha} \lesssim 3000\,\mathrm{K}$ relaxes $\mathcal{L}_{\rm crit}$ to `0.00–0.42`, whereas smaller $R_{\rm init} = 0.60\,\mathrm{au}$ or larger $f_{\rm H_2} = 10^{-3}$ pushes $\mathcal{L}_{\rm crit}$ above `1.0` (`1.059–2.838`, trapping even reflecting walls).

**Uncapped 25-kyr scenarios ($M_0=60\,M_\odot$, $\dot{M}_0=10^{-3}\,M_\odot\,\mathrm{yr}^{-1}$, $n_{1\,\mathrm{au}}=2\times 10^{11}\,\mathrm{cm}^{-3}$, $R_{\rm init}=1.0\,\mathrm{au}$, $f_{\rm H_2}=10^{-4}$, $T_{\rm Ly\alpha}=10^4\,\mathrm{K}$):**

| Scenario ($\mathcal{L}$) | Breakout | $t_{r_B}$ (yr) | $t_{500\,\rm au}$ (yr) | $t_{2000\,\rm au}$ (yr) | $v_{2000\,\rm au}$ (km/s) | $R_{\rm end}$ (au) | $v_{\rm end}$ (km/s) | $f_{\rm Edd,init}$ | $M_{F,\rm peak}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `ion_only` | No | — | — | — | — | `0.50` | `0.00` | `0.000` | `1.00` |
| `jet_only` | No | — | — | — | — | `0.50` | `0.00` | `0.000` | `1.00` |
| `lya_only_cap_face` (`0.8615`) | No | — | — | — | — | `0.50` | `0.00` | `0.862` | `74.55` |
| `lya_only_refl` (`1.0000`) | No | — | — | — | — | `0.50` | `0.00` | `0.999` | `86.37` |
| `jet_lya_cyl_abs` (`0.4497`) | No | — | — | — | — | `0.50` | `0.00` | `0.455` | `39.40` |
| `jet_lya_cap_unif` (`0.7261`) | Yes | `3.696` | `22.481` | `116.802` | `67.26` | `161,783` | `25.78` | `0.728` | `70.74` |
| **`jet_lya_cap_face`** (`0.8615`) | **Yes** | **`3.335`** | **`21.161`** | **`111.088`** | **`70.46`** | **`167,661`** | **`26.79`** | `0.862` | **`83.76`** |
| `jet_lya_refl` (`1.0000`) | Yes | `3.108` | `20.084` | `106.076` | `73.60` | `173,357` | `27.77` | `0.999` | `97.06` |
| `jet_lya_pd1e8` (`0.8615`, $10^{-8}$) | Yes | `3.386` | `21.358` | `111.885` | `70.01` | `166,999` | `26.69` | `0.835` | `81.63` |
| `dense_jet_plus_lya` ($10^{12}$) | No | — | — | — | — | `0.50` | `0.00` | `0.148` | `64.15` |
| `bloated_lya_only` ($6\times 10^{-3}$) | No | — | — | — | — | `0.50` | `0.00` | `0.116` | `74.44` |

Adaptive-CFL RK4 halving (`cfl = 0.05, 0.025, 0.0125`) on uncapped `jet_lya_cap_face` gives finest-pair relative differences **`7.16e-7`** ($t_{r_B}$), **`1.57e-6`** ($t_{500\,\rm au}$), **`9.60e-6`** ($v_{2000\,\rm au}$), **`6.91e-10`** ($R_{\rm end}$), and **`7.03e-10`** ($v_{\rm end}$).

**Outer boundary cap & opening-angle sensitivity (`boundary_and_opening_sensitivity`, $\mathcal{L} = 0.8615$):**
- Holding `R_cap = 1000 / 2000 / 5000 / 20000 au / uncapped` under `log10(R/r_B)/2 * theta_c` yields 25-kyr accretion reduction **`1.03%` / `2.31%` / `4.02%` / `5.98%` / `5.98%`** (at `1000 au`, artificial clamping also triggers spurious negative-velocity fallback to `0.50 au`).
- Uncapped opening-angle laws yield: `log10(R/r_B)/2 * theta_c -> 5.98%`, `step at r_B -> 6.03%`, `step at R_disk -> 6.03%`, `open_none -> 0.00%`. Thus the accretion reduction is not uniquely predicted by a 1.5D fixed-cone model; only the isotropic-infall geometric ceiling $1 - \cos\theta_c$ (`6.03%` at $\theta_c = 20^\circ$) is exact.
- Truncating `rho_env = 0` beyond `500 au` or `2000 au` drops ram braking to zero while keeping constant `p_jet_cone`, producing unphysical non-relativistic acceleration (`7.0e4` / `9.4e3 km/s`); we exclude those truncated-vacuum speeds from physical claims and note the sustained $r^{-3/2}$ envelope provides ram braking in the uncapped model.

---

## Theorem 4 — Audit of Legacy Synthetic Forward Archive (`PC-3806`)

The legacy exploratory forward model computes $\int_0^R 10 c^2 x^2 (0.08 + x^2)^{-2}\,dx$. SymPy proves the exact antiderivative $10 c^2 [\arctan(R/\sqrt{a_0})/(2\sqrt{a_0}) - R/(2(a_0+R^2))]$ ($a_0 = 0.08$): at $(R, c) = (0.5, 1.0)$, exact `11.091691241221323` vs 128-midpoint `11.091811547500338` (`rel_err = 1.085e-5`). Reproducing all `8` cases (`16,384` realizations, `failed=0`) confirms `P(R_end > 0.5) = 0.00000` for cases `0..3` (`lya = 0`) and `0.00195, 0.06055, 0.16064, 0.30615` for cases `4..7`. SymPy proves the smooth RHS has $g'(c) = -(f+j+5le^{-5c}) < 0$ everywhere (unique equilibrium, no smooth fold bifurcation); the discontinuous Heaviside switch `-0.2*c*(radius>0.5)` alone drives the apparent bistable jump. Seven defects (`D1–D7` in `data/legacy_audit.json`) are cataloged.

---

## Dynamic Primary-Source Audit (`data/literature_audit.json`)

Strictly separated into `10` `checked_by_calculation` entries (`4` flagged, zero hardcoded booleans) and `19` `manual_reading_only` entries (12 verified arXiv PDFs extracted, 8 PNG pages visually inspected, 7 classic DOIs verified via Crossref):
- **`AUD-01` (flagged, `-6.99%`):** Chen et al. (2026, `arXiv:2604.00197v3`) Eq. (14) prints $N_{\rm HI,max} \simeq 7\times 10^{24}\,\mathrm{cm}^{-2}$ vs exact pure-H `6.510e24 cm^-2` (printed rounds up by `+7.5%`, exact is `-6.99%` relative to `7e24`).
- **`AUD-02` (flagged, `-29.32%`):** Including primordial He ($X = 0.76$) lowers Eq. (14) to `4.948e24 cm^-2`, before $2p\to 2s$ destruction.
- **`AUD-05` (flagged, `-55.90%`):** Nebrin et al. (2025, `arXiv:2409.19288v2`) Eq. (110) gives `4.41e-8` at $T = 1000\,\mathrm{K}$ vs rough prose `~1e-7`.
- **`AUD-06` (flagged, `+75.61%`):** Order-of-magnitude recoil estimate $1/(a_{100} x_{\rm rec}^3) = 1.30\times 10^{10}$ vs printed `7.4e9` at $T = 100\,\mathrm{K}$.
- Unflagged checks match `Gamma(4/3) = 0.89297951` vs `0.89298`, `eta_s(1) = 0.5335` vs `0.51`, Meziani et al. (2026) `H/R = 0.1188` (`mu=1.22`) vs `0.1`, Keto `r_esc/r_B = 4.0`, Schaerer (2002) $100\,M_\odot$ `13.18 L_bol/c` inside Nebrin et al. (2026) `2–16`, and `3.51/0.51 = 6.882` vs `~6.9`.
