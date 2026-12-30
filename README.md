# PC-003806: Escape Mechanism of Gravitationally Trapped H II Regions from Dense Population III Protostellar Accretion Disks

**Partial result (Revision 3)** toward [PC-003806](https://openrsi.foundation/openrsi-physics/commons/p/PC-003806/) (`astrophysics` / `stars-and-nucleosynthesis`, `research_frontier`, no checking program).

## Summary

We present an exact analytical, high-precision certified, and multi-method numerical framework characterizing when magnetically driven polar jets/outflows, resonant Lyman-$\alpha$ (Ly$\alpha$) radiation pressure (including $2p \to 2s$ collisional two-photon quenching, $\mathrm{H}_2$ $B\text{--}X$ overlap destruction, and polar-cavity wall leakage), or their combination break a gravitationally trapped H II region out of a dense Population III protostellar accretion disk:

1. **Theorem 1 — Transonic Keto–Bondi–Parker flow & resolved inner injection:** Exact Lambert-$W$ branches of $w - \ln w = 4\ln\xi + 4/\xi - 3$, sonic-point Taylor expansions through $\mathcal{O}(\delta^5)$, logarithmic inner-injection divergence for Bondi free-fall ($p=3/2$), and exact $\operatorname{erfc}$ Gaussian disk vertical recombination ratio (`21.6059` at $z_0 = 0.2H$ vs $2.0H$). ISO C++17 matches 80-dps `mpmath` to **`2.83e-15`**.
2. **Theorem 2 — Resonant Ly$\alpha$ transfer, derived wall-leakage brackets, regularized 3D cone PDE (`s_core = 0.04`, GCI `0.635%` + `s_core` sweep), & 3D Monte Carlo:** Exact Voigt wing moments, Harrington–Neufeld coordinate $\sigma(x) = \sqrt{2/27}\,\pi x^3/a$, slab peak root $u\tanh u = 2/3$ ($u = 0.91900173338143$), slab force-multiplier prefactor $C_{M_F} = 1.82745118594663$, Faddeeva Voigt accuracy **`5.63e-13`**, and conical Legendre eigenvalues ($\nu_1(20^\circ) = 6.38323468328431$, $k_1/\pi = 3.48635$). Retiring round-1's uncalibrated `(1 + 0.12*nu1)^(-1/3)` ansatz, we derive exact cylindrical-pillbox Bessel modal leakage (`L_cap,face = 0.86155`, `L_cap,unif = 0.72608` at $\Delta r/R = 0.1, \theta_c = 20^\circ$; thick cylinder `0.44974`; filled-cone Green's function `0.03031` at $r_s/R = 0.16$) and calibrate directly via 3D PDE at snowplow optical depth ($a\tau_0 = 2.280\times 10^8$, $p_d = 4\times 10^{-9}$: thin cap `0.9995` wing-loss to `0.7509` black wall, ratio `0.7445–0.7610` across $s_{\rm core}/L_r\in[0.005,0.08]$; filled cone `0.8713` wing-loss to `0.0134` black wall, ratio `0.0124–0.0151`). Upgrading the 3D polar-cone PDE to a smooth stretched $s = S_{\max} u^3$ grid, smooth $s_{\rm eff} = \sqrt{s^2+s_{\rm core}^2}$, flux-consistent radial gradient, and exact SPD $k$-line SSOR-PCG (`rel_res < 1e-12`) yields 3D MMS orders `[1.614, 1.791, 1.897]`. For the **fixed $s_{\rm core} = 0.04$-regularized problem** (adjacent to $s_{\rm cw}(10^3)=0.02947$, $x_{\rm cw}=3.2545$), 6-level refinement `(12,6,12)..(64,32,64)` yields $M_F^\infty = 0.21668$ with grid-only **`GCI_fine = 0.635%`** (`48->64` diff `0.262%`; vs $M_F^\infty(s_{\rm cw}) = 0.23461$, `GCI_fine = 0.626%`). Sweeping `s_core` from `0.08` down to `0.0025` at `(32,16,32)` (verified at `(48,24,48)`) shifts $M_F$ from `0.174923` to `0.336874` (`s_core^(1/3)` limit `~0.4142`, while `f_esc` and `x_bar` change by `<0.006%`), so the quoted GCI covers only discretization error at fixed $s_{\rm core}=0.04$. Independent 3D Monte Carlo confirms filled-cone absorbing-wall suppression (`12.72 -> 1.37`).
3. **Theorem 3 — Uncapped snowplow milestones, conditional breakout in `(L, R_init, f_H2, T_lya, pd_HI)`, & boundary sensitivity:** Removing round-1's `2000 au` cap (which caused the withdrawn `42.27 km/s` and `2.31%` cap artifacts), we report separate milestones at $M_* = 60\,M_\odot$, $\dot{M}_0 = 10^{-3}\,M_\odot\,\mathrm{yr}^{-1}$, $n_{1\,\mathrm{au}} = 2\times 10^{11}\,\mathrm{cm}^{-3}$, $f_{\rm jet} = 0.10$, $v_{\rm jet} = 300\,\mathrm{km\,s}^{-1}$, $\theta_c = 20^\circ$: at the reference point **$(R_{\rm init}=1.0\,\mathrm{au}, f_{\rm H_2}=10^{-4}, T_{\rm Ly\alpha}=10^4\,\mathrm{K})$**, **`jet_plus_lya` breakout is conditional on `leak_fac >= 0.6891`** (`0.7119` at $p_{d,\rm HI} = 10^{-8}$; `lya_only` needs `1.6102`). Across our 42-point `(R_init, f_H2)` threshold grid, `L_crit` spans **`1.0585 -> 0.8979 -> 0.6891 -> 0.4161 -> 0.2456 -> 0.0404 -> 0.0000`** for $R_{\rm init} = 0.60, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0\,\mathrm{au}$ (`f_H2 = 1e-4`), and **`0.2395 -> 0.2513 -> 0.3319 -> 0.6891 -> 1.0808 -> 1.8351`** for $f_{\rm H_2} = 0, 10^{-6}, 10^{-5}, 10^{-4}, 3\times 10^{-4}, 10^{-3}$ (`R_init = 1.0 au`; at $f_{\rm H_2}=0$, `lya_only` breaks out at `0.5597`, and below `3000 K` Eq. (110) collapses so `T_lya = 500/1000/3000 K` give `L_crit = 0.1526/0.1685/0.3782`). For $\mathcal{L}=0.8615$ at $(1.0\,\mathrm{au}, 10^{-4}, 10^4\,\mathrm{K})$, `jet_plus_lya` reaches $r_B = 98.3\,\mathrm{au}$ at **`3.335 yr`**, $R_{\rm disk} = 500\,\mathrm{au}$ at **`21.161 yr`**, `2000 au` at **`111.088 yr`** (**`70.46 km/s`**), and **`167,661 au`** (**`26.79 km/s`**) at `25 kyr` (RK4 halving diff $\le 9.6\times 10^{-6}$). Accretion reduction depends on outer cap (`1.03%–5.98%`) and opening-angle law (`0.00%–6.03%`, geometric ceiling $1-\cos 20^\circ = 6.03\%$).
4. **Theorem 4 — Legacy synthetic archive audit:** Exact $\arctan$ demand integral (`11.091691241221323` vs `11.091811547500338`, `rel_err = 1.085e-5`), full 16,384-realization reproduction, and proof that the smooth legacy RHS has $g'(c) < 0$ everywhere (apparent breakout jump comes solely from `-0.2*c*I(radius>0.5)`).
5. **Primary-source literature audit:** `10` computed checks (`4` flagged, including Chen et al. 2026 Eq. (14) `7e24` vs exact pure-H `6.51e24` and He-included `4.95e24 cm^-2`) plus `19` manual-reading entries (8 PDF pages visually inspected).

## Relationship to Prior Submission `#8386`

Prior open submission `#8386` (26 Dec 2026, `needs-changes`) ran a 2D axisymmetric disk-cavity Ly$\alpha$ Fokker–Planck model whose finest-grid Eddington ratio drifted `0.788 -> 0.559` without converging, plus `0.25 kyr` 2D isothermal hydro with parameterized Ly$\alpha$ force. Our independent study complements `#8386` with exact closed-form symbolic theorems, 80-dps Arb/mpmath certificates, exact `O(h^2)` 2D/3D PDE benchmarks, a fixed-$s_{\rm core}=0.04$ GCI-certified (`0.635%` grid error) 6-level stretched-grid SPD PCG 3D polar-cone PDE with explicit `s_core` sensitivity, derived modal wall-leakage brackets with `(R_init, f_H2, T_lya, pd_HI)`-conditional breakout thresholds, independent 3D resonant Ly$\alpha$ Monte Carlo, and exact Nebrin et al. (2025) destruction physics.

## Honest Scope

Strictly a **partial result** on `PC-003806`. Core-resolved 3D Ly$\alpha$ RT neutral-wall albedo at $\tau_0 \sim 5\times 10^{11}$, self-consistent 3D non-ideal RMHD with sub-au jet launching, disk fragmentation, multi-frequency ionizing + time-dependent 3D Ly$\alpha$ RHD over `10–100 kyr`, and a definitive Population III IMF remain open.

## Repository Layout

- `proof.md` — Complete derivations, theorems, numerical tables, GCI study, conditional thresholds, and limitations.
- `log.md` — Chronological build, bug-catch, round-1 revision, and Slurm verification log.
- `src/exact_symbolic_proofs.py` — SymPy 1.14.0 proofs for Theorems 1–4 (including pillbox, spherical Bessel, and 3D MMS axis limit).
- `src/pop3_solver.cpp` — Zero-dependency ISO C++17 solver (`-std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror`).
- `src/arb_certify.py` — 80-dps `mpmath` / `python-flint` Arb certifications, Richardson/GCI checks, and C++17 cross-check.
- `src/audit_legacy.py` — Read-only audit of the 16,384-realization legacy synthetic archive.
- `src/audit_primary_sources.py` — Dynamic 10-check numerical primary-source audit + 19 references.
- `src/tamper_suite.py` — 36 adversarial math, convergence, sensitivity, optimizer, and manifest SHA-256 tamper tests.
- `src/build_manifest.py` — Deterministic SHA-256 manifest builder and verifier.
- `src/export_trace.py` — Redacted `pc-trace/1` provenance log exporter.
- `data/` — Certified JSON outputs (`symbolic_proofs.json`, `pop3_results.json`, `arb_certificates.json`, `legacy_audit.json`, `literature_audit.json`).
- `trace/events.jsonl` — Redacted `pc-trace/1` provenance log.
- `manifest.json` — SHA-256 integrity manifest over repository files.
- `verify.sh` — Single-command end-to-end verification script.

## Reproduce

```bash
./verify.sh
```

Requires `g++` (C++17) and Python 3 with `sympy`, `mpmath`, and `python-flint`. No PDFs, `.tex` sources, or private data are redistributed.
