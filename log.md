# Engineering, Bug-Catch, and Verification Log (PC-003806)

Chronological record of catches, fixes, revision-2 responses, and Slurm runs (redacted structured counterpart in `trace/events.jsonl`).

## 2026-12-29 (Round 1)

1. **Duplicate & prior-work scan:** Checked `OpenRSI-Foundation/physics-commons` (`--state all`). Found prior open submission `#8386` (labeled `needs-changes`, 2D axisymmetric Ly$\alpha$ Fokker–Planck model with grid drift `0.788 -> 0.559`, plus `0.25 kyr` 2D isothermal hydro).
2. **Primary-source verification & wrong-reference catches:** Verified 7 classic DOIs via Crossref API (replaced wrong memory DOIs `10.1086/151537` and `10.1086/379192` with Adams 1972 `10.1086/151503` and Keto 2003 `10.1086/379545`). Downloaded 16 arXiv PDFs, deleted 4 mismatched IDs (`1111.3648`, `1712.01303`, `2001.07727`, `2102.09567`) prior to citation, extracted 12 PDFs, and rendered 8 key pages to PNG for visual inspection.
3. **SymPy, C++17 & physics catches:** Fixed sonic Taylor order, `erf` rewrite, Matzner–McKee FTC verification, POSIX `M_E` macro collision, `F_ion` $1/X_H$ factor, double-counted `dMs_dt * v` drag, SOR Neumann–Dirichlet spectral radius, Nebrin+2025 `tau_cl` inside square root, fixed-step RK4 blow-up, `arb_certify.py` T1 branch swap, matta-Reichel Faddeeva Voigt (`5.63e-13`), and prose rounding digits (`4.41e-8`, `1.30e10`).
4. **Round-1 submission:** Pinned commit `5148196ec676904b6165fa91de9ad4931a860387` on `#13668` (received round-1 `needs-changes` with 3 points).

## 2026-12-29 / 2026-12-30 (Round 2 — addressing all 3 reviewer points)

1. **Point 1 — Snowplow milestone & outer-cap/opening-angle audit (`diag_64184431.out`, `r2gen_64184691.out`):**
   - Confirmed round-1 exact uninterpolated values: `t(r_B = 98.3 au) = 3.4237 yr`, `t(R_disk = 500 au) = 21.8357 yr`, `t(2000 au) = 113.4839 yr` with `v(2000 au) = 69.5415 km/s`, and `v_end(25 kyr) = 42.2668 km/s` held at the `2000 au` cap (`acc_red = 2.31%`).
   - Confirmed cap sensitivity (`1000 / 2000 / 5000 / 20000 / uncapped` -> `1.02% / 2.31% / 4.02% / 5.98% / 5.98%`; `cap_1000au` also suffered spurious negative-velocity fallback to `0.50 au`).
   - Removed the `2000 au` cap, added linearly interpolated `t_break_rB_yr`, `t_break_disk_yr`, `t_reach_2000au_yr`, `v_at_2000au_kms`, uncapped `R_end_au`/`v_end_kms`, and added `boundary_and_opening_sensitivity` (including `open_mode` sweep and `R_env` truncation check — noting abrupt vacuum truncation produces unphysical `7.0e4 km/s` non-relativistic acceleration and excluding it from physical claims). Withdrew headline `42.27 km/s` and `2.31%`.
2. **Point 2 — Ly$\alpha$ wall-leakage derivation, snowplow-regime calibration & conditional threshold (`modal_64184555.out`, `r2gen_64184691.out`):**
   - Retired uncalibrated `(1 + 0.12*nu1)^(-1/3) = 0.827315`.
   - Added SymPy proofs (`pillbox_separation_verified`, `pillbox_robin_bc`, `spherical_cone_bessel_pde_verified`) and exact ISO C++17 `std::cyl_bessel_j` + 80-dps `mpmath` modal calculations: at $\theta_c = 20^\circ$, $\Delta r/R = 0.1$, absorbing wall `L_cap,face = 0.86155`, `L_cap,unif = 0.72608`, thick cylinder `0.44974`; filled-cone `k_1/pi = 3.48635` and 4-mode Green's function `L_cone(r_s/R=0.16) = 0.03031` (`0.000103` at `0.05`).
   - Added direct 3D cone PDE calibrations at snowplow optical depth ($a\tau_0 = 2.280\times 10^8$, $p_d = 4\times 10^{-9}$): thin cap `0.9995` (wing-loss $\beta_{\rm wall}=0.03$) to `0.7509` (black wall); filled cone `0.8713` to `0.0134` (matching scale-invariant `a*tau0=1e3` ratio `0.0128`).
   - Added explicit `leak_fac` parameterization, `leak_fac_sweep`, and exact bisection `leak_fac_thresholds`: `jet_plus_lya` requires `>= 0.6891` (`0.7119` at $p_{d,\rm HI}=10^{-8}$); `lya_only` requires `>= 1.6102`. Framed breakout explicitly as conditional on `leak_fac`.
3. **Point 3 — 3D polar-cone PDE diagnosis, stretched-$u^3$ SPD PCG upgrade & Roache GCI (`diag_64184431.out`, `r2gen_64184691.out`):**
   - Reproduced round-1 uniform-grid drift up to `(64,34,64)` (`M_F = 0.248444`, `25001` iters) and diagnosed the root cause: unresolved `s_0 > 0.04` / kinked `max(s, 0.04)` / `w_s = 0.12` $s^{-2/3}$ quadrature, 1st-order boundary `dJ/dr`, and point-SOR stalling (even pure `u^3` with point-SOR stalled at `40001` iters despite stabilizing `M_F ~ 0.212-0.215`).
   - Implemented smooth $s = S_{\max} u^3$ mesh, smooth $s_{\rm eff} = \sqrt{s^2+0.04^2}$, flux-consistent radial gradient (exact discrete IBP), SPD $k$-line SSOR-PCG (`rel_res < 1e-12` in `15-427` iters, zero cap hits), and exact 3D MMS analytic benchmark (orders `[1.6137, 1.7913, 1.8973]`).
   - 6-level refinement `(12,6,12)..(64,32,64)` converges smoothly from `0.230006` to `0.217789` (`48->64` diff `0.262%`): `r=2` Richardson `(12,24,48)` gives `p_obs=1.434, M_F_ext=0.21651, GCI=1.06%`; `(16,32,64)` gives `p_obs=1.491, M_F_ext=0.21668, GCI=0.635%`.
4. **Expanded verification & audit polish:** Expanded `tamper_suite.py` to `34/34` (`T31..T34`), clarified `AUD-01` prose wording (`+7.5%` overstated / `-6.99%` exact vs printed `7e24`). Slurm jobs `64184431`, `64184555`, `64184691` ran packed inside `dbgPackG = 64186634` (`RC=0,0,0`, zero `.err`, `DOUBLE_RUN_CPP17_BYTE_IDENTICAL=YES`). Final `manifest.json` rebuild, double-run `verify.sh`, noreply commit/push, and remote `clean-clone` byte-identical gate follow.
