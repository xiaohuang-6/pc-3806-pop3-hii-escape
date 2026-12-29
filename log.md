# Engineering, Bug-Catch, and Verification Log (PC-003806)

Chronological record of catches, fixes, and Slurm runs (redacted structured counterpart in `trace/events.jsonl`).

## 2026-12-29

1. **Duplicate & prior-work scan:** Checked `OpenRSI-Foundation/physics-commons` (`--state all`). Found prior open submission `#8386` (labeled `needs-changes`, 2D axisymmetric Ly$\alpha$ Fokker–Planck model whose finest-grid Eddington ratio decreased `0.788 -> 0.559` without converging, plus `0.25 kyr` 2D isothermal hydro with parameterized Ly$\alpha$ force). Designed an orthogonal, certified, grid-converging study directly addressing those gaps.
2. **Primary-source verification & wrong-reference catches:**
   - Verified 7 classic DOIs via Crossref API; caught two wrong memory DOIs (`10.1086/151537` was Spitzer 1972; `10.1086/379192` was Ivanova 2003) and replaced them with verified Adams (1972) `10.1086/151503` and Keto (2003) `10.1086/379545`.
   - Downloaded 16 arXiv PDFs (HTTP 200), parsed HTML titles, and immediately deleted 4 mismatched IDs (`1111.3648`, `1712.01303`, `2001.07727`, `2102.09567`) prior to extraction or citation.
   - Extracted remaining 12 PDFs via Slurm jobs `64139283`, `64139301`, `64139307` (`RC=0`) and rendered 8 key pages to PNG (`64139771`) for visual inspection: Nebrin et al. (2025) pp. 14, 15, 21, 23; Chen et al. (2026) p. 15; Sharda & Menon (2025) p. 14; Jaura et al. (2022) pp. 11, 16.
3. **SymPy symbolic proof catches (`src/exact_symbolic_proofs.py`):**
   - Sonic-point Taylor expansion required `series(..., 6)` to determine `c4` (`plus_wind: c2=0, c3=-1/2, c4=3/5`; `minus_inflow: c2=8/3, c3=-55/18, c4=443/135`).
   - Gaussian integral equivalence required `.rewrite(sp.erf)` normalization.
   - Matzner–McKee angular integral verified cleanly via Fundamental Theorem of Calculus to avoid branch ambiguity.
   - Proved legacy `solve.cpp` smooth RHS has $g'(c) = -(f+j+5le^{-5c}) < 0$ everywhere (no smooth fold bifurcation; bistable jump originates solely from `-0.2*c*(radius>0.5)`).
4. **ISO C++17 & physics catches (`src/pop3_solver.cpp`):**
   - `-std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror` caught POSIX `M_E` macro collision (renamed to `M_ELECTRON`) and unused `dummy_fe`.
   - Fixed `F_ion` total-particle-density factor (`n_H / mu_i -> n_H / (X_H * mu_i)`).
   - Fixed double-counted `dMs_dt * v` drag in snowplow momentum equation via exact control-volume balance `M_s dv/dt = F_ext - dMs_dt * (v + v_ff)`.
   - Job `64139771` self-conservation check caught slab PDE `cons_err = 1.31e-4`; switched SOR spectral radius to exact Neumann–Dirichlet formula `cos(pi*dz/2)` and increased iteration limit, restoring exact Gauss-divergence conservation.
   - Visual inspection of `nebrin25_p15.png` upgraded `lya_MF_effective` to exact Nebrin et al. (2025) Eqs. (67)–(70), (105)–(107), (110) with `tau_cl` properly **inside** `sqrt(6*pi*p_d*tau_cl)/2` (fixing an initial `1e5x` over-damping error!) and exact two-photon ceiling `A_2s/(3*A_21) = 4.37729e-9` without double-counting.
   - Caught fixed-step RK4 blow-up (`dt = 10 yr >> t_ff(1 au) = 0.015 yr`, yielding `v = -225,307 km/s`); replaced with adaptive-CFL RK4 + smooth early-time cap (`cfl = 0.05, 0.025, 0.0125`), yielding `0.33%` in `t_break` and `0.66%` in `v_end`.
   - Caught `arb_certify.py` T1 branch-label swap (`w0` vs `wm1` at $\xi < 1$); fixed, matching `mpmath` to `2.83e-15`.
   - Replaced slow/inaccurate `atan`-panel Voigt quadrature (`3.86e-4 -> 1.71e-7`) with exact residue-corrected trapezoidal Faddeeva rule (Matta & Reichel 1971), dropping max relative error to **`5.63e-13`** (job `64140951`).
   - Updated `tamper_suite.py` `T22` to mutate `t_break_yr` instead of capped `R_end_au`.
5. **Literature audit digit catches (`src/audit_primary_sources.py`):**
   - Corrected two prose note rounding digits (`4.46e-8 -> 4.41e-8` on `AUD-05`, `1.2e10 -> 1.30e10` on `AUD-06`).
   - Flagged Chen et al. (2026) Eq. (14) `7e24` vs exact pure-H `6.51e24` (`-6.99%`) and primordial He-included `4.95e24 cm^-2` (`-29.32%`).
6. **Final verification:** Job `64140951` passed all C++17, SymPy, Arb, legacy, lit-audit, trace, manifest, and `CPP17_REPLAY_BYTE_IDENTICAL=YES` gates (only halting at `T02` because `README.md` was written immediately afterward). Final manifest rebuild, double-run `verify.sh`, GitHub push (noreply author), and remote `clean-clone` Slurm verification follow.
