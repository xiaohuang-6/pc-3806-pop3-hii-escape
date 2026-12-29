# PC-003806: Escape Mechanism of Gravitationally Trapped H II Regions from Dense Population III Protostellar Accretion Disks

**Partial result** toward [PC-003806](https://openrsi.foundation/openrsi-physics/commons/p/PC-003806/) (`astrophysics` / `stars-and-nucleosynthesis`, `research_frontier`, no checking program).

## Summary

We present an exact analytical, high-precision certified, and multi-method numerical framework characterizing when magnetically driven polar jets/outflows, resonant Lyman-$\alpha$ (Ly$\alpha$) radiation pressure (including $2p \to 2s$ collisional two-photon quenching, $\mathrm{H}_2$ $B\text{--}X$ overlap destruction, and 2D polar-cavity wall leakage), or their combination break a gravitationally trapped H II region out of a dense Population III protostellar accretion disk:

1. **Theorem 1 — Transonic Keto–Bondi–Parker flow & resolved inner injection:** Exact Lambert-$W$ branches of $w - \ln w = 4\ln\xi + 4/\xi - 3$, sonic-point Taylor expansions through $\mathcal{O}(\delta^5)$, logarithmic inner-injection divergence for Bondi free-fall ($p=3/2$), and exact $\operatorname{erfc}$ Gaussian disk vertical recombination ratio (`21.6059` at $z_0 = 0.2H$ vs $2.0H$). ISO C++17 matches 80-dps `mpmath` to **`2.83e-15`**.
2. **Theorem 2 — Resonant Ly$\alpha$ transfer, biconical Sturm–Liouville leakage, PDE convergence & 3D Monte Carlo:** Exact Voigt wing moments, Harrington–Neufeld coordinate $\sigma(x) = \sqrt{2/27}\,\pi x^3/a$, slab peak root $u\tanh u = 2/3$ ($u = 0.91900173338143$), slab both-sides force-multiplier prefactor $C_{M_F} = 1.82745118594663$, two-photon statistical-equilibrium ceiling $A_{2s}/(3A_{21}) = 4.37729\times 10^{-9}$, and conical Legendre eigenvalues $P_{\nu_1}(\cos\theta_c)=0$ ($\nu_1(20^\circ) = 6.38323468328431$). Residue-corrected trapezoidal Faddeeva Voigt agrees with 80-dps `mpmath` to **`5.63e-13`**. Our 2D slab PDE benchmark achieves exact second-order convergence (`p = [1.9979, 1.9995, 1.9999]`), our 5-level 3D polar-cone PDE converges smoothly and monotonically (`M_F = 0.1370 -> 0.2334`, `x_bar = 6.325 -> 6.328`, `f_esc = 5.9e-5 -> 5.5e-5`), and absorbing disk walls suppress polar $M_F$ by **`77x`** (`14.913 -> 0.194`), independently confirmed by 3D resonant Ly$\alpha$ Monte Carlo (`12.72 -> 1.37`).
3. **Theorem 3 — Synergistic jet + Ly$\alpha$ breakout & equatorial-shadow accretion regulation:** Using exact Nebrin et al. (2025) Eqs. (67)–(70), (105)–(107), (110) with H I $2p\to 2s$ destruction bracket $p_{d,\mathrm{HI}} \in \{0, 4\times 10^{-9}, 10^{-8}\}$ and Sturm–Liouville cone leakage, we prove the non-monotonic Ly$\alpha$ Eddington peak and exact Lambert-$W$ breakout window, Matzner–McKee (1999) momentum distribution, and snowplow exponents $2/(4-p)$ (momentum) and $3/(5-p)$ (energy). At $M_* = 60\,M_\odot$, $\dot{M}_0 = 10^{-3}\,M_\odot\,\mathrm{yr}^{-1}$, $n_{1\,\mathrm{au}} = 2\times 10^{11}\,\mathrm{cm}^{-3}$, $f_{\rm jet} = 0.10$, $v_{\rm jet} = 300\,\mathrm{km\,s}^{-1}$, and $\theta_c = 20^\circ$, `ion_only`, `jet_only`, and `lya_only` (`f_Edd,init = 0.828`) all stay trapped at `0.50 au`, whereas **`jet_plus_lya` breaks out past both $r_B = 98.3\,\mathrm{au}$ and $R_{\rm disk} = 500\,\mathrm{au}$ in `3.424 yr`** (`3.473 yr` at $p_{d,\mathrm{HI}} = 10^{-8}$), with $M_F$ climbing `71.63 -> 80.61` as column clears. Equatorial disk shadow limits 25-kyr accreted-mass reduction to **`2.31%`** (`84.421` vs `85.000 Msun`). At $n_{1\,\mathrm{au}} = 10^{12}\,\mathrm{cm}^{-3}$, even `jet_plus_lya` remains trapped (`f_Edd,init = 0.143`).
4. **Theorem 4 — Legacy synthetic archive audit:** Exact $\arctan$ demand integral (`11.091691241221323` vs 128-midpoint `11.091811547500338`, `rel_err = 1.085e-5`), full 16,384-realization reproduction, and proof that the smooth legacy RHS has strictly negative derivative ($g'(c) < 0$, unique equilibrium), so the apparent breakout jump comes solely from the discontinuous Heaviside term `-0.2*c*I(radius>0.5)`.
5. **Primary-source literature audit:** `10` computed checks (`4` flagged, including Chen et al. 2026 Eq. (14) `7e24` vs exact pure-H `6.51e24` and He-included `4.95e24 cm^-2`) plus `19` manual-reading entries (8 PDF pages rendered to PNG and visually inspected).

## Relationship to Prior Submission `#8386`

Prior open submission `#8386` (26 Dec 2026, labeled `needs-changes`) ran a 2D axisymmetric disk-cavity Ly$\alpha$ Fokker–Planck model whose finest-grid Eddington ratio decreased from `0.788` to `0.559` without converging, plus short `0.25 kyr` 2D isothermal hydro runs with a parameterized Ly$\alpha$ force. Our independent study complements `#8386` with exact closed-form symbolic theorems, 80-dps Arb/mpmath certificates, exact `O(h^2)` PDE benchmarks, a 5-level monotonically converging 3D polar-cone PDE, independent 3D resonant Ly$\alpha$ Monte Carlo, exact Nebrin et al. (2025) destruction physics, and a full audit of the Chen et al. (2026) Eq. (14) critical column.

## Honest Scope

This is strictly a **partial result** on `PC-003806`. Full self-consistent 3D non-ideal RMHD with sub-au jet launching, disk fragmentation, multi-frequency ionizing plus time-dependent 3D Ly$\alpha$ radiation hydrodynamics over `10–100 kyr`, and a definitive Population III IMF remain open.

## Repository Layout

- `proof.md` — Complete derivations, theorems, numerical tables, convergence studies, and honest limitations.
- `log.md` — Chronological build, bug-catch, and verification log.
- `src/exact_symbolic_proofs.py` — SymPy 1.14.0 proofs for Theorems 1–4.
- `src/pop3_solver.cpp` — Zero-dependency ISO C++17 solver (`-std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror`).
- `src/arb_certify.py` — 80-dps `mpmath` / `python-flint` Arb certifications and C++17 cross-check.
- `src/audit_legacy.py` — Read-only audit of the 16,384-realization legacy synthetic archive.
- `src/audit_primary_sources.py` — Dynamic 10-check numerical primary-source audit + 19 references.
- `src/tamper_suite.py` — 30 adversarial math, convergence, optimizer, and manifest SHA-256 tamper tests.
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
