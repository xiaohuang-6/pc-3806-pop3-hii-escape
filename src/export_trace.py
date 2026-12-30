#!/usr/bin/env python3
"""Generate redacted pc-trace/1 provenance log for PC-003806 (zero private paths/secrets)."""
import argparse
import hashlib
import json
import sys
from pathlib import Path

if not __debug__:
    sys.stderr.write("ERROR: refusing to run under python3 -O\n")
    raise SystemExit(2)

ROOT = Path(__file__).resolve().parent.parent
OUT_PATH = ROOT / "trace" / "events.jsonl"

EVENTS = [
    {"seq": 1, "ts": "2026-12-29T11:48Z", "phase": "init", "event": "Read PC-003806 problem card and legacy synthetic archive (read-only)."},
    {"seq": 2, "ts": "2026-12-29T11:49Z", "phase": "prior_work", "event": "Queried OpenRSI-Foundation/physics-commons (--state all); identified prior submission #8386 (needs-changes, 2D LyA Fokker-Planck with noted grid drift 0.788->0.559)."},
    {"seq": 3, "ts": "2026-12-29T11:49Z", "phase": "literature", "event": "Downloaded 16 arXiv PDFs (HTTP 200) and verified 7 classic DOIs via Crossref; caught wrong memory DOIs 10.1086/151537 and 10.1086/379192 and replaced with Adams (1972) 10.1086/151503 and Keto (2003) 10.1086/379545."},
    {"seq": 4, "ts": "2026-12-29T11:51Z", "phase": "audit_catch", "event": "Verified real PDF titles; deleted 4 mismatched arXiv downloads (1111.3648, 1712.01303, 2001.07727, 2102.09567) before any extraction or citation."},
    {"seq": 5, "ts": "2026-12-29T11:56Z", "phase": "bug_catch", "event": "Caught POSIX M_E macro collision and unused dummy_fe in pop3_solver.cpp via -std=c++17 -Wall -Wextra -Wpedantic -Werror -fsyntax-only; renamed M_E to M_ELECTRON."},
    {"seq": 6, "ts": "2026-12-29T11:57Z", "phase": "bug_catch", "event": "Caught 3 SymPy proof bugs: sonic Taylor O(delta^5) order needed for c4 (plus_wind c2=0, c3=-1/2, c4=3/5; minus_inflow c2=8/3, c3=-55/18, c4=443/135), erf/erfc rewrite for Gaussian integral, and log/atanh FTC verification for Matzner-McKee integral."},
    {"seq": 7, "ts": "2026-12-29T11:59Z", "phase": "math_catch", "event": "Proved legacy solve.cpp smooth RHS has g'(c) = -(f+j+5*l*exp(-5c)) < 0 everywhere (unique equilibrium); apparent bistable breakout jump arises solely from discontinuous Heaviside term -0.2*c*I(radius>0.5)."},
    {"seq": 8, "ts": "2026-12-29T12:00Z", "phase": "bug_catch", "event": "Caught F_ion density factor bug (n_H/mu_i -> n_H/(X_H*mu_i)) and double-counted dMs_dt*v snowplow momentum drag in pop3_solver.cpp; replaced with exact control-volume balance."},
    {"seq": 9, "ts": "2026-12-29T12:02Z", "phase": "primary_png", "event": "Rendered 8 PDF pages to PNG via Ghostscript and visually inspected Nebrin+2025 pp. 14,15,21,23, Chen+2026 p. 15, Sharda&Menon 2025 p. 14, and Jaura+2022 pp. 11,16."},
    {"seq": 10, "ts": "2026-12-29T12:07Z", "phase": "physics_upgrade", "event": "Replaced placeholder LyA destruction scaling with exact Nebrin+2025 Eqs. (67)-(70), (105)-(107), (110) and exact 2ph ceiling A_2s/(3*A_21)=4.377e-9; upgraded SOR spectral radius for Neumann-Dirichlet BCs after self-conservation check caught cons_err=1.31e-4 on job 64139771."},
    {"seq": 11, "ts": "2026-12-29T12:08Z", "phase": "lit_audit", "event": "Computed 10 primary-source numeric checks (AUD-01..AUD-10, 4 flagged); caught Chen+2026 Eq. (14) 7e24 vs exact 6.51e24 pure-H (-7.0%) and 4.95e24 with primordial He (-29.3%). Corrected 2 note rounding digits (4.41e-8 and 1.30e10)."},
    {"seq": 12, "ts": "2026-12-30T03:40Z", "phase": "rev2_point1", "event": "Addressed review point 1: reproduced round-1 t(r_B)=3.424 yr, t(500 au)=21.836 yr, v(2000 au)=69.541 km/s, v_end=42.267 km/s (cap artifact), and 1.02%-5.98% cap sweep; removed 2000 au cap, added interpolated milestones and boundary/opening sensitivity (withdrawing 42.27 km/s and 2.31%)."},
    {"seq": 13, "ts": "2026-12-30T03:40Z", "phase": "rev2_point2", "event": "Addressed review point 2: retired uncalibrated (1+0.12*nu1)^(-1/3) ansatz; derived SymPy/mpmath/C++17 pillbox Bessel leakage (0.86155 face, 0.72608 unif, 0.44974 cyl) and 4-mode filled-cone Green function (0.03031 at rs/R=0.16); calibrated 3D PDE at a*tau0=2.28e8, p_d=4e-9 (cap 0.9995..0.7509, filled 0.8713..0.0134); bisected conditional threshold leak_fac>=0.6891 (0.7119 at pd_HI=1e-8; lya_only 1.6102)."},
    {"seq": 14, "ts": "2026-12-30T03:40Z", "phase": "rev2_point3", "event": "Addressed review point 3: reproduced uniform-grid 3D cone drift (0.248444 at 64x34x64), diagnosed unresolved s_0>0.04 quadrature and point-SOR stall; upgraded to smooth s=Smax*u^3 mesh, smooth sqrt(s^2+0.04^2), flux-consistent radial gradient, SPD k-line SSOR-PCG (rel_res<1e-12 in 15..427 iters), 3D MMS bench (orders 1.614,1.791,1.897), and 6-level refinement (M_F_ext=0.21668, GCI_fine=0.635%)."},
    {"seq": 15, "ts": "2026-12-30T03:41Z", "phase": "rev2_verify", "event": "Expanded tamper_suite.py to 34/34 (T31..T34), clarified AUD-01 note wording, verified packed compute-node runs 64184431/64184555/64184691 (dbgPackG=64186634, RC=0,0,0, DOUBLE_RUN_CPP17_BYTE_IDENTICAL=YES) and clean-clone gate 64188884 (commit a4dcadf1f003c547bc0909206cc6bc86bf13b8e8)."},
    {"seq": 16, "ts": "2026-12-30T06:56Z", "phase": "rev3_point1", "event": "Addressed round-2 review point 1: parameterized run_polar_snowplow and bisect_leak_crit by R_init_au and T_lya; added 42-pt (R_init, f_H2) grid (R=0.6..5.0 au -> L_crit=1.0585..0.0000 at f_H2=1e-4; f_H2=0..1e-3 -> 0.2395..1.8351 at R=1.0 au), 13-pt pd_HI x f_H2 table (showing Eq. 110 saturation 6.5e-8 vs 4.377e-9 2ph ceiling and lya_only L_crit=0.5597 at f_H2=0), and T_lya sweep (500..10000 K -> 0.1526..0.6891)."},
    {"seq": 17, "ts": "2026-12-30T06:56Z", "phase": "rev3_point2", "event": "Addressed round-2 review point 2: certified x_cw=3.254474, s_cw(1e3)=0.029473, s_cw(2.28e8)=1.2924e-7; relabeled M_F_ext=0.21668 (GCI=0.635%) strictly as fixed s_core=0.04 grid error only; added (32,16,32) and (48,24,48) s_core sweeps (0.08..0.0025 -> M_F=0.174923..0.336874, s_core^(1/3) limit ~0.4142), r=2 GCI at s_cw (M_F_ext=0.23461, GCI=0.626%), and snowplow ratio stability (cap 0.7445..0.7610, filled 0.0124..0.0151)."},
    {"seq": 18, "ts": "2026-12-30T06:56Z", "phase": "rev3_verify", "event": "Expanded arb_certify.py and tamper_suite.py to 36/36 (T35..T36); verified Slurm r3gen job 64196999 (COMPLETED 0:0, 00:05:15, nid004088, zero .err, CPP17_BUILD=OK, DOUBLE_RUN_CPP17_BYTE_IDENTICAL=YES)."},
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    lines = [json.dumps({"schema": "pc-trace/1", "problem_id": "PC-003806", **e}, sort_keys=True) for e in EVENTS]
    blob = "\n".join(lines) + "\n"
    if args.write:
        OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
        OUT_PATH.write_text(blob, encoding="utf-8")
        print(f"TRACE_WRITTEN events={len(EVENTS)} sha256={hashlib.sha256(blob.encode()).hexdigest()[:16]}")
    if args.verify or not args.write:
        assert OUT_PATH.is_file()
        assert OUT_PATH.read_text(encoding="utf-8") == blob
        print(f"TRACE_OK={len(EVENTS)}")


if __name__ == "__main__":
    main()
