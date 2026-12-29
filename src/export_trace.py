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
