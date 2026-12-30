#!/usr/bin/env python3
"""Dynamic primary-source audit for PC-003806 (zero hardcoded verified booleans).

Splits entries cleanly into:
  - checked_by_calculation: formulas/numbers reproduced directly in Python/mpmath
    against printed PDF text & PNG-inspected equations, flagging discrepancies.
  - manual_reading_only: qualitative/context claims verified by reading the PDFs.

All literature citations are verified against downloaded arXiv PDFs (kept
outside the repository) or Crossref DOI records.
"""
import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

if not __debug__:
    sys.stderr.write("ERROR: refusing to run under python3 -O\n")
    raise SystemExit(2)

import mpmath as mp

mp.mp.dps = 50
ROOT = Path(__file__).resolve().parent.parent
OUT_PATH = ROOT / "data" / "literature_audit.json"


def compute_checks():
    G = mp.mpf("6.67430e-8")
    M_sun = mp.mpf("1.98840987e33")
    c = mp.mpf("2.99792458e10")
    au = mp.mpf("1.495978707e13")
    m_H = mp.mpf("1.6735575e-24")
    m_p = mp.mpf("1.67262192369e-24")
    k_B = mp.mpf("1.380649e-16")
    h = mp.mpf("6.62607015e-27")
    eV = mp.mpf("1.602176634e-12")
    hnu_lya = h * c / mp.mpf("1.2156701e-5")

    checks = []

    def add(cid, source, printed_claim, printed_val, computed_val, tol_pct, note):
        rel_pct = float((computed_val - printed_val) / printed_val * 100)
        flagged = abs(rel_pct) > tol_pct
        checks.append({
            "id": cid,
            "source": source,
            "printed_claim": printed_claim,
            "printed_value": float(printed_val),
            "computed_value": float(computed_val),
            "rel_diff_pct": round(rel_pct, 4),
            "threshold_pct": tol_pct,
            "flagged": flagged,
            "note": note,
        })

    # AUD-01: Chen et al. (2026, arXiv:2604.00197v3) Eq. (14) pure-H critical column
    N_chen_pureH = (
        mp.mpf(50) * (mp.mpf(2) / 3) * (mp.mpf("10.2") * eV)
        * (mp.mpf("1e48") / M_sun) / (4 * mp.pi * c * G * m_H)
    )
    add(
        "AUD-01",
        "arXiv:2604.00197v3 Eq. (14) (Chen et al. 2026, Sec. 4.2)",
        "N_HI,max ~= 7e24 cm^-2 for M_F=50, Q_EUV/M*=1e48 s^-1 Msun^-1, pure H",
        mp.mpf("7e24"),
        N_chen_pureH,
        5.0,
        "1-digit rounded printed estimate 7e24 overstates exact pure-H value 6.51e24 by +7.5% (exact is -6.99% relative to printed 7e24).",
    )

    # AUD-02: Chen et al. (2026) Eq. (14) with primordial helium (X=0.76)
    N_chen_He = N_chen_pureH * mp.mpf("0.76")
    add(
        "AUD-02",
        "arXiv:2604.00197v3 Eq. (14) (with primordial X=0.76)",
        "N_HI,max ~= 7e24 cm^-2 neglecting He mass fraction in Sigma_gas = m_H N_HI / X_H",
        mp.mpf("7e24"),
        N_chen_He,
        10.0,
        "Including primordial He (X=0.76) lowers N_HI,max to 4.95e24 cm^-2 (-29.3%), before 2p->2s destruction.",
    )

    # AUD-03: Nebrin et al. (2025, arXiv:2409.19288v2) Eq. (65) Gamma(4/3) constant (p. 14 PNG inspected)
    g43 = mp.gamma(mp.mpf(4) / 3)
    add(
        "AUD-03",
        "arXiv:2409.19288v2 Eq. (65), p. 14 (Nebrin et al. 2025)",
        "Gamma(4/3) ~= 0.89298",
        mp.mpf("0.89298"),
        g43,
        0.01,
        "Matches exact value 0.8929795116 to 5 significant figures.",
    )

    # AUD-04: Nebrin et al. (2025) Eq. (67) uniform-source eta_s(tau_s=1) vs printed 0.51 (p. 15 PNG)
    eta_u = mp.mpf("3.51") * mp.exp(-mp.mpf("0.674") - mp.mpf("1.21"))
    add(
        "AUD-04",
        "arXiv:2409.19288v2 Eq. (67), p. 15 (Nebrin et al. 2025)",
        "Uniform-source prefactor eta_s(tau_s=1) ~= 0.51",
        mp.mpf("0.51"),
        eta_u,
        5.0,
        "Eq. (67) evaluates to 0.5335 at tau_s=1 vs rounded 0.51 printed in Fig. 6/text (+4.6%).",
    )

    # AUD-05: Nebrin et al. (2025) Eq. (110) H2 B-X saturation at T=1000 K (p. 23 PNG)
    T = mp.mpf("1000")
    p_h2_1000 = min(
        (33 * mp.exp(-14540 / T) + 13 * mp.exp(-15564 / T)) / (46 + 1000 * mp.exp(-1)),
        mp.mpf("1.3e-3"),
    )
    add(
        "AUD-05",
        "arXiv:2409.19288v2 Eq. (110), p. 23 (Nebrin et al. 2025)",
        "p_{d,H2} / (n_H2 / n_HI) ~ 1e-7 at T = 1000 K",
        mp.mpf("1e-7"),
        p_h2_1000,
        50.0,
        "Exact Eq. (110) fit gives 4.41e-8 at T=1000 K (factor 2.27 below rough order-of-magnitude text '~1e-7').",
    )

    # AUD-06: Nebrin et al. (2025) recoil critical optical depth tau_cl = 7.4e9 T_100^2 (p. 15 PNG)
    # Check x1_bar = 1 scaling using exact recoil parameter b_rec = h*nu_0 / (m_p * c * v_th)
    # At T=100 K: v_th = sqrt(2 k_B T / m_p), recoil shift per scatter = h/(m_p*lambda*v_th)
    v_th_100 = mp.sqrt(2 * k_B * 100 / m_p)
    x_rec_100 = hnu_lya / (m_p * c * v_th_100)
    a_100 = mp.mpf("6.2649e8") / (4 * mp.pi * (c / mp.mpf("1.2156701e-5")) * v_th_100 / c)
    # Recoil parameter x1_bar ~ (a*tau_cl)^(1/3) * x_rec = 1 => tau_cl = 1 / (a * x_rec^3)
    tau_rec_est = 1 / (a_100 * x_rec_100 ** 3)
    add(
        "AUD-06",
        "arXiv:2409.19288v2 p. 15 (Nebrin et al. 2025)",
        "Recoil onset tau_cl ~= 7.4e9 at T = 100 K",
        mp.mpf("7.4e9"),
        tau_rec_est,
        50.0,
        "Order-of-magnitude check: 1/(a_100 * x_rec^3) gives 1.30e10 (same decade as 7.4e9; exact factor depends on wing coeff 1.1^3).",
    )

    # AUD-07: Meziani et al. (2026, arXiv:2602.02953) disk aspect ratio H/R = 0.1 at 27 Msun, 500 K, 100 au
    vK_100 = mp.sqrt(G * 27 * M_sun / (100 * au))
    cs_500_at = mp.sqrt(k_B * 500 / (mp.mpf("1.22") * m_p))
    add(
        "AUD-07",
        "arXiv:2602.02953 Sec. III.B (Meziani et al. 2026)",
        "H/R ~= 0.1 * (T/500 K)^0.5 * (R/100 au)^0.5 (for M* = 27 Msun)",
        mp.mpf("0.1"),
        cs_500_at / vK_100,
        25.0,
        "Atomic primordial mu=1.22 gives 0.1188 (+18.8%); molecular mu=2.3 gives 0.0866 (-13.4%), bracketing 0.1.",
    )

    # AUD-08: Keto (2003) r_B = GM/(2 c_i^2) vs Jaura+2022 escape radius r_esc = 2GM/c_i^2 factor of 4
    T_i = mp.mpf("2e4")
    c_i = mp.sqrt(k_B * T_i / (mp.mpf("0.610") * m_p))
    r_B_60 = G * 60 * M_sun / (2 * c_i ** 2) / au
    r_esc_60 = 2 * G * 60 * M_sun / (c_i ** 2) / au
    add(
        "AUD-08",
        "Keto (2003, doi:10.1086/379545) vs escape-speed definition",
        "r_esc / r_B = 4 (98.34 au vs 393.35 au at M*=60 Msun, T_i=2e4 K)",
        mp.mpf("4.0"),
        r_esc_60 / r_B_60,
        0.001,
        "Exact identity r_esc = 2GM/c_i^2 = 4 * r_B; literature mixes both definitions by factor 4.",
    )

    # AUD-09: Schaerer (2002) 100 Msun Pop III ZAMS F_LyA/(L_bol/c) vs Nebrin+2026 (2-16 L_bol/c)
    logQ_100 = mp.mpf("43.61") + mp.mpf("4.90") * 2 - mp.mpf("0.83") * 4
    logL_100 = mp.mpf("0.4568") + mp.mpf("3.897") * 2 - mp.mpf("0.5297") * 4
    L_100 = (10 ** logL_100) * mp.mpf("3.828e33")
    L_lya_100 = mp.mpf("0.68") * (10 ** logQ_100) * hnu_lya
    F_over_Lbol = 50 * L_lya_100 / L_100
    add(
        "AUD-09",
        "Schaerer (2002) + arXiv:2606.02711 abstract (Nebrin et al. 2026)",
        "Upper end of (2-16) * L_bol/c at M_F ~= 50",
        mp.mpf("16.0"),
        F_over_Lbol,
        25.0,
        "Exact Schaerer (2002) 100 Msun Pop III yields 13.18 L_bol/c at M_F=50, inside Nebrin+2026 range 2-16.",
    )

    # AUD-10: Nebrin et al. (2025) Eq. (67) point-source prefactor 3.51 check
    # Check ratio of M_F(uniform)/M_F(point) = 0.51 / 3.51 ~= 1/6.88 vs Nebrin text '~6.9' (p. 15 fn. 13)
    ratio_pt_unif = mp.mpf("3.51") / mp.mpf("0.51")
    add(
        "AUD-10",
        "arXiv:2409.19288v2 p. 15 fn. 13 (Nebrin et al. 2025)",
        "Point-to-uniform force multiplier ratio ~= 6.9",
        mp.mpf("6.9"),
        ratio_pt_unif,
        2.0,
        "3.51 / 0.51 = 6.8824 (-0.26% vs printed '~6.9').",
    )

    return checks


MANUAL_SOURCES = [
    {"id": "SRC-01", "ref": "Jaura et al. (2022), MNRAS 512, 116, arXiv:2202.09803v1", "role": "Card source 1; Table 3 (p. 11) and Sec. 5.1.1 (p. 16) PNGs inspected; trapping when r_inj < H over 20 kyr."},
    {"id": "SRC-02", "ref": "Klessen & Glover (2023), ARAA, arXiv:2303.12500v2", "role": "Card source 2; Pop III star formation review restating open feedback/trapping regime."},
    {"id": "SRC-03", "ref": "Sharda & Menon (2025), MNRAS 540, 1745-1764, doi:10.1093/mnras/staf803 (arXiv:2405.18265v2)", "role": "Card source 3 / still_open_source; Sec. 5.1.2 (p. 14 PNG inspected) notes 5 kyr trapping and open LyA feedback."},
    {"id": "SRC-04", "ref": "Nebrin et al. (2025), MNRAS 537, 1646, arXiv:2409.19288v2", "role": "pp. 14, 15, 21, 23 PNGs inspected; Eqs. (65)-(76), (105)-(110), ab-initio HI 2s<->2p rate giving pd ~ 4e-9-1e-8 at Pop III disk densities."},
    {"id": "SRC-05", "ref": "Meziani et al. (2026), arXiv:2602.02953v1", "role": "FORGE'd in FIRE RMHD simulation; 27 Msun over 31 kyr with disk/jets resolved <100 au; polar cavities aid feedback."},
    {"id": "SRC-06", "ref": "Chen et al. (2026), arXiv:2604.00197v3 (15 Sep 2026)", "role": "POPSICLE 50 kyr RMHD; Sec. 4.2 Eq. (14) N_HI,max; p. 15 PNG inspected comparing sink-interior vs sink-surface injection."},
    {"id": "SRC-07", "ref": "Nebrin et al. (2026), arXiv:2606.02711v1 (1 Jun 2026)", "role": "First 2D LyA RHD simulations (Lydion M1); reports M_F ~ 10-60 and (2-16) L_bol/c."},
    {"id": "SRC-08", "ref": "Sadanari et al. (2024), PASJ 76, 823, arXiv:2405.15045v1", "role": "Turbulent magnetic fields and MHD outflow driving in Pop III disks."},
    {"id": "SRC-09", "ref": "Machida, Hirano & Basu (2025), ApJ 988, 6, arXiv:2505.21110v1", "role": "Magnetic field sweep 1e-20 to 1e-4 G over >1000-1400 yr; narrow outflow window."},
    {"id": "SRC-10", "ref": "Gurian et al. (2026), arXiv:2604.26006v1", "role": "Analytical bridge from cosmological scales to sub-AU Pop III protostellar disk fragmentation."},
    {"id": "SRC-11", "ref": "McKee & Tan (2008), arXiv:0711.1377", "role": "Foundational analytic Pop III radiative feedback (LyA pressure, H II breakout at ~50-100 Msun)."},
    {"id": "SRC-12", "ref": "Hosokawa et al. (2016), arXiv:1510.01407", "role": "Episodic accretion and intermittent UV feedback / bipolar H II expansion."},
    {"id": "SRC-13", "ref": "Adams (1972), ApJ 174, 439, doi:10.1086/151503", "role": "Crossref-verified classic DOI; LyA resonance-line transfer in opaque media."},
    {"id": "SRC-14", "ref": "Harrington (1973), MNRAS 162, 43-52, doi:10.1093/mnras/162.1.43", "role": "Crossref-verified classic DOI; Fokker-Planck LyA diffusion equation."},
    {"id": "SRC-15", "ref": "Neufeld (1990), ApJ 350, 216, doi:10.1086/168375", "role": "Crossref-verified classic DOI; exact static-slab analytic LyA solution & H2 B-X overlap."},
    {"id": "SRC-16", "ref": "Storey & Hummer (1995), MNRAS 272, 41-48, doi:10.1093/mnras/272.1.41", "role": "Crossref-verified classic DOI; Case B recombination tables."},
    {"id": "SRC-17", "ref": "Hui & Gnedin (1997), MNRAS 292, 27-42, doi:10.1093/mnras/292.1.27", "role": "Crossref-verified classic DOI; alpha_B(T) analytic fit."},
    {"id": "SRC-18", "ref": "Schaerer (2002), A&A 382, 28-42, doi:10.1051/0004-6361:20011619", "role": "Crossref-verified classic DOI; Pop III ZAMS ionizing flux Q_* and luminosity L_*."},
    {"id": "SRC-19", "ref": "Keto (2003), ApJ 599, 1196-1206, doi:10.1086/379545", "role": "Crossref-verified classic DOI; gravitationally trapped hypercompact H II regions."},
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()

    checks = compute_checks()
    n_flagged = sum(1 for c in checks if c["flagged"])
    res = {
        "schema": "pc-literature-audit/1",
        "problem_id": "PC-003806",
        "n_checked_by_calculation": len(checks),
        "n_flagged": n_flagged,
        "n_manual_reading_only": len(MANUAL_SOURCES),
        "checked_by_calculation": checks,
        "manual_reading_only": MANUAL_SOURCES,
    }
    blob = json.dumps(res, indent=2, sort_keys=True) + "\n"
    if args.write:
        OUT_PATH.write_text(blob, encoding="utf-8")
        print(f"LIT_AUDIT_WRITTEN calc={len(checks)} flagged={n_flagged} manual={len(MANUAL_SOURCES)}")
    if args.verify or not args.write:
        assert OUT_PATH.is_file(), f"Missing {OUT_PATH}"
        assert OUT_PATH.read_text(encoding="utf-8") == blob, "literature_audit.json differs from live replay"
        print(f"LIT_AUDIT=PASS calc={len(checks)} flagged={n_flagged} manual={len(MANUAL_SOURCES)}")


if __name__ == "__main__":
    main()
