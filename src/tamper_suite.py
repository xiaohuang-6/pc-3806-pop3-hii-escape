#!/usr/bin/env python3
"""36 adversarial math/physics, convergence, determinism & manifest tamper tests for PC-003806."""
import argparse
import hashlib
import json
import math
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

if not __debug__:
    sys.stderr.write("ERROR: refusing to run under python3 -O\n")
    raise SystemExit(2)

import mpmath as mp

mp.mp.dps = 50
ROOT = Path(__file__).resolve().parent.parent


def _expect_fail(fn, name):
    try:
        fn()
    except (AssertionError, ValueError, KeyError, RuntimeError, subprocess.CalledProcessError):
        return (name, True)
    raise AssertionError(f"Tamper test FAILED to reject corruption: {name}")


def _copy_repo(dst: Path):
    for p in ROOT.rglob("*"):
        rel = p.relative_to(ROOT)
        if ".git" in rel.parts or "__pycache__" in rel.parts:
            continue
        if p.name == "pop3_solver":
            continue
        target = dst / rel
        if p.is_dir():
            target.mkdir(parents=True, exist_ok=True)
        else:
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(p, target)


def run_all():
    results = []
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)

        # Helper to run script in cloned temp repo and assert nonzero exit
        def run_tampered_script(script_rel, args, mutate_fn, name):
            sub = tmp / name
            _copy_repo(sub)
            mutate_fn(sub)
            def _do():
                subprocess.run(
                    [sys.executable, "-B", str(sub / script_rel)] + args,
                    cwd=sub, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                )
            results.append(_expect_fail(_do, name))

        # --- Group A: Manifest SHA-256 tamper tests (5 tests) ---
        def mut_manifest_sha(d):
            m = json.loads((d / "manifest.json").read_text())
            k = sorted(m["files"])[0]
            h = m["files"][k]["sha256"]
            m["files"][k]["sha256"] = ("0" if h[0] != "0" else "1") + h[1:]
            (d / "manifest.json").write_text(json.dumps(m, indent=2))
        run_tampered_script("src/build_manifest.py", ["--verify"], mut_manifest_sha, "T01_manifest_sha_flip")

        def mut_manifest_byte(d):
            p = d / "README.md"
            p.write_text(p.read_text() + " ")
        run_tampered_script("src/build_manifest.py", ["--verify"], mut_manifest_byte, "T02_manifest_extra_byte")

        def mut_manifest_missing(d):
            (d / "data" / "symbolic_proofs.json").unlink()
        run_tampered_script("src/build_manifest.py", ["--verify"], mut_manifest_missing, "T03_manifest_missing_file")

        def mut_manifest_extra(d):
            (d / "rogue.txt").write_text("rogue\n")
        run_tampered_script("src/build_manifest.py", ["--verify"], mut_manifest_extra, "T04_manifest_untracked_file")

        def mut_manifest_id(d):
            m = json.loads((d / "manifest.json").read_text())
            m["problem_id"] = "PC-999999"
            (d / "manifest.json").write_text(json.dumps(m, indent=2))
        run_tampered_script("src/build_manifest.py", ["--verify"], mut_manifest_id, "T05_manifest_wrong_pc_id")

        # --- Group B: Optimizer refusal (-O and PYTHONOPTIMIZE=1) (2 tests) ---
        def _run_dash_O():
            subprocess.run(
                [sys.executable, "-O", "-B", str(ROOT / "src/arb_certify.py"), "--verify"],
                cwd=ROOT, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
            )
        results.append(_expect_fail(_run_dash_O, "T06_refuse_python_dash_O"))

        def _run_pyopt():
            env = dict(**__import__("os").environ, PYTHONOPTIMIZE="1")
            subprocess.run(
                [sys.executable, "-B", str(ROOT / "src/arb_certify.py"), "--verify"],
                cwd=ROOT, env=env, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
            )
        results.append(_expect_fail(_run_pyopt, "T07_refuse_PYTHONOPTIMIZE"))

        # --- Group C: T1 Bondi-Parker & injection math tamper tests (5 tests) ---
        def mut_t1_w_wind(d):
            j = json.loads((d / "data/pop3_results.json").read_text())
            j["T1"]["w_wind"][0] *= 1.01
            (d / "data/pop3_results.json").write_text(json.dumps(j))
        run_tampered_script("src/arb_certify.py", ["--verify"], mut_t1_w_wind, "T08_t1_lambert_w_perturb")

        def mut_t1_w_inflow(d):
            j = json.loads((d / "data/pop3_results.json").read_text())
            j["T1"]["w_inflow"][-1] *= 1.05
            (d / "data/pop3_results.json").write_text(json.dumps(j))
        run_tampered_script("src/arb_certify.py", ["--verify"], mut_t1_w_inflow, "T09_t1_inflow_branch_perturb")

        def mut_t1_erfc(d):
            j = json.loads((d / "data/pop3_results.json").read_text())
            j["T1"]["erfc_ratio_02_vs_20"] *= 1.001
            (d / "data/pop3_results.json").write_text(json.dumps(j))
        run_tampered_script("src/arb_certify.py", ["--verify"], mut_t1_erfc, "T10_t1_gaussian_erfc_ratio")

        def mut_t1_col(d):
            j = json.loads((d / "data/pop3_results.json").read_text())
            j["T1"]["col_ratio_02_vs_20"] *= 0.99
            (d / "data/pop3_results.json").write_text(json.dumps(j))
        run_tampered_script("src/arb_certify.py", ["--verify"], mut_t1_col, "T11_t1_gaussian_col_ratio")

        def mut_sym_t1(d):
            j = json.loads((d / "data/symbolic_proofs.json").read_text())
            j["T1"]["sonic_point"]["F_min"] = 2
            (d / "data/symbolic_proofs.json").write_text(json.dumps(j))
        run_tampered_script("src/exact_symbolic_proofs.py", ["--verify"], mut_sym_t1, "T12_sym_t1_sonic_min")

        # --- Group D: T2 Voigt, Legendre cone, Neufeld peak, PDE order tamper tests (8 tests) ---
        def mut_voigt_core(d):
            j = json.loads((d / "data/pop3_results.json").read_text())
            j["T2"]["voigt_H_1e4K"][0] *= 1.001
            (d / "data/pop3_results.json").write_text(json.dumps(j))
        run_tampered_script("src/arb_certify.py", ["--verify"], mut_voigt_core, "T13_t2_voigt_core_perturb")

        def mut_voigt_wing(d):
            j = json.loads((d / "data/pop3_results.json").read_text())
            j["T2"]["voigt_H_1e4K"][-1] *= 1.02
            (d / "data/pop3_results.json").write_text(json.dumps(j))
        run_tampered_script("src/arb_certify.py", ["--verify"], mut_voigt_wing, "T14_t2_voigt_wing_perturb")

        def mut_nu20(d):
            j = json.loads((d / "data/pop3_results.json").read_text())
            j["T2"]["nu1_20deg"] += 0.01
            (d / "data/pop3_results.json").write_text(json.dumps(j))
        run_tampered_script("src/arb_certify.py", ["--verify"], mut_nu20, "T15_t2_legendre_nu1_20deg")

        def mut_nu45(d):
            j = json.loads((d / "data/pop3_results.json").read_text())
            j["T2"]["nu1_45deg"] -= 0.005
            (d / "data/pop3_results.json").write_text(json.dumps(j))
        run_tampered_script("src/arb_certify.py", ["--verify"], mut_nu45, "T16_t2_legendre_nu1_45deg")

        def mut_peak_u(d):
            j = json.loads((d / "data/pop3_results.json").read_text())
            j["T2"]["neufeld_peak_u"] *= 1.01
            (d / "data/pop3_results.json").write_text(json.dumps(j))
        run_tampered_script("src/arb_certify.py", ["--verify"], mut_peak_u, "T17_t2_neufeld_peak_u")

        def mut_cmf(d):
            j = json.loads((d / "data/pop3_results.json").read_text())
            j["T2"]["slab_MF_prefactor"] *= 1.05
            (d / "data/pop3_results.json").write_text(json.dumps(j))
        run_tampered_script("src/arb_certify.py", ["--verify"], mut_cmf, "T18_t2_slab_MF_prefactor")

        def mut_bench_order(d):
            j = json.loads((d / "data/pop3_results.json").read_text())
            j["T2"]["slab_analytic_bench"][-1]["M_F"] = j["T2"]["slab_analytic_bench"][-2]["M_F"]
            (d / "data/pop3_results.json").write_text(json.dumps(j))
        run_tampered_script("src/arb_certify.py", ["--verify"], mut_bench_order, "T19_t2_pde_order_stall")

        def mut_sym_t2(d):
            j = json.loads((d / "data/symbolic_proofs.json").read_text())
            j["T2"]["slab_peak_equation"] = "u * tanh(u) = 1/3"
            (d / "data/symbolic_proofs.json").write_text(json.dumps(j))
        run_tampered_script("src/exact_symbolic_proofs.py", ["--verify"], mut_sym_t2, "T20_sym_t2_peak_eq")

        # --- Group E: T3 Snowplow, Lambert-W window & RK4 tamper tests (4 tests) ---
        def mut_t3_arb(d):
            j = json.loads((d / "data/arb_certificates.json").read_text())
            j["T3"]["demo_y_upper_50d"] = "1.0"
            (d / "data/arb_certificates.json").write_text(json.dumps(j))
        run_tampered_script("src/arb_certify.py", ["--verify"], mut_t3_arb, "T21_t3_lambert_window_upper")

        def mut_t3_rk4(d):
            j = json.loads((d / "data/pop3_results.json").read_text())
            j["T3"]["rk4_convergence"][-1]["t_break_rB_yr"] *= 1.1
            (d / "data/pop3_results.json").write_text(json.dumps(j))
        run_tampered_script("src/arb_certify.py", ["--verify"], mut_t3_rk4, "T22_t3_rk4_convergence")

        def mut_sym_t3_eq(d):
            j = json.loads((d / "data/symbolic_proofs.json").read_text())
            j["T3"]["equatorial_shadow_fraction"] = "sin(theta_break)"
            (d / "data/symbolic_proofs.json").write_text(json.dumps(j))
        run_tampered_script("src/exact_symbolic_proofs.py", ["--verify"], mut_sym_t3_eq, "T23_sym_t3_shadow_frac")

        def mut_sym_t3_mom(d):
            j = json.loads((d / "data/symbolic_proofs.json").read_text())
            j["T3"]["momentum_snowplow_exponent"] = "1 / (4 - p)"
            (d / "data/symbolic_proofs.json").write_text(json.dumps(j))
        run_tampered_script("src/exact_symbolic_proofs.py", ["--verify"], mut_sym_t3_mom, "T24_sym_t3_snowplow_exp")

        # --- Group F: T4 Legacy audit tamper tests (4 tests) ---
        def mut_t4_cpp(d):
            j = json.loads((d / "data/pop3_results.json").read_text())
            j["T4_legacy"]["demand_exact_R05_c1"] *= 1.01
            (d / "data/pop3_results.json").write_text(json.dumps(j))
        run_tampered_script("src/arb_certify.py", ["--verify"], mut_t4_cpp, "T25_t4_arctan_integral_cpp")

        def mut_t4_leg_n(d):
            j = json.loads((d / "data/legacy_audit.json").read_text())
            j["total_realizations"] = 1000
            (d / "data/legacy_audit.json").write_text(json.dumps(j))
        run_tampered_script("src/audit_legacy.py", ["--verify"], mut_t4_leg_n, "T26_t4_legacy_realizations")

        def mut_t4_leg_int(d):
            j = json.loads((d / "data/legacy_audit.json").read_text())
            j["integral_check_R05_c1"]["exact_arctan"] += 0.01
            (d / "data/legacy_audit.json").write_text(json.dumps(j))
        run_tampered_script("src/audit_legacy.py", ["--verify"], mut_t4_leg_int, "T27_t4_legacy_arctan_tamper")

        def mut_t4_leg_def(d):
            j = json.loads((d / "data/legacy_audit.json").read_text())
            j["defects_catalog"] = j["defects_catalog"][:-1]
            (d / "data/legacy_audit.json").write_text(json.dumps(j))
        run_tampered_script("src/audit_legacy.py", ["--verify"], mut_t4_leg_def, "T28_t4_legacy_defects_drop")

        # --- Group G: Primary-source audit tamper tests (2 tests) ---
        def mut_lit_flag(d):
            j = json.loads((d / "data/literature_audit.json").read_text())
            j["checked_by_calculation"][0]["computed_value"] += 1.0
            (d / "data/literature_audit.json").write_text(json.dumps(j))
        run_tampered_script("src/audit_primary_sources.py", ["--verify"], mut_lit_flag, "T29_lit_computed_val_tamper")

        def mut_lit_status(d):
            j = json.loads((d / "data/literature_audit.json").read_text())
            j["schema"] = "pc-fake/0"
            (d / "data/literature_audit.json").write_text(json.dumps(j))
        run_tampered_script("src/audit_primary_sources.py", ["--verify"], mut_lit_status, "T30_lit_schema_tamper")

        # --- Group H: Round-2 new physics/convergence tamper tests (4 tests) ---
        def mut_cone_mms(d):
            j = json.loads((d / "data/pop3_results.json").read_text())
            j["T2"]["cone_mms_bench"][-1]["M_F"] = j["T2"]["cone_mms_bench"][-2]["M_F"]
            (d / "data/pop3_results.json").write_text(json.dumps(j))
        run_tampered_script("src/arb_certify.py", ["--verify"], mut_cone_mms, "T31_t2_cone_mms_order_stall")

        def mut_pillbox(d):
            j = json.loads((d / "data/pop3_results.json").read_text())
            j["T2"]["pillbox_modal"]["L_cap_abs_face_20deg"] *= 1.01
            (d / "data/pop3_results.json").write_text(json.dumps(j))
        run_tampered_script("src/arb_certify.py", ["--verify"], mut_pillbox, "T32_t2_pillbox_modal_perturb")

        def mut_tdisk(d):
            j = json.loads((d / "data/pop3_results.json").read_text())
            j["T3"]["rk4_convergence"][-1]["t_break_disk_yr"] *= 1.1
            (d / "data/pop3_results.json").write_text(json.dumps(j))
        run_tampered_script("src/arb_certify.py", ["--verify"], mut_tdisk, "T33_t3_t_break_disk_perturb")

        def mut_lcrit(d):
            j = json.loads((d / "data/pop3_results.json").read_text())
            j["T3"]["leak_fac_thresholds"]["jet_plus_lya_pd4e9"] = 0.2
            (d / "data/pop3_results.json").write_text(json.dumps(j))
        run_tampered_script("src/arb_certify.py", ["--verify"], mut_lcrit, "T34_t3_leak_crit_tamper")

        # --- Group I: Round-3 sensitivity & core-regularization tamper tests (2 tests) ---
        def mut_score_sens(d):
            j = json.loads((d / "data/pop3_results.json").read_text())
            j["T2"]["cone_s_core_sensitivity"][-1]["M_F"] = 0.10
            (d / "data/pop3_results.json").write_text(json.dumps(j))
        run_tampered_script("src/arb_certify.py", ["--verify"], mut_score_sens, "T35_t2_score_sens_tamper")

        def mut_rinit_fh2(d):
            j = json.loads((d / "data/pop3_results.json").read_text())
            for r in j["T3"]["leak_threshold_grid"]:
                if r["R_init_au"] == 1.0 and r["f_H2"] == 0.0:
                    r["L_crit"] = 0.95
            (d / "data/pop3_results.json").write_text(json.dumps(j))
        run_tampered_script("src/arb_certify.py", ["--verify"], mut_rinit_fh2, "T36_t3_rinit_fh2_thresh_tamper")

    passed = sum(1 for _, ok in results if ok)
    assert passed == 36, f"Expected 36/36 tamper tests rejected, got {passed}/36"
    print(f"TAMPER_SUITE_REJECTED={passed}/36")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify", action="store_true")
    ap.parse_args()
    run_all()
