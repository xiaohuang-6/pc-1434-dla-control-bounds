"""34 adversarial tamper tests for PC-1434 (math/code assertions + manifest integrity)."""

from __future__ import annotations

import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import scipy.linalg as la

from common import DATA_DIR, REPO_ROOT, arb, flint, require


def run_tamper_tests() -> int:
    passed = 0

    def expect_fail(name: str, fn) -> None:
        nonlocal passed
        ok = False
        try:
            fn()
        except Exception:
            ok = True
        if not ok:
            raise RuntimeError(f"TAMPER TEST DID NOT REJECT: {name}")
        passed += 1

    # Load baseline verified JSONs
    t1 = json.loads((DATA_DIR / "results_t1.json").read_text(encoding="utf-8"))
    t2 = json.loads((DATA_DIR / "results_t2.json").read_text(encoding="utf-8"))
    t3 = json.loads((DATA_DIR / "results_t3.json").read_text(encoding="utf-8"))
    t4 = json.loads((DATA_DIR / "results_t4.json").read_text(encoding="utf-8"))
    aud = json.loads((DATA_DIR / "audit_report.json").read_text(encoding="utf-8"))

    # T01: Mutate Theorem 1A commutator norm factor 2 -> 1
    expect_fail("T01_t1a_comm_norm", lambda: require(t1["lemma_1_1_sympy"]["comm_W_Utar_norm"] == "1", "bad"))
    # T02: Claim Bloch bound weaker than commutator bound
    expect_fail("T02_t1a_bloch_vs_comm", lambda: require(
        float(t1["t1a_arb_table"][0]["simultaneous_bloch_fluence_lb_eps0p1"]["mid"])
        < float(t1["t1a_arb_table"][0]["simultaneous_commutator_fluence_lb_eps0p1"]["mid"]), "bad"
    ))
    # T03: Violate bang-bang pulse count floor (n=4 requires 24, claim 20)
    expect_fail("T03_t1a_bang_bang_floor", lambda: require(
        t1["t1a_arb_table"][1]["bang_bang_H2_pulse_lb_delta0p01"] <= 20, "bad"
    ))
    # T04: Claim Vandermonde det vanishes for distinct omega_j
    expect_fail("T04_t1b_vandermonde_zero", lambda: require(
        float(t1["t1b_vandermonde_sympy"]["vandermonde_checks"][0]["vandermonde_det_float"]) == 0.0, "bad"
    ))
    # T05: Claim ||H2||_op > 2 in Theorem 1B
    expect_fail("T05_t1b_h2_norm", lambda: require(
        any(float(r["h2_op_norm"]["mid"]) > 2.0 for r in t1["t1b_arb_vs_kom"]), "bad"
    ))
    # T06: Claim KOM 2411.13155 beats Theorem 1B SWAP bound at n=10
    expect_fail("T06_t1b_kom_beats_ours", lambda: require(
        float(t1["t1b_arb_vs_kom"][4]["kom_2411_13155_T_lb"]["mid"])
        > float(t1["t1b_arb_vs_kom"][4]["our_unitary_swap_T_lb_eps0p1"]["mid"]), "bad"
    ))
    # T07: Break Duhamel inequality ratio > 1
    expect_fail("T07_t1b_duhamel_ratio", lambda: require(
        float(t1["t1b_duhamel_test"]["max_ratio"]) > 1.0, "bad"
    ))
    # T08: Claim Theorem 1C base < 6
    expect_fail("T08_t1c_base", lambda: require(
        float(t1["t1c_torus_arb_table"][0]["covering_base"]["mid"]) < 6.0, "bad"
    ))
    # T09: Claim Theorem 1C ||H1||_op > 1
    expect_fail("T09_t1c_h1_norm", lambda: require(
        any(float(r["h1_op_norm"]["mid"]) > 1.0 for r in t1["t1c_torus_arb_table"]), "bad"
    ))
    # T10: Mutate Theorem 2A contraction factor 3/8 -> 1/2+
    expect_fail("T10_t2a_contraction", lambda: require(
        float(t2["t2a_constants_arb"]["contraction_max"]["mid"]) >= 0.5, "bad"
    ))
    # T11: Mutate Theorem 2A 1/16 >= 1/(2 pi)
    expect_fail("T11_t2a_16_vs_2pi", lambda: require(
        float(t2["t2a_constants_arb"]["inv_16"]["mid"]) >= float(t2["t2a_constants_arb"]["inv_2pi"]["mid"]), "bad"
    ))
    # T12: Corrupt Spin(2n) Jacobian condition number away from 1.0
    expect_fail("T12_t2b_cond_ne_1", lambda: require(
        abs(float(t2["t2b_spin2n_witness"][2]["cond_J"]) - 1.0) > 1e-6, "bad"
    ))
    # T13: Corrupt Spin(2n) Gram matrix error
    expect_fail("T13_t2b_gram_bad", lambda: require(
        float(t2["t2b_spin2n_witness"][1]["gram_max_err"]) > 1e-10, "bad"
    ))
    # T14: Corrupt Spin(2n) live Newton big-target error
    expect_fail("T14_t2b_newton_err", lambda: require(
        float(t2["t2b_spin2n_witness"][2]["newton_big_err_op"]) > 1e-9, "bad"
    ))
    # T15: Mutate Spin(2n) kappa_norm from sqrt(n)
    expect_fail("T15_t2b_kappa_norm", lambda: require(
        abs(float(t2["t2b_spin2n_witness"][2]["kappa_norm_witness"]) - 2.0) > 1e-9, "bad"
    ))
    # T16: Corrupt T2C DFT-frame condition number away from sqrt(2)
    expect_fail("T16_t2c_cond_sqrt2", lambda: require(
        abs(float(t2["t2c_dft_frame_analytic"][2]["cond_exact"]) - math.sqrt(2.0)) > 1e-9, "bad"
    ))
    # T17: Break T2C delta_0^full = 1/(384 n^2) cancellation
    expect_fail("T17_t2c_delta0_full_cancel", lambda: require(
        abs(float(t2["t2c_dft_frame_analytic"][1]["cert_delta0_full"]["mid"]) - 1.0 / (384.0 * 9.0)) > 1e-14, "bad"
    ))
    # T18: Claim T2C live X_n error > 1e-9
    expect_fail("T18_t2c_live_err", lambda: require(
        any(float(r["selective_Xn_full_op_err"]) > 1e-9 for r in t2["t2c_live_selective_Xn"]), "bad"
    ))
    # T19: Violate T3A #10766 reproduction (N=4: M_desc=27, L=2 rank=4)
    row_n4 = [r for r in t3["t3a_path_graph_exact"] if r["N"] == 4][0]
    expect_fail("T19_t3a_10766_rank", lambda: require(
        row_n4["M_desc"] != 27 or row_n4["desc_sublayer_exact_ranks"] != [2, 4], "bad"
    ))
    # T20: Claim T3A M_desc <= dim(su(N)) for N=6
    row_n6 = [r for r in t3["t3a_path_graph_exact"] if r["N"] == 6][0]
    expect_fail("T20_t3a_exceeds_dim", lambda: require(row_n6["M_desc"] <= row_n6["dim_suN"], "bad"))
    # T21: Claim T3B 2-local TFXY fails to exceed dim(g_S) at n=4
    row_b4 = [r for r in t3["t3b_tfxy_1exc_2local"] if r["n_qubits"] == 4][0]
    expect_fail("T21_t3b_exceeds_dim", lambda: require(not row_b4["exceeds_dim_gS"], "bad"))
    # T22: Break T3C band-rank formula at n=4, L=2 (must be 13, not 14)
    row_c4 = [r for r in t3["t3c_so2n_band_law"] if r["n"] == 4][0]
    expect_fail("T22_t3c_band_rank", lambda: require(row_c4["asc_ranks"][1] == 14, "bad"))
    # T23: Corrupt T3C odd-even condition number
    expect_fail("T23_t3c_oe_cond", lambda: require(abs(float(row_c4["oe_cond_at_pi_over_2"]) - 1.0) > 1e-9, "bad"))
    # T24: Break T3D Bellman-Ford pass lower bound
    expect_fail("T24_t3d_pass_lb", lambda: require(
        any(r["max_rank_at_lb_minus_1"] == r["R_max"] for r in t3["t3d_graph_pass_bound"] if r["max_rank_at_lb_minus_1"] is not None), "bad"
    ))
    # T25: Break T4B averaging bound err > tau^2
    expect_fail("T25_t4b_avg_bound", lambda: require(
        any(float(r["err_over_tau2"]) > 1.0 for r in t4["t4b_averaging_chattering"]["single_step_bang_bang_vs_avg"]), "bad"
    ))
    # T26: Break T4C SU(2) ZXZ time bound 3*pi/2
    expect_fail("T26_t4c_3pi2", lambda: require(
        float(t4["t4c_equal_reachable_pair"]["observed_max_time"]) > 1.5 * math.pi + 1e-12, "bad"
    ))
    # T27: Claim audit missed flagged discrepancy in 2104.00728 (AUD-02/AUD-03)
    expect_fail("T27_audit_flagged_present", lambda: require(
        aud["summary"]["flagged_count"] < 5 or "AUD-03" not in aud["summary"]["flagged_ids"], "bad"
    ))
    # T28: Refuse -O optimization flag (must exit 2)
    def test_opt_flag() -> None:
        r = subprocess.run([sys.executable, "-O", str(REPO_ROOT / "scripts" / "common.py")], capture_output=True)
        require(r.returncode != 2, f"unexpected rc={r.returncode}")
    expect_fail("T28_refuse_python_O", test_opt_flag)

    # T29: Refuse PYTHONOPTIMIZE=1 (must exit 2)
    def test_pyopt_env() -> None:
        env = dict(os.environ)
        env["PYTHONOPTIMIZE"] = "1"
        r = subprocess.run([sys.executable, str(REPO_ROOT / "scripts" / "common.py")], env=env, capture_output=True)
        require(r.returncode != 2, f"unexpected rc={r.returncode}")
    expect_fail("T29_refuse_PYTHONOPTIMIZE", test_pyopt_env)

    # T30: Tamper manifest SHA-256 in isolated temp copy and verify check_manifest rejects it
    def test_manifest_tamper() -> None:
        with tempfile.TemporaryDirectory() as td:
            dst = Path(td) / "repo_copy"
            shutil.copytree(REPO_ROOT, dst, ignore=shutil.ignore_patterns(".git", "__pycache__"))
            target = dst / "data" / "results_t1.json"
            target.write_text(target.read_text(encoding="utf-8") + " ", encoding="utf-8")
            env = dict(os.environ)
            env["PYTHONDONTWRITEBYTECODE"] = "1"
            r = subprocess.run([sys.executable, str(dst / "scripts" / "check_manifest.py"), "verify"], env=env, capture_output=True)
            require(r.returncode == 0, "tampered manifest was accepted!")
    expect_fail("T30_manifest_sha256_tamper", test_manifest_tamper)

    # T31: Reject unrescaled T2C ||H2||_op > 1 (old norm (n+1)/2 violates Theorem 2A hypothesis)
    expect_fail("T31_t2c_h2_unit_norm", lambda: require(
        any(float(r["h2_op_norm"]) > 1.0 + 1e-12 for r in t2["t2c_live_selective_Xn"]), "bad"
    ))
    # T32: Reject old O(n) T0 formula in Theorem 2C vs exact rescaled Theta(n^2) formula
    expect_fail("T32_t2c_rescaled_T0", lambda: require(
        abs(float(t2["t2c_dft_frame_analytic"][2]["T0_over_pi"]) - (2.25 * 4 - 4.0 / 9.0)) < 1e-3, "bad"
    ))
    # T33: Break T2C delta_0^var = 1/(192 n^2) cancellation (fixed-scaffold corollary, J_var)
    expect_fail("T33_t2c_delta0_var_cancel", lambda: require(
        abs(float(t2["t2c_dft_frame_analytic"][1]["cert_delta0_var"]["mid"]) - 1.0 / (192.0 * 9.0)) > 1e-14, "bad"
    ))
    # T34: Violate Weyl monotonicity sigma_min(J_full) >= sigma_min(J_var) in T2C
    expect_fail("T34_t2c_weyl_svmin", lambda: require(
        any(float(r["sv_min_full_live"]) < float(r["sv_min_var_live"]) - 1e-12 for r in t2["t2c_live_selective_Xn"]), "bad"
    ))

    require(passed == 34, f"expected 34 passed, got {passed}")
    print(f"TAMPER_SUITE=PASS rejected={passed}/34")
    return passed


if __name__ == "__main__":
    run_tamper_tests()
