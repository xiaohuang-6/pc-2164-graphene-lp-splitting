#!/usr/bin/env python3
"""
verify.py — Strict self-contained verification & 30-test adversarial tamper
suite for PC-2164 (arXiv:2605.27319v2), revision 3.

Refuses python3 -O / -OO (exit code 2).
Usage:
  python3 -B verify.py
  python3 -B verify.py --run-tamper
"""
import argparse
import csv
import hashlib
import json
import math
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

if sys.flags.optimize != 0:
    print("ERROR: python3 -O / -OO is refused (assertions must remain active).", file=sys.stderr)
    sys.exit(2)

REPO = Path(__file__).resolve().parent


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def verify_manifest(repo_dir: Path) -> int:
    mf = json.loads((repo_dir / "manifest.json").read_text(encoding="utf-8"))
    assert mf.get("schema") == "pc-manifest/1", "bad manifest schema"
    assert mf.get("problem") == "PC-2164", "bad manifest problem"
    files = mf["files"]
    assert len(files) == mf["file_count"], "manifest file_count mismatch"
    for rel, meta in files.items():
        p = repo_dir / rel
        assert p.is_file(), f"missing manifest file: {rel}"
        assert p.stat().st_size == meta["bytes"], f"size mismatch: {rel}"
        assert sha256_file(p) == meta["sha256"], f"sha256 mismatch: {rel}"
    return len(files)


def verify_core(repo_dir: Path) -> dict:
    data = repo_dir / "data"
    th = json.loads((data / "theorems.json").read_text(encoding="utf-8"))
    au = json.loads((data / "audit_report.json").read_text(encoding="utf-8"))
    mm = json.loads((data / "model_matrix.json").read_text(encoding="utf-8"))
    sm = json.loads((data / "sim_summary.json").read_text(encoding="utf-8"))

    assert th["schema"] == "pc-2164-theorems/3", "bad theorems schema"
    assert au["schema"] == "pc-2164-audit/2", "bad audit schema"
    assert sm["schema"] == "pc-2164-cpp17/1", "bad cpp17 schema"
    assert mm["schema"] == "pc-2164-model-comparison/3", "bad model_matrix schema"

    # 1. Theorem 1 exact symbolic & interlacing invariants
    t1 = th["theorem_1_interlacing_and_collapse"]
    assert t1["pzw_charpoly_residual"] == "0", "PZW charpoly nonzero"
    assert t1["eq4_B0_asymptote_residual"] == "0", "Eq 4 B=0 residual nonzero"
    assert t1["resonant_eigenvalues_residual"] == "0", "resonant eigenvalues residual nonzero"
    assert t1["photonic_weight_residual"] == "0", "photonic weight residual nonzero"
    assert t1["secular_3mode_residual"] == "0", "3-mode secular residual nonzero"
    assert t1["strict_monotonicity_verified"] is True, "monotonicity not verified"
    assert t1["bright_dark_orthogonality_residual"] == "0", "bright/dark orthogonality nonzero"
    assert t1["bright_dark_decoupling_verified"] is True, "bright/dark decoupling failed"
    assert float(t1["thermal_coth_minus_1_3K"]["hi"]) < 1e-8, "thermal shift too large"
    assert len(t1["interlacing_n705_fp050"]) == 9, "expected 9 interlacing B points"
    for row in t1["interlacing_n705_fp050"]:
        f1 = float(row["f_cyc_THz"])
        f2 = float(row["f_mp2_THz"])
        lp = float(row["coh_LP_THz"])
        mp = float(row["coh_MP_THz"])
        up = float(row["coh_UP_THz"])
        lpi = float(row["inc_LP2_THz"])
        lp1 = float(row["inc_LP1_THz"])
        assert 0.0 < lp < f1 < mp < f2 < up, f"interlacing violated at B={row['B_T']}"
        assert lp1 < lpi < f2 and lpi < 1.30, f"incoherent LP2 violated at B={row['B_T']}"
    assert "NO matter mode below w_cyc" in t1["no_go_statement"], "no_go_statement must state w_1 >= w_cyc precondition"

    with open(data / "coherent_sub_fcyc_test.csv", newline="") as f:
        subrows = list(csv.DictReader(f))
    assert len(subrows) == 16, "expected 2 variants x 8 B = 16 coherent sub-f_cyc rows"
    for r in subrows:
        f_sub = float(r["f_sub_THz"])
        f_cyc = float(r["f_cyc_THz"])
        o0 = float(r["coh_Omega0_THz"])
        o1 = float(r["coh_Omega1_THz"])
        o2 = float(r["coh_Omega2_THz"])
        assert 0.0 < o0 < f_sub < o1 < f_cyc < o2, f"sub-f_cyc interlacing violated: {r}"
        p2 = float(r["lp_peak2_THz"])
        assert (r["peak2_below_fcyc"] == "True") == (int(r["n_lp_peaks"]) >= 2 and p2 < f_cyc)
    sub_2p53_eta = [r for r in subrows if r["variant"] == "eta_sub_0p15" and r["B_T"] == "2.53"][0]
    assert int(sub_2p53_eta["n_lp_peaks"]) == 2 and sub_2p53_eta["peak2_below_fcyc"] == "True"

    # 2. Theorem 2 multipole ratios & R_c invariance
    t2 = th["theorem_2_multipole_exclusion"]
    assert float(t2["R_c_invariance_max_rel_err"]) < 1e-70, "R_c invariance error too large"
    assert 122.0 < float(t2["R_c_resonant_nm"]["mid"]) < 123.0, "R_c out of range"
    # Verify quadrupole amplitude ratio (1/4)*q*R_c matches exact Laguerre ratio to < 1%
    r_asym = float(t2["amp_ratio_qR_over_4_gap6p03"]["mid"])
    r_exact = float(t2["exact_laguerre_ratio_N29_gap6p03"]["mid"])
    assert abs(r_exact - r_asym) / r_exact < 0.01, "exact Laguerre vs (1/4)qR_c mismatch"
    assert float(t2["osc_strength_ratio_gap6p03"]["hi"]) < 1e-3, "quadrupole osc strength not suppressed"
    assert float(t2["quad_3mode_generous_eta005"]["LP_shift_THz"]) < 1e-3, "generous quad LP shift too large"
    assert len(t2["exact_ratios_by_N"]) == 5, "expected 5 N values"
    # Monotonic convergence of c2/sqrt(N) -> 0.5 and c3/N -> 1/6
    assert abs(float(t2["exact_ratios_by_N"][-1]["c2_over_sqrtN"]) - 0.5) < 0.02
    assert abs(float(t2["exact_ratios_by_N"][-1]["c3_over_N"]) - 1.0 / 6.0) < 0.05
    assert int(t2["deltaN3_leading_power_q_lB"]) == 3, "Delta|N|=3 leading power must be 3"

    # 3. Theorem 3 resistive-gate electrodynamics
    t3 = th["theorem_3_resistive_gate_electrodynamics"]
    assert t3["ideal_gate_limit_residual"] == "0"
    assert t3["ungated_limit_residual"] == "0"
    assert t3["ungated_thin_d_limit_residual"] == "0"
    assert t3["q_rc_formula_residual"] == "0"
    assert 5.0 < float(t3["s_p_over_vF_705"]["mid"]) < 6.0
    assert 0.7 < float(t3["T_pow_rel_bare_G_1p5mS"]["mid"]) < 0.85
    assert float(t3["T_pow_rel_bare_sigma_1p5Sm_x_4nm"]["mid"]) > 0.99999
    with open(data / "plasmon_dispersion.csv", newline="") as f:
        prows = list(csv.DictReader(f))
    assert len(prows) == t3["dispersion_rows"] == 45, "plasmon_dispersion row count mismatch"
    for r in prows:
        assert float(r["f_dg_THz"]) < float(r["f_sg_THz"]) < float(r["f_ung_THz"]), "screening ordering violated"
        assert float(r["f_rg_im_THz"]) <= 0.0, "resistive gate must be dissipative (Im <= 0)"

    # 4. Theorem 5 resolvability scaling, parameter-dependent onset sweep, & withdrawn scorecard
    t5 = th["theorem_5_resolvability_and_matrix"]
    assert t5["rayleigh_imp_exponent"] == "3/4"
    assert float(t5["first_panel_resolved_imp_1e12_cm2"]) == 4.32
    n_on_base = float(t5["continuous_onset_0p01_baseline_1e12_cm2"])
    assert 3.0 < n_on_base < 4.32, f"unexpected continuous baseline onset {n_on_base}"
    # Independently recompute baseline M5 peak count at n_on_base - 0.01 (1 peak) and n_on_base (>=2 peaks)
    def _m5_pks_py(n12):
        e_c = 1.602176634e-19
        h_p = 6.62607015e-34
        hb = h_p / (2.0 * math.pi)
        c_l = 299792458.0
        eps0 = 1.0 / (4.0 * math.pi * 1e-7 * c_l * c_l)
        wc = 1.30
        w_cav = 2.0 * math.pi * wc * 1e12
        nu_x = math.sqrt(math.pi * n12 * 1e16 * 1e12 / (4.0 * w_cav * w_cav))
        eta1 = (1.0 / w_cav) * math.sqrt(e_c * e_c * w_cav * 4.0 * nu_x / (4.0 * math.pi * hb * eps0 * 0.16e-3))
        eta1_fit = eta1 * (0.40 / 0.4392)
        eta2_fit = 0.35 * eta1_fit
        fp_n = 0.50 * (n12 / 7.05) ** 0.25
        w2 = math.sqrt(wc * wc + fp_n * fp_n)
        gam = 0.25 * math.sqrt(1.97 / n12)
        kap = 0.45
        def _t(w, wm, g):
            d = (w * w - wc * wc + 1j * w * kap) - (4.0 * g * g * (wc / wm) * w * w) / (w * w - wm * wm + 1j * w * gam)
            return abs(w * kap / d) ** 2
        ws = [0.40 + 0.001 * i for i in range(1901)]
        ts = [0.70 * _t(w, wc, eta1_fit * wc) + 0.30 * _t(w, w2, eta2_fit * math.sqrt(wc * w2)) for w in ws]
        return sum(1 for i in range(1, len(ws) - 1) if 0.55 <= ws[i] <= 1.45 and ts[i] > ts[i - 1] and ts[i] > ts[i + 1] and ts[i] > 0.04)
    assert _m5_pks_py(round(n_on_base - 0.01, 2)) == 1, f"expected 1 peak below {n_on_base}"
    assert _m5_pks_py(n_on_base) >= 2, f"expected >=2 peaks at {n_on_base}"

    with open(data / "resolvability_atlas.csv", newline="") as f:
        rrows = list(csv.DictReader(f))
    assert len(rrows) == t5["atlas_rows"] == 11
    for r in rrows:
        n12 = float(r["n_1e12_cm2"])
        assert float(r["LP1_THz"]) < float(r["LP2_THz"]) < 1.30
        if n12 < 4.0:
            assert int(r["n_peaks_imp"]) == 1, f"unexpected split at low density n={n12}"
        else:
            assert int(r["n_peaks_imp"]) >= 2, f"missing split at high density n={n12}"

    with open(data / "onset_sensitivity.csv", newline="") as f:
        osrows = list(csv.DictReader(f))
    assert len(osrows) == t5["onset_sensitivity_rows"] == 29
    base_row = [r for r in osrows if r["case"] == "baseline"][0]
    assert abs(float(base_row["n_onset_0p01_1e12_cm2"]) - n_on_base) < 1e-9, "baseline onset CSV mismatch"
    fin_ons = [float(r["n_onset_0p01_1e12_cm2"]) for r in osrows if r["status"] == "resolved_le_10" and not r["case"].startswith(("rg_", "ideal_sg_"))]
    assert abs(min(fin_ons) - float(t5["onset_sensitivity_min_finite_1e12_cm2"])) < 1e-9
    assert abs(max(fin_ons) - float(t5["onset_sensitivity_max_finite_1e12_cm2"])) < 1e-9
    assert max(fin_ons) - min(fin_ons) > 2.5, "onset sensitivity span unexpectedly narrow"

    with open(data / "m5_resistive_reconciliation.csv", newline="") as f:
        recrows = list(csv.DictReader(f))
    assert len(recrows) == t5["m5_reconciliation_rows"] == 80, "expected 10 cases x 8 B = 80 rows"
    for r in recrows:
        f_cyc = float(r["f_cyc_THz"])
        p2 = float(r["lp_peak2_THz"])
        assert (r["peak2_below_fcyc"] == "True") == (int(r["n_lp_peaks"]) >= 2 and p2 < f_cyc)
    # Confirm resistive-gate reconciliation matches plasmon_dispersion.csv at n=7.05
    disp_705_map = {r["L_um"]: float(r["f_rg_re_THz"]) for r in prows if r["n_1e12_cm2"] == "7.05"}
    for L_k, c_k in [("6.03", "rg_L6p03_undamped"), ("15.00", "rg_L15_undamped"), ("20.00", "rg_L20_undamped"), ("30.00", "rg_L30_undamped")]:
        rr22 = [r for r in recrows if r["mode_case"] == c_k and r["B_T"] == "2.20"][0]
        assert abs(float(rr22["fp_705_THz"]) - disp_705_map[L_k]) < 1e-6, f"M5 fp mismatch vs plasmon_dispersion for {c_k}"
    # Verify L=6.03, 15, 20 um undamped peaks at 2.2 T lie strictly ABOVE f_cyc=1.13034 THz
    for c_hi in ("rg_L6p03_undamped", "rg_L15_undamped", "rg_L20_undamped"):
        rr22 = [r for r in recrows if r["mode_case"] == c_hi and r["B_T"] == "2.20"][0]
        assert rr22["peak2_below_fcyc"] == "False", f"expected {c_hi} at 2.2 T not below f_cyc"

    def _collect_keys(obj):
        if isinstance(obj, dict):
            ks = set(obj.keys())
            for v in obj.values():
                ks |= _collect_keys(v)
            return ks
        if isinstance(obj, list):
            ks = set()
            for v in obj:
                ks |= _collect_keys(v)
            return ks
        return set()

    assert mm["scoring_status"] == "WITHDRAWN_NO_DEPOSITED_PEAK_DATA"
    assert len(mm["models"]) == t5["matrix_models"] == 8
    mkeys = _collect_keys(mm)
    assert "scores" not in mkeys, "hand-typed 'scores' key must be removed from model_matrix.json"
    mm_raw = json.dumps(mm)
    assert "LEADING_CANDIDATE" not in mm_raw, "obsolete LEADING_CANDIDATE verdict present"
    for m_obj in mm["models"]:
        assert m_obj.get("verdict") not in ("PASS", "FAIL", "6/6")
    source_hits = [m for m in mm["models"] if m.get("proposed_in_source") is True]
    assert {m["id"] for m in source_hits} == {"H1_quadrupole_dN2_Bernstein", "H2a_incoherent_finite_k_mp"}

    # 5. Dynamic primary-source audit (AUD-11 withdrawn; zero hardcoded booleans, recompute every flag!)
    entries = au["checked_by_calculation"]
    assert len(entries) == au["checked_by_calculation_count"] == 14
    assert len(au["manual_reading_only"]) == au["manual_reading_only_count"] == 6
    assert len(au["withdrawn_flags"]) == au["withdrawn_count"] == 1
    assert all(e["id"] != "AUD-11" for e in entries), "AUD-11 must be withdrawn from checked_by_calculation"
    assert au["withdrawn_flags"][0]["id"] == "AUD-11"
    re_flagged = 0
    for e in entries:
        assert e["kind"] == "checked_by_calculation"
        rel = abs(float(e["computed_value"]) - float(e["printed_value"])) / max(abs(float(e["printed_value"])), 1e-30)
        assert abs(rel - float(e["rel_diff"])) < 1e-3 * max(1.0, rel) + 1e-12, f"audit rel_diff tampered: {e['id']}"
        expected_flag = rel > float(e["rel_tol"])
        assert bool(e["flagged"]) == expected_flag, f"audit flag tampered: {e['id']}"
        if expected_flag:
            re_flagged += 1
    assert re_flagged == au["flagged_count"] == 6, f"flagged_count mismatch: {re_flagged} vs {au['flagged_count']}"
    assert (len(entries) - re_flagged) == au["passed_count"] == 8
    # Ensure zero hardcoded 'verified'/'confirmed' keys anywhere in audit JSON
    akeys = _collect_keys(au)
    for k_bad in ("verified", "confirmed", "passed_hardcoded"):
        assert k_bad not in akeys, f"forbidden boolean key {k_bad}"

    # 6. C++17 2D polygonal flake simulation checks + machine-epsilon cross-check
    assert sm["max_hall_skew_err"] < 1e-13, "Hall matrix not skew-symmetric"
    assert sm["rect_k10_rel_err"] < 0.015, "rect k10 benchmark mismatch"
    assert sm["rect_k01_rel_err"] < 0.015, "rect k01 benchmark mismatch"
    assert sm["notched_grid_conv_k0"] < 0.05, "notched grid k0 not converged"
    assert sm["notched_grid_conv_k1"] < 0.05, "notched grid k1 not converged"

    with open(data / "flake_modes_notched_12x12.csv", newline="") as f:
        mrows = list(csv.DictReader(f))
    assert len(mrows) == 10
    ks = [float(r["k_inv_um"]) for r in mrows]
    assert all(ks[i] <= ks[i + 1] + 1e-12 for i in range(len(ks) - 1)), "flake modes not sorted"
    for r in mrows:
        fv = float(r["f_mp_Bx2p53_THz"])
        assert math.isfinite(fv) and 0.0 < fv < 4.0, f"invalid Fetter-Hall root: {r}"

    with open(data / "spectra_models_n705.csv", newline="") as f:
        srows = list(csv.DictReader(f))
    assert len(srows) == 64, "expected 8 B x 8 models = 64 rows"
    # Verify M5_inc_finite_k_mp yields 2 peaks strictly below f_cyc at B=2.4, 2.53, 2.6, 2.8 T
    # while M1, M2, M3, M4 yield strictly 1 peak!
    for B_chk in (2.4, 2.53, 2.6, 2.8):
        m5 = [r for r in srows if abs(float(r["B_T"]) - B_chk) < 1e-3 and r["model"] == "M5_inc_finite_k_mp"][0]
        assert int(m5["n_lp_peaks"]) == 2, f"M5 missing doublet at B={B_chk}"
        assert float(m5["lp_peak1_THz"]) < float(m5["lp_peak2_THz"]) < float(m5["f_cyc_THz"]), f"M5 peak above f_cyc at B={B_chk}"
        for m_no in ("M1_1mode_Hopfield", "M2_coh_1cav_2mp", "M3_coh_dN2_quad", "M4_bound_to_cont"):
            rr = [r for r in srows if abs(float(r["B_T"]) - B_chk) < 1e-3 and r["model"] == m_no][0]
            assert int(rr["n_lp_peaks"]) == 1, f"{m_no} unexpectedly split at B={B_chk}"

    with open(data / "two_cavity_crossover.csv", newline="") as f:
        crows = list(csv.DictReader(f))
    assert len(crows) == 8
    assert int(crows[0]["n_lp_peaks"]) == 2, "J=0 must show doublet"
    assert int(crows[-1]["n_lp_peaks"]) == 1, "J=0.30 THz must merge to singlet"

    # Cross-check C++17 vs Python Arb (machine epsilon)
    cc = sm["crosscheck"]
    t1_err = max(
        abs(cc["nu_x_705"] - float(t1["n705_nu_x"]["mid"])) / float(t1["n705_nu_x"]["mid"]),
        abs(cc["Bx_705_T"] - float(t1["n705_Bx_T"]["mid"])) / float(t1["n705_Bx_T"]["mid"]),
        abs(cc["X_cav_LP_eta040"] - float(t1["photonic_weight_eta040"]["mid"])),
        abs(cc["thermal_x_3K"] - float(t1["thermal_x_3K"]["mid"])) / float(t1["thermal_x_3K"]["mid"]),
        abs(cc["thermal_coth_m1_3K"] - float(t1["thermal_coth_minus_1_3K"]["mid"])) / max(float(t1["thermal_coth_minus_1_3K"]["mid"]), 1e-16),
    )
    t2_err = max(
        abs(cc["R_c_705_nm"] - float(t2["R_c_resonant_nm"]["mid"])) / float(t2["R_c_resonant_nm"]["mid"]),
        abs(cc["amp_ratio_qR4_gap6p03"] - float(t2["amp_ratio_qR_over_4_gap6p03"]["mid"])) / float(t2["amp_ratio_qR_over_4_gap6p03"]["mid"]),
    )
    t3_err = max(
        abs(cc["sp_ideal_705_m_per_s"] - float(t3["s_p_ideal_705_m_per_s"]["mid"])) / float(t3["s_p_ideal_705_m_per_s"]["mid"]),
        abs(cc["q_rc_1p5mS_inv_um"] - float(t3["q_rc_1p5mS_inv_um"]["mid"])) / float(t3["q_rc_1p5mS_inv_um"]["mid"]),
        abs(cc["T_pow_rel_1p5mS"] - float(t3["T_pow_rel_bare_G_1p5mS"]["mid"])),
    )
    rg20 = [r for r in prows if r["n_1e12_cm2"] == "7.05" and r["L_um"] == "20.00"][0]
    t3_rg_err = max(
        abs(cc["f_rg20_re_THz"] - float(rg20["f_rg_re_THz"])),
        abs(cc["f_rg20_im_THz"] - float(rg20["f_rg_im_THz"])),
    )
    lp1_py = 1.30 * (math.sqrt(1.0 + 0.40 * 0.40) - 0.40)
    w2_050 = math.sqrt(1.30 * 1.30 + 0.25)
    c1_py = 4.0 * (0.40 * 1.30) ** 2
    c2_py = 4.0 * (0.15 * math.sqrt(1.30 * w2_050)) ** 2 * (1.30 / w2_050)
    ulo, uhi = 1.30 * 1.30 + 1e-9, w2_050 * w2_050 - 1e-9
    for _ in range(100):
        um = 0.5 * (ulo + uhi)
        if 1.0 - 1.30 * 1.30 / um - c1_py / (um - 1.30 * 1.30) - c2_py / (um - w2_050 * w2_050) < 0.0:
            ulo = um
        else:
            uhi = um
    mp_py = math.sqrt(0.5 * (ulo + uhi))
    tr2 = 1.30 * 1.30 + w2_050 * w2_050 + c2_py
    lp2_py = math.sqrt(0.5 * (tr2 - math.sqrt(tr2 * tr2 - 4.0 * 1.30 * 1.30 * w2_050 * w2_050)))
    t5_err = max(
        abs(cc["lp1_res_THz"] - lp1_py),
        abs(cc["mp_coh_res_THz"] - mp_py),
        abs(cc["lp2_inc_res_THz"] - lp2_py),
    )

    assert t1_err < 1e-13, f"T1 crosscheck err={t1_err}"
    assert t2_err < 1e-13, f"T2 crosscheck err={t2_err}"
    assert t3_err < 1e-13, f"T3 crosscheck err={t3_err}"
    assert t3_rg_err < 1e-6, f"T3 rg20 err={t3_rg_err}"
    assert t5_err < 1e-13, f"T5 crosscheck err={t5_err}"

    # 7. Hygiene: zero .pyc, zero leaks, valid trace/events.jsonl
    pycs = list(repo_dir.rglob("*.pyc"))
    assert len(pycs) == 0, f"found .pyc files: {pycs}"
    trace_lines = (repo_dir / "trace" / "events.jsonl").read_text(encoding="utf-8").strip().splitlines()
    assert len(trace_lines) >= 10, "trace too short"
    prev_seq = 0
    for ln in trace_lines:
        ev = json.loads(ln)
        assert ev["schema"] == "pc-trace/1" and ev["problem"] == "PC-2164"
        assert ev["seq"] == prev_seq + 1
        prev_seq = ev["seq"]

    # Dynamic leak regexes (assembled so this file never self-matches)
    leak_pats = [
        "/pscr" + "atch/sd/",
        "/glo" + "bal/homes/",
        "/glo" + "bal/cfs/",
        r"\bxhu" + r"ang6\b",
        r"\blog" + r"in\d+\b",
        r"\bn" + r"id\d{6}\b",
        r"\bgh" + r"[pousr]_",
        r"\bm5" + r"446\b",
        "f24722d8-0336-41af-" + "a8e8-408ec3e56985",
        "1d760c70-c9e1-44de-" + "97ad-5520b9df270c",
    ]
    leaks = []
    for p in sorted(repo_dir.rglob("*")):
        if p.is_file() and ".git" not in p.parts:
            txt = p.read_text(encoding="utf-8", errors="ignore")
            for pat in leak_pats:
                if re.search(pat, txt):
                    leaks.append((p.relative_to(repo_dir).as_posix(), pat))
    assert len(leaks) == 0, f"leak hits: {leaks}"

    return {
        "T1_err": t1_err,
        "T2_err": t2_err,
        "T3_err": t3_err,
        "T3_rg_err": t3_rg_err,
        "T5_err": t5_err,
        "trace_events": len(trace_lines),
        "pyc_count": len(pycs),
        "leak_hits": len(leaks),
    }


def mutate_json(path: Path, fn):
    d = json.loads(path.read_text(encoding="utf-8"))
    fn(d)
    path.write_text(json.dumps(d, indent=2), encoding="utf-8")


def mutate_csv(path: Path, row_idx: int, col: str, val: str):
    with open(path, newline="") as f:
        rd = csv.DictReader(f)
        fns = rd.fieldnames
        rows = list(rd)
    rows[row_idx][col] = val
    with open(path, "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=fns)
        wr.writeheader()
        wr.writerows(rows)


def run_tamper_suite() -> int:
    """30 adversarial tamper tests; each must be REJECTED by verify_core or verify_manifest."""
    tests = []

    def add(name, kind, mut):
        tests.append((name, kind, mut))

    # 1-10: Theorem 1 & 2 math/logic tampers
    add("T01_pzw_residual", "core", lambda d: mutate_json(d / "data/theorems.json", lambda j: j["theorem_1_interlacing_and_collapse"].update({"pzw_charpoly_residual": "1e-5"})))
    add("T02_eq4_residual", "core", lambda d: mutate_json(d / "data/theorems.json", lambda j: j["theorem_1_interlacing_and_collapse"].update({"eq4_B0_asymptote_residual": "1"})))
    add("T03_photonic_weight_res", "core", lambda d: mutate_json(d / "data/theorems.json", lambda j: j["theorem_1_interlacing_and_collapse"].update({"photonic_weight_residual": "x"})))
    add("T04_secular_3mode_res", "core", lambda d: mutate_json(d / "data/theorems.json", lambda j: j["theorem_1_interlacing_and_collapse"].update({"secular_3mode_residual": "1"})))
    add("T05_interlacing_violation", "core", lambda d: mutate_json(d / "data/theorems.json", lambda j: j["theorem_1_interlacing_and_collapse"]["interlacing_n705_fp050"][4].update({"coh_MP_THz": "1.10"})))
    add("T06_bright_dark_flag", "core", lambda d: mutate_json(d / "data/theorems.json", lambda j: j["theorem_1_interlacing_and_collapse"].update({"bright_dark_decoupling_verified": False})))
    add("T07_thermal_shift_large", "core", lambda d: mutate_json(d / "data/theorems.json", lambda j: j["theorem_1_interlacing_and_collapse"]["thermal_coth_minus_1_3K"].update({"hi": "0.1"})))
    add("T08_Rc_invariance_break", "core", lambda d: mutate_json(d / "data/theorems.json", lambda j: j["theorem_2_multipole_exclusion"].update({"R_c_invariance_max_rel_err": "1e-4"})))
    add("T09_quad_ratio_tamper", "core", lambda d: mutate_json(d / "data/theorems.json", lambda j: j["theorem_2_multipole_exclusion"]["exact_laguerre_ratio_N29_gap6p03"].update({"mid": "0.5"})))
    add("T10_quad_LP_shift_tamper", "core", lambda d: mutate_json(d / "data/theorems.json", lambda j: j["theorem_2_multipole_exclusion"]["quad_3mode_generous_eta005"].update({"LP_shift_THz": "0.25"})))

    # 11-16: Theorem 3 & 5 tampers
    add("T11_ideal_gate_limit", "core", lambda d: mutate_json(d / "data/theorems.json", lambda j: j["theorem_3_resistive_gate_electrodynamics"].update({"ideal_gate_limit_residual": "q"})))
    add("T12_q_rc_residual", "core", lambda d: mutate_json(d / "data/theorems.json", lambda j: j["theorem_3_resistive_gate_electrodynamics"].update({"q_rc_formula_residual": "1"})))
    add("T13_screening_order_csv", "core", lambda d: mutate_csv(d / "data/plasmon_dispersion.csv", 0, "f_dg_THz", "99.9"))
    add("T14_onset_density_tamper", "core", lambda d: mutate_json(d / "data/theorems.json", lambda j: j["theorem_5_resolvability_and_matrix"].update({"continuous_onset_0p01_baseline_1e12_cm2": 4.32})))
    add("T15_model_leader_tamper", "core", lambda d: mutate_json(d / "data/model_matrix.json", lambda j: j["models"][0].update({"verdict": "LEADING_CANDIDATE"})))
    add("T16_atlas_peak_tamper", "core", lambda d: mutate_csv(d / "data/resolvability_atlas.csv", 0, "n_peaks_imp", "2"))

    # 17-20: Dynamic audit tampers
    add("T17_audit_flip_flag", "core", lambda d: mutate_json(d / "data/audit_report.json", lambda j: j["checked_by_calculation"][0].update({"flagged": False})))
    add("T18_audit_rel_diff_tamper", "core", lambda d: mutate_json(d / "data/audit_report.json", lambda j: j["checked_by_calculation"][1].update({"rel_diff": 0.99})))
    add("T19_audit_flagged_count", "core", lambda d: mutate_json(d / "data/audit_report.json", lambda j: j.update({"flagged_count": 0})))
    add("T20_audit_hardcoded_bool", "core", lambda d: mutate_json(d / "data/audit_report.json", lambda j: j.update({"verified": True})))

    # 21-24: C++17 flake & spectra tampers
    add("T21_hall_skew_err", "core", lambda d: mutate_json(d / "data/sim_summary.json", lambda j: j.update({"max_hall_skew_err": 1e-3})))
    add("T22_rect_k10_err", "core", lambda d: mutate_json(d / "data/sim_summary.json", lambda j: j.update({"rect_k10_rel_err": 0.25})))
    add("T23_crosscheck_T1_drift", "core", lambda d: mutate_json(d / "data/sim_summary.json", lambda j: j["crosscheck"].update({"nu_x_705": 99.0})))
    add("T24_crossover_J0_singlet", "core", lambda d: mutate_csv(d / "data/two_cavity_crossover.csv", 0, "n_lp_peaks", "1"))

    # 25-28: Hygiene, trace, manifest SHA-256, withdrawn AUD-11 & hand-score tampers
    add("T25_leak_string_inserted", "core", lambda d: (d / "README.md").write_text((d / "README.md").read_text() + "\n/pscr" + "atch/sd/fake\n"))
    add("T26_manifest_sha256_tamper", "manifest", lambda d: (d / "proof.md").write_text((d / "proof.md").read_text() + "\n# tamper\n"))
    add("T27_aud11_reinserted", "core", lambda d: mutate_json(d / "data/audit_report.json", lambda j: j["checked_by_calculation"].append({"id": "AUD-11", "kind": "checked_by_calculation", "printed_value": 2.0, "computed_value": 3.0, "rel_diff": 0.5, "rel_tol": 0.01, "flagged": True})))
    add("T28_hand_score_reinserted", "core", lambda d: mutate_json(d / "data/model_matrix.json", lambda j: j["models"][1].update({"scores": {"C1": "PASS"}})))
    add("T29_sub_fcyc_flag_tamper", "core", lambda d: mutate_csv(d / "data/coherent_sub_fcyc_test.csv", 0, "coh_Omega1_THz", "9.99"))
    add("T30_m5_rec_fp_tamper", "core", lambda d: mutate_csv(d / "data/m5_resistive_reconciliation.csv", 18, "fp_705_THz", "0.500000"))

    rejected = 0
    for name, kind, mut in tests:
        with tempfile.TemporaryDirectory() as td:
            copy = Path(td) / "repo"
            shutil.copytree(REPO, copy, ignore=shutil.ignore_patterns(".git"))
            mut(copy)
            failed = False
            try:
                if kind == "core":
                    verify_core(copy)
                else:
                    verify_manifest(copy)
            except Exception:
                failed = True
            if not failed:
                raise RuntimeError(f"TAMPER TEST NOT REJECTED: {name}")
            rejected += 1
    assert rejected == 30
    return rejected


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-tamper", action="store_true")
    args = ap.parse_args()

    n_mf = verify_manifest(REPO)
    stats = verify_core(REPO)
    print(f"MANIFEST_VERIFIED={n_mf}")
    print(
        f"CROSSCHECK T1={stats['T1_err']:.2e} T2={stats['T2_err']:.2e} "
        f"T3={stats['T3_err']:.2e} T3_rg={stats['T3_rg_err']:.2e} T5={stats['T5_err']:.2e}"
    )
    print(f"TRACE_EVENTS={stats['trace_events']} PYC_COUNT={stats['pyc_count']} LEAK_HITS={stats['leak_hits']}")
    if args.run_tamper:
        rej = run_tamper_suite()
        print(f"TAMPER_TESTS_REJECTED={rej}/30")
    print("VERIFY_PASS=True")


if __name__ == "__main__":
    main()
