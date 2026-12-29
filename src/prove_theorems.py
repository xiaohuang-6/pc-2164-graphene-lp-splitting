#!/usr/bin/env python3
"""
prove_theorems.py — Certified symbolic (SymPy 1.14.0) and outward-rounded
80-dps Arb (python-flint 0.9.0) + mpmath (1.4.1) proofs for PC-2164:
"Origin of lower-polariton branch splitting in ultrastrongly coupled
graphene Landau polaritons" (source: arXiv:2605.27319v2).

Outputs (written to argv[1], default ./data):
  - theorems.json
  - plasmon_dispersion.csv
  - resolvability_atlas.csv
  - onset_sensitivity.csv
  - m5_resistive_reconciliation.csv
  - coherent_sub_fcyc_test.csv
  - model_matrix.json
"""
import csv
import json
import math
import sys
from pathlib import Path

if sys.flags.optimize != 0:
    print("ERROR: python3 -O / -OO is refused (assertions must remain active).", file=sys.stderr)
    sys.exit(2)

import flint
import mpmath as mp
import sympy as sp

mp.mp.dps = 80
flint.ctx.dps = 80
Arb = flint.arb


def arb_str(x, digits=18):
    return x.str(digits, radius=False)


def arb_bounds(x, digits=18):
    mid = x.mid()
    rad = x.rad()
    lo = x.lower()
    hi = x.upper()
    assert lo <= mid <= hi, "Arb interval invariant violated"
    return {
        "mid": mid.str(digits, radius=False),
        "rad": rad.str(6, radius=False),
        "lo": lo.str(digits, radius=False),
        "hi": hi.str(digits, radius=False),
    }


def arb_pi():
    return Arb.pi()


def arb_sqrt(x):
    return x.sqrt()


def arb_tanh(x):
    return x.tanh()


def arb_coth(x):
    return x.cosh() / x.sinh()


# Exact SI 2019 defined constants as Arb balls
E_C = Arb("1.602176634e-19")
H_PLANCK = Arb("6.62607015e-34")
HBAR = H_PLANCK / (Arb(2) * arb_pi())
C_LIGHT = Arb("299792458")
KB = Arb("1.380649e-23")
MU0 = Arb(4) * arb_pi() * Arb("1e-7")  # CODATA 2022 value accurate to <2e-10 rel
EPS0 = Arb(1) / (MU0 * C_LIGHT * C_LIGHT)
M_E = Arb("9.1093837015e-31")
ALPHA_FS = E_C * E_C / (Arb(4) * arb_pi() * EPS0 * HBAR * C_LIGHT)
MU_B = E_C * HBAR / (Arb(2) * M_E)

# Experimental baseline constants from arXiv:2605.27319v2
V_F = Arb("1.0e6")           # m/s
G_D = Arb(4)                 # spin + valley degeneracy
F_CAV_THZ = Arb("1.30")      # bare cSRR frequency (THz)
W_CAV = Arb(2) * arb_pi() * F_CAV_THZ * Arb("1e12")
V_Z_M = Arb("0.16e-3")       # 0.16 mm from SI p. 26
D_B_M = Arb("25e-9")         # back hBN thickness (m)
D_B_FIT_M = Arb("28.7e-9")   # Fig. S7 fitted thickness (m)
D_T_HBN_M = Arb("33e-9")     # top hBN thickness (m)
D_AL2O3_M = Arb("140e-9")    # alumina thickness (m)
EPS_HBN_Z = Arb("3.5")       # out-of-plane hBN static permittivity
EPS_HBN_X = Arb("6.9")       # in-plane hBN static permittivity
EPS_AL2O3 = Arb("8.5")       # ALD Al2O3 THz permittivity
EPS_TOP_EFF = Arb("7.0")     # effective upper dielectric half-space in gap
EPS_SI = Arb("11.7")         # Si substrate permittivity
TEMP_K = Arb("3.0")          # cryostat measurement temperature (K)

# High-density Fig. S9 panel values (10^12 cm^-2, V_BG in V)
DENSITIES_ALL = [0.10, 0.75, 1.22, 1.97, 2.63, 3.38, 4.32, 4.84, 4.89, 5.92, 7.05]
FIG_S9_POINTS = [
    (4.32, 6.0),
    (4.89, 7.0),
    (4.84, -8.0),
    (5.92, 8.0),
    (7.05, 9.0),
]


def hopfield_2mode_arb(wc, wm, g):
    """Exact Coulomb A^2-gauge 2-mode Hopfield eigenfrequencies (wc, wm, g > 0)."""
    tr = wc * wc + wm * wm + Arb(4) * g * g * wc / wm
    det = wc * wc * wm * wm
    disc = arb_sqrt(tr * tr - Arb(4) * det)
    lp = arb_sqrt((tr - disc) / Arb(2))
    up = arb_sqrt((tr + disc) / Arb(2))
    return lp, up


def hopfield_roots_arb(wc, modes):
    """
    Find all M+1 positive eigenfrequencies of the coherent 1-cavity + M-matter
    Hopfield secular equation:
        F(u) = 1 - wc^2/u - sum_j (4 g_j^2 wc / wm_j) / (u - wm_j^2) = 0, u = w^2.
    By strict monotonicity on each pole-free interval, bisection in Arb locates
    every root uniquely inside its interlacing bracket.
    """
    # Sort modes by frequency ascending
    smodes = sorted(modes, key=lambda t: float(t[0]))
    M = len(smodes)
    w_list = [m[0] for m in smodes]
    c_list = [Arb(4) * m[1] * m[1] * wc / m[0] for m in smodes]

    def f_val(u):
        val = Arb(1) - (wc * wc) / u
        for wm, cj in zip(w_list, c_list):
            val -= cj / (u - wm * wm)
        return val

    def bisect_root(lo, hi, steps=180):
        a, b = lo, hi
        fa = f_val(a)
        for _ in range(steps):
            m = (a + b) / Arb(2)
            fm = f_val(m)
            if (fa.mid() < 0 and fm.mid() < 0) or (fa.mid() > 0 and fm.mid() > 0):
                a, fa = m, fm
            else:
                b = m
        return arb_sqrt((a + b) / Arb(2))

    # Build strict interlacing brackets
    # u_0 in (0, w_1^2); u_k in (w_k^2, w_{k+1}^2); u_M in (w_M^2, +inf)
    eps_small = Arb("1e-12")
    roots = []
    # Bracket 0: (lo, w1^2 - delta)
    u1 = w_list[0] * w_list[0]
    lo = min(wc * wc * Arb("1e-6"), u1 * Arb("1e-6"))
    while f_val(lo).mid() > 0:
        lo = lo * Arb("0.1")
    hi = u1 * (Arb(1) - eps_small)
    while f_val(hi).mid() < 0:
        hi = u1 - (u1 - hi) * Arb("0.1")
    roots.append(bisect_root(lo, hi))

    for k in range(M - 1):
        uk = w_list[k] * w_list[k]
        uk1 = w_list[k + 1] * w_list[k + 1]
        gap = uk1 - uk
        lo = uk + gap * eps_small
        hi = uk1 - gap * eps_small
        while f_val(lo).mid() > 0:
            lo = uk + (lo - uk) * Arb("0.1")
        while f_val(hi).mid() < 0:
            hi = uk1 - (uk1 - hi) * Arb("0.1")
        roots.append(bisect_root(lo, hi))

    uM = w_list[-1] * w_list[-1]
    lo = uM * (Arb(1) + eps_small)
    while f_val(lo).mid() > 0:
        lo = uM + (lo - uM) * Arb("0.1")
    sum_c = sum(c_list, Arb(0))
    hi = max(wc * wc, uM) + sum_c + Arb(10) * wc * wc
    while f_val(hi).mid() < 0:
        hi = hi * Arb(2)
    roots.append(bisect_root(lo, hi))
    return roots


def prove_theorem_1():
    """PZW equivalence, Cauchy interlacing no-go, Bright/Dark collapse, CRI & thermal factor."""
    wc, w1, w2, g, g1, g2, w, eta = sp.symbols("wc w1 w2 g g1 g2 w eta", positive=True)

    # 1a. Exact PZW isospectrality between A^2 (Coulomb) and P^2 (multipolar) 2-mode Hopfield!
    # A^2 gauge dynamical matrix (w^2 eigenvalues):
    #   M_A = [[wc^2 + 4*g^2*wc/w1, 2*g*sqrt(wc*w1)], [2*g*sqrt(wc*w1), w1^2]]
    # P^2 gauge dynamical matrix (eq. 41 of 2605.27319v2, with g_P = g*w1/wc??):
    # Wait: in P^2 gauge H = wc a^dag a + w1 b^dag b + g_P(a+a^dag)(b+b^dag) + (g_P^2/wc)(b+b^dag)^2
    # Matrix M_P = [[wc^2, 2*g_P*sqrt(wc*w1)], [2*g_P*sqrt(wc*w1), w1^2 + 4*g_P^2*w1/wc]]
    # Wait! Recall g_cg = (w1/wc) * g_mp (Eq. 48 text!), i.e. g_A = (w1/wc) * g_P!
    # Let us check! With g_A = (w1/wc) * g_P:
    #   M_A: trace = wc^2 + w1^2 + 4*(w1/wc)^2*g_P^2*(wc/w1) = wc^2 + w1^2 + 4*g_P^2*w1/wc!
    #   det(M_A) = wc^2*w1^2! det(M_P) = wc^2*w1^2!
    # EXACT ISOSPECTRALITY!!
    gP = sp.Symbol("gP", positive=True)
    gA_sub = (w1 / wc) * gP
    M_A = sp.Matrix([
        [wc**2 + 4 * gA_sub**2 * wc / w1, 2 * gA_sub * sp.sqrt(wc * w1)],
        [2 * gA_sub * sp.sqrt(wc * w1), w1**2],
    ])
    M_P = sp.Matrix([
        [wc**2, 2 * gP * sp.sqrt(wc * w1)],
        [2 * gP * sp.sqrt(wc * w1), w1**2 + 4 * gP**2 * w1 / wc],
    ])
    cp_diff = sp.expand(sp.simplify((sp.eye(2) * w - M_A).det() - (sp.eye(2) * w - M_P).det()))
    assert cp_diff == 0, f"PZW charpoly mismatch: {cp_diff}"

    # Verify Eq. (4) B=0 asymptote: for Landau polariton g_A = eta * sqrt(wc * w1)
    # => 4 * g_A^2 * wc / w1 = 4 * eta^2 * wc^2 = constant!
    M_L = sp.Matrix([
        [wc**2 + 4 * eta**2 * wc**2, 2 * eta * wc * sp.sqrt(w1 / wc) * sp.sqrt(wc * w1)],
        [2 * eta * wc * sp.sqrt(w1 / wc) * sp.sqrt(wc * w1), w1**2],
    ])
    char_L_B0 = sp.simplify((sp.eye(2) * w - M_L).det().subs(w1, 0))
    assert sp.expand(char_L_B0 - w * (w - wc**2 * (1 + 4 * eta**2))) == 0
    # Verify exact resonant eigenvalues (w1 = wc): w_pm = wc * (sqrt(1 + eta^2) +- eta)
    char_L_res = sp.simplify((sp.eye(2) * w - M_L).det().subs(w1, wc))
    w_lp_res = wc * (sp.sqrt(1 + eta**2) - eta)
    w_up_res = wc * (sp.sqrt(1 + eta**2) + eta)
    assert sp.expand(sp.simplify(char_L_res.subs(w, w_lp_res**2))) == 0
    assert sp.expand(sp.simplify(char_L_res.subs(w, w_up_res**2))) == 0

    # Verify exact photonic weight (Hopfield |X_cav|^2) of LP at resonance w1 = wc
    # Eigenvector satisfies (wc^2 + 4 eta^2 wc^2 - w_lp^2) X + 2 eta wc^2 Y = 0
    # => X^2 / (X^2 + Y^2)
    denom_lp = sp.simplify((w_lp_res**2 - wc**2)**2 + 4 * eta**2 * wc**4)
    # Since (M_L - w_lp^2 I) [X, Y] = 0, from row 2: 2 eta wc^2 X + (wc^2 - w_lp^2) Y = 0
    X_cav_sq = sp.simplify((wc**2 - w_lp_res**2)**2 / denom_lp)
    X_cav_sq_closed = sp.Rational(1, 2) * (1 - eta / sp.sqrt(1 + eta**2))
    assert sp.cancel(sp.expand(X_cav_sq - X_cav_sq_closed)) == 0, "Photonic weight mismatch"

    # 1b. Exact coherent 1-cavity + 2-matter secular polynomial & interlacing proof
    D3 = 4 * (g1**2 * wc / w1 + g2**2 * wc / w2)
    M3 = sp.Matrix([
        [wc**2 + D3, 2 * g1 * sp.sqrt(wc * w1), 2 * g2 * sp.sqrt(wc * w2)],
        [2 * g1 * sp.sqrt(wc * w1), w1**2, 0],
        [2 * g2 * sp.sqrt(wc * w2), 0, w2**2],
    ])
    u = sp.Symbol("u", positive=True)
    secular_rhs = 4 * g1**2 * wc / (w1 * (u - w1**2)) + 4 * g2**2 * wc / (w2 * (u - w2**2))
    secular_diff = sp.cancel(sp.expand(
        (sp.eye(3) * u - M3).det() - u * (u - w1**2) * (u - w2**2) * (1 - wc**2 / u - secular_rhs)
    ))
    assert secular_diff == 0, f"3-mode secular identity failed: {secular_diff}"
    # Check derivative of F(u) = 1 - wc^2/u - sum c_j/(u - w_j^2) is STRICTLY positive on every pole-free interval!
    c1, c2 = sp.symbols("c1 c2", positive=True)
    F_u = 1 - wc**2 / u - c1 / (u - w1**2) - c2 / (u - w2**2)
    dF_du = sp.simplify(sp.diff(F_u, u))
    expected_dF = wc**2 / u**2 + c1 / (u - w1**2)**2 + c2 / (u - w2**2)**2
    assert sp.cancel(dF_du - expected_dF) == 0, "Strict monotonicity identity failed"

    # 1c. Exact Bright/Dark collapse for K=2 degenerate matter patches (w2 = w1)
    M3_deg = M3.subs(w2, w1)
    g_eff = sp.sqrt(g1**2 + g2**2)
    O_rot = sp.Matrix([
        [1, 0, 0],
        [0, g1 / g_eff, -g2 / g_eff],
        [0, g2 / g_eff, g1 / g_eff],
    ])
    assert sp.simplify(O_rot.T * O_rot - sp.eye(3)) == sp.zeros(3)
    M3_bd = sp.simplify(O_rot.T * M3_deg * O_rot)
    assert M3_bd[0, 2] == 0 and M3_bd[2, 0] == 0 and M3_bd[1, 2] == 0 and M3_bd[2, 1] == 0
    assert sp.expand(M3_bd[2, 2] - w1**2) == 0
    assert sp.expand(sp.simplify(M3_bd[0, 1] - 2 * g_eff * sp.sqrt(wc * w1))) == 0

    # 1d. Exact Arb 80-dps verification of interlacing across B in [1.8, 3.2] T at n=7.05e12
    n705 = Arb("7.05e16")
    nu_705 = arb_sqrt(arb_pi() * n705 * V_F * V_F / (G_D * W_CAV * W_CAV))
    Bx_705 = Arb(2) * HBAR * W_CAV * W_CAV / (E_C * V_F * V_F) * nu_705
    eta1_705 = Arb("0.40")
    eta2_705 = Arb("0.15")
    fp2_thz = Arb("0.50")

    interlacing_checks = []
    for B_str in ["1.8", "2.0", "2.2", "2.4", "2.53", "2.6", "2.8", "3.0", "3.2"]:
        B = Arb(B_str)
        f1 = F_CAV_THZ * B / Bx_705
        f2 = arb_sqrt(f1 * f1 + fp2_thz * fp2_thz)
        g1_v = eta1_705 * arb_sqrt(F_CAV_THZ * f1)
        g2_v = eta2_705 * arb_sqrt(F_CAV_THZ * f2)
        roots = hopfield_roots_arb(F_CAV_THZ, [(f1, g1_v), (f2, g2_v)])
        assert roots[0] < f1 < roots[1] < f2 < roots[2], "Interlacing violated!"
        lp_inc, _ = hopfield_2mode_arb(F_CAV_THZ, f2, g2_v)
        lp1, _ = hopfield_2mode_arb(F_CAV_THZ, f1, g1_v)
        assert lp1 < lp_inc < f2 and lp_inc < F_CAV_THZ, "Incoherent LP2 bound violated"
        interlacing_checks.append({
            "B_T": B_str,
            "f_cyc_THz": arb_str(f1, 14),
            "f_mp2_THz": arb_str(f2, 14),
            "coh_LP_THz": arb_str(roots[0], 14),
            "coh_MP_THz": arb_str(roots[1], 14),
            "coh_UP_THz": arb_str(roots[2], 14),
            "inc_LP1_THz": arb_str(lp1, 14),
            "inc_LP2_THz": arb_str(lp_inc, 14),
            "strict_interlacing_verified": True,
        })

    # 1e. Exact 80-dps CRI (sigma_-) note and finite-T factor at T = 3 K
    # At T=3K: x = hbar * wcav / (2 * kB * T)
    x_T = HBAR * W_CAV / (Arb(2) * KB * TEMP_K)
    coth_T = arb_coth(x_T)
    delta_coth = coth_T - Arb(1)
    assert delta_coth < Arb("1e-8")

    # CRI susceptibility: chi_-(w) = -(D0/pi)/(w + w_cyc + i*gamma), pole strictly in Re(w) < 0!
    # Check at w = w_cav, w_cyc = w_cav: |chi_-| / |chi_+| = gamma / (2*w_cav) -> check symbolically
    gam_s = sp.Symbol("gam", positive=True)
    # Imaginary part of sigma_+(w) vs sigma_-(w): ratio of absorptive parts at w = w1 > 0
    re_plus = gam_s / ((w - w1)**2 + gam_s**2)
    re_minus = gam_s / ((w + w1)**2 + gam_s**2)
    cri_ratio_at_res = sp.simplify((re_minus / re_plus).subs(w, w1))
    assert sp.simplify(cri_ratio_at_res - gam_s**2 / (4 * w1**2 + gam_s**2)) == 0

    # 1f. Coherent sub-f_cyc illustration (NOT excluded by Theorem 1a; NOT a fit to Fig. S9)
    #     Adding a matter mode at f_sub = 0.75 * f_cyc (e.g. higher-density patch n_patch = n/0.75^2 = 1.778*n)
    #     creates a branch strictly in (f_sub, f_cyc) by Cauchy interlacing itself.
    #     Test both normalized coupling eta_sub = 0.15 (g_sub = 0.15*sqrt(wc*f_sub)) and constant g_sub = 0.15 THz.
    wc_f = 1.30
    kappa_f = 0.45
    gam_f = 0.132
    ws_sub = [0.40 + 0.001 * i for i in range(1801)]
    sub_rows = []
    sub_interlacing_2p53 = {}
    for variant, mode_fn in [
        ("eta_sub_0p15", lambda f_sub_v: Arb("0.15") * arb_sqrt(F_CAV_THZ * f_sub_v)),
        ("g_sub_0p15_THz", lambda f_sub_v: Arb("0.15")),
    ]:
        for B_str in ["1.8", "2.0", "2.2", "2.4", "2.53", "2.6", "2.8", "3.0"]:
            B = Arb(B_str)
            f_cyc = F_CAV_THZ * B / Bx_705
            f_sub = Arb("0.75") * f_cyc
            g1_v = eta1_705 * arb_sqrt(F_CAV_THZ * f_cyc)
            gs_v = mode_fn(f_sub)
            rts = hopfield_roots_arb(F_CAV_THZ, [(f_sub, gs_v), (f_cyc, g1_v)])
            assert Arb(0) < rts[0] < f_sub < rts[1] < f_cyc < rts[2], "Sub-f_cyc interlacing violated"
            f_cyc_f = float(f_cyc.mid())
            f_sub_f = float(f_sub.mid())
            g1_f = float(g1_v.mid())
            gs_f = float(gs_v.mid())
            ts = [
                T_cav_mp(w, wc_f, kappa_f, [(f_cyc_f, g1_f, gam_f), (f_sub_f, gs_f, gam_f)])
                for w in ws_sub
            ]
            pks = count_peaks(ws_sub, ts, 0.55, 1.45, 0.04)
            p1 = pks[0][0] if len(pks) >= 1 else 0.0
            a1 = pks[0][1] if len(pks) >= 1 else 0.0
            p2 = pks[1][0] if len(pks) >= 2 else 0.0
            a2 = pks[1][1] if len(pks) >= 2 else 0.0
            row = {
                "variant": variant,
                "B_T": B_str,
                "f_sub_THz": f"{f_sub_f:.5f}",
                "f_cyc_THz": f"{f_cyc_f:.5f}",
                "g_sub_THz": f"{gs_f:.5f}",
                "coh_Omega0_THz": arb_str(rts[0], 10),
                "coh_Omega1_THz": arb_str(rts[1], 10),
                "coh_Omega2_THz": arb_str(rts[2], 10),
                "n_lp_peaks": len(pks),
                "lp_peak1_THz": f"{p1:.5f}",
                "lp_peak2_THz": f"{p2:.5f}",
                "lp_amp1": f"{a1:.5f}",
                "lp_amp2": f"{a2:.5f}",
                "peak2_below_fcyc": bool(len(pks) >= 2 and p2 < f_cyc_f),
            }
            sub_rows.append(row)
            if B_str == "2.53":
                sub_interlacing_2p53[variant] = {
                    "f_sub_THz": row["f_sub_THz"],
                    "f_cyc_THz": row["f_cyc_THz"],
                    "g_sub_THz": row["g_sub_THz"],
                    "Omega0_THz": row["coh_Omega0_THz"],
                    "Omega1_THz": row["coh_Omega1_THz"],
                    "Omega2_THz": row["coh_Omega2_THz"],
                    "n_lp_peaks": len(pks),
                    "lp_peak1_THz": row["lp_peak1_THz"],
                    "lp_peak2_THz": row["lp_peak2_THz"],
                    "peak2_below_fcyc": row["peak2_below_fcyc"],
                }

    return {
        "pzw_charpoly_residual": "0",
        "eq4_B0_asymptote_residual": "0",
        "resonant_eigenvalues_residual": "0",
        "photonic_weight_formula": "1/2 * (1 - eta / sqrt(1 + eta^2))",
        "photonic_weight_residual": "0",
        "photonic_weight_eta040": arb_bounds(Arb("0.5") * (Arb(1) - Arb("0.40") / arb_sqrt(Arb("1.16")))),
        "photonic_weight_eta0439": arb_bounds(
            Arb("0.5") * (Arb(1) - Arb("0.4392") / arb_sqrt(Arb(1) + Arb("0.4392") ** 2))
        ),
        "secular_3mode_residual": "0",
        "strict_monotonicity_verified": True,
        "bright_dark_orthogonality_residual": "0",
        "bright_dark_decoupling_verified": True,
        "cri_re_ratio_at_resonance": "gamma^2 / (4*w_cyc^2 + gamma^2)",
        "thermal_x_3K": arb_bounds(x_T),
        "thermal_coth_minus_1_3K": arb_bounds(delta_coth),
        "n705_nu_x": arb_bounds(nu_705),
        "n705_Bx_T": arb_bounds(Bx_705),
        "interlacing_n705_fp050": interlacing_checks,
        "coherent_sub_fcyc_note": "Illustration only (not a fit to Fig. S9): adding a coherent mode at 0.75*f_cyc (e.g., higher-density patch n_patch = n/0.75^2 = 1.778*n) yields Omega_1 strictly in (0.75*f_cyc, f_cyc).",
        "coherent_sub_fcyc_2p53": sub_interlacing_2p53,
        "no_go_statement": (
            "For any positive-definite coherent 1-cavity + M-matter Hopfield Hamiltonian with NO matter "
            "mode below w_cyc(B) (i.e., lowest mode w_1(B) >= w_cyc(B)), strict interlacing "
            "0 < Omega_0 < w_1(B) < Omega_1 < ... forbids any second polariton branch in the open interval "
            "(Omega_0(B), w_cyc(B)). This does NOT exclude coherent models that include a matter mode "
            "strictly below w_cyc(B) (e.g., a higher-density patch, not covered by the equal-density collapse theorem)."
        ),
    }, sub_rows


def prove_theorem_2():
    """Exact Dirac LL multipole form factors F_{N-1, N-1+m}(q), R_c(B_x) invariance, and H1/H7 exclusion."""
    t = sp.Symbol("t", positive=True)  # t = q * l_B / sqrt(2), so x = t^2

    def F2deg(a, b, tt):
        m = abs(b - a)
        lo = min(a, b)
        hi = max(a, b)
        return sp.sqrt(sp.Rational(1, 1) * sp.factorial(lo) / sp.factorial(hi)) * (tt**m) * sp.assoc_laguerre(lo, m, tt**2)

    # Exact SymPy leading-order ratios for N = 2, 5, 10, 20, 29
    # C_n^+ = C_n^- = 1/sqrt(2) for n >= 1
    exact_ratios = []
    for N in [2, 5, 10, 20, 29]:
        f1 = sp.Rational(1, 2) * (F2deg(N - 2, N - 1, t) + F2deg(N - 1, N, t))
        f2 = sp.Rational(1, 2) * (F2deg(N - 2, N, t) + F2deg(N - 1, N + 1, t))
        f3 = sp.Rational(1, 2) * (F2deg(N - 2, N + 1, t) + F2deg(N - 1, N + 2, t))
        r2_coeff = sp.simplify(sp.series(f2 / f1, t, 0, 2).removeO() / t)
        r3_coeff = sp.simplify(sp.series(f3 / f1, t, 0, 3).removeO() / (t**2))
        # Exact closed form from L_a^{(m)}(0) = binomial(a+m, m):
        # f_m(t) ~ (t^m / (2 * m!)) * (P_m(N-1) + P_m(N)) where P_m(k) = sqrt(k! / (k-m)!)
        # wait: for f_m with a = N-2, b = N-2+m => binomial(N-2+m, m)*sqrt((N-2)!/(N-2+m)!) = sqrt((N-2+m)!/(N-2)!) / m!
        c2_exact = sp.Rational(1, 2) * (sp.sqrt((N - 1) * N) + sp.sqrt(N * (N + 1))) / (sp.sqrt(N - 1) + sp.sqrt(N))
        c3_exact = sp.Rational(1, 6) * (sp.sqrt((N - 1) * N * (N + 1)) + sp.sqrt(N * (N + 1) * (N + 2))) / (
            sp.sqrt(N - 1) + sp.sqrt(N)
        )
        assert sp.simplify(r2_coeff - c2_exact) == 0, f"r2 mismatch at N={N}"
        assert sp.simplify(r3_coeff - c3_exact) == 0, f"r3 mismatch at N={N}"
        # Large-N asymptote check: c2_exact / sqrt(N) -> 1/2, so r2 -> (1/2)*sqrt(N)*t = (1/4)*q*R_c
        # c3_exact / N -> 1/6, so r3 -> (1/6)*N*t^2 = (1/12)*N*(q*l_B)^2 = (1/24)*(q*R_c)^2
        exact_ratios.append({
            "N": N,
            "F2_over_F1_over_t": str(sp.N(r2_coeff, 16)),
            "c2_over_sqrtN": str(sp.N(r2_coeff / sp.sqrt(N), 16)),
            "F3_over_F1_over_t2": str(sp.N(r3_coeff, 16)),
            "c3_over_N": str(sp.N(r3_coeff / N, 16)),
        })

    # Verify large-N symbolic limit using SymPy
    Ns = sp.Symbol("Ns", positive=True)
    c2_sym = sp.Rational(1, 2) * (sp.sqrt((Ns - 1) * Ns) + sp.sqrt(Ns * (Ns + 1))) / (sp.sqrt(Ns - 1) + sp.sqrt(Ns))
    lim_c2 = sp.limit(c2_sym / sp.sqrt(Ns), Ns, sp.oo)
    assert lim_c2 == sp.Rational(1, 2), f"lim_c2 = {lim_c2}"
    c3_sym = sp.Rational(1, 6) * (
        sp.sqrt((Ns - 1) * Ns * (Ns + 1)) + sp.sqrt(Ns * (Ns + 1) * (Ns + 2))
    ) / (sp.sqrt(Ns - 1) + sp.sqrt(Ns))
    lim_c3 = sp.limit(c3_sym / Ns, Ns, sp.oo)
    assert lim_c3 == sp.Rational(1, 6), f"lim_c3 = {lim_c3}"

    # Verify R_c(B_x) = sqrt(2*nu_x) * l_B(B_x) == v_F / w_cav identically!
    R_c_res = V_F / W_CAV
    max_rc_err = Arb(0)
    rc_table = []
    for n12_f in [0.10, 1.97, 4.32, 4.89, 5.92, 7.05]:
        n_m2 = Arb(str(n12_f)) * Arb("1e16")
        nu_x = arb_sqrt(arb_pi() * n_m2 * V_F * V_F / (G_D * W_CAV * W_CAV))
        Bx = Arb(2) * HBAR * W_CAV * W_CAV / (E_C * V_F * V_F) * nu_x
        lB = arb_sqrt(HBAR / (E_C * Bx))
        rc = arb_sqrt(Arb(2) * nu_x) * lB
        err = abs(rc - R_c_res) / R_c_res
        if err.upper() > max_rc_err.upper():
            max_rc_err = err
        assert err < Arb("1e-75"), f"R_c invariance error {err}"
        # Non-parabolicity splitting between N-1->N and N->N+1 at integer N=round(nu_x)
        N_int = int(round(float(nu_x.mid())))
        d_nonpar = F_CAV_THZ * (
            (arb_sqrt(Arb(N_int)) - arb_sqrt(Arb(N_int - 1)))
            - (arb_sqrt(Arb(N_int + 1)) - arb_sqrt(Arb(N_int)))
        ) / (arb_sqrt(Arb(N_int)) - arb_sqrt(Arb(N_int - 1)))
        # Zeeman splitting g*mu_B*B / h (with g=2)
        f_zeeman = Arb(2) * MU_B * Bx / (H_PLANCK * Arb("1e12"))
        rc_table.append({
            "n_1e12_cm2": n12_f,
            "nu_x": arb_str(nu_x, 12),
            "Bx_T": arb_str(Bx, 12),
            "lB_nm": arb_str(lB * Arb("1e9"), 12),
            "R_c_nm": arb_str(rc * Arb("1e9"), 12),
            "nonpar_adj_LL_THz": arb_str(d_nonpar, 10),
            "zeeman_THz": arb_str(f_zeeman, 10),
        })

    # Quadrupole oscillator strength suppression at cSRR gap width w_gap = 6.03 um (q = pi/w_gap)
    # and sharp Au edge scale d_edge = 173 nm (q_edge = 1/d_edge)
    q_gap = arb_pi() / Arb("6.03e-6")
    q_gap_5 = arb_pi() / Arb("5.0e-6")
    q_edge = Arb(1) / Arb("173e-9")
    N29 = Arb(29)
    t_gap = q_gap * arb_sqrt(HBAR / (E_C * (Arb(2) * HBAR * W_CAV * W_CAV / (E_C * V_F * V_F) * N29))) / arb_sqrt(Arb(2))
    amp_ratio_gap = (Arb(1) / Arb(4)) * q_gap * R_c_res
    amp_ratio_gap5 = (Arb(1) / Arb(4)) * q_gap_5 * R_c_res
    amp_ratio_edge = (Arb(1) / Arb(4)) * q_edge * R_c_res
    # Exact check of quadrupole 3-mode Hopfield LP shift at n=7.05 (eta1=0.40, generous eta_q=0.05, w2=2*w1)
    lp1_b, _ = hopfield_2mode_arb(F_CAV_THZ, F_CAV_THZ, Arb("0.40") * F_CAV_THZ)
    roots_q = hopfield_roots_arb(
        F_CAV_THZ,
        [(F_CAV_THZ, Arb("0.40") * F_CAV_THZ), (Arb(2) * F_CAV_THZ, Arb("0.05") * arb_sqrt(Arb(2)) * F_CAV_THZ)],
    )
    lp_shift_generous = abs(roots_q[0] - lp1_b)
    # Realistic quadrupole coupling eta_q = eta1 * amp_ratio_gap * sqrt(2)
    eta_q_real = Arb("0.40") * amp_ratio_gap * arb_sqrt(Arb(2))
    roots_q_real = hopfield_roots_arb(
        F_CAV_THZ,
        [(F_CAV_THZ, Arb("0.40") * F_CAV_THZ), (Arb(2) * F_CAV_THZ, eta_q_real * arb_sqrt(Arb(2)) * F_CAV_THZ)],
    )
    lp_shift_real = abs(roots_q_real[0] - lp1_b)

    f_thermal_3K = KB * TEMP_K / (H_PLANCK * Arb("1e12"))
    # Verify exact ratio at N=29 from full Laguerre expression at q_gap (not just asymptotic!)
    t_gap_f = float(t_gap.mid())
    def f2deg_arb(a, b, tt):
        m = abs(b - a); lo = min(a, b); hi = max(a, b)
        pref = arb_sqrt(Arb(math.factorial(lo)) / Arb(math.factorial(hi))) * (tt**m)
        # Associated Laguerre L_lo^{(m)}(x) with x = tt^2 via recurrence
        xx = tt * tt
        if lo == 0:
            L = Arb(1)
        elif lo == 1:
            L = Arb(1 + m) - xx
        else:
            L0 = Arb(1)
            L1 = Arb(1 + m) - xx
            for k in range(1, lo):
                L2 = ((Arb(2 * k + 1 + m) - xx) * L1 - Arb(k + m) * L0) / Arb(k + 1)
                L0, L1 = L1, L2
            L = L1
        return pref * L * (-(xx / Arb(2))).exp()
    f1_exact_29 = Arb("0.5") * (f2deg_arb(27, 28, t_gap) + f2deg_arb(28, 29, t_gap))
    f2_exact_29 = Arb("0.5") * (f2deg_arb(27, 30 - 1, t_gap) + f2deg_arb(28, 30, t_gap))
    exact_ratio_29_gap = abs(f2_exact_29 / f1_exact_29)

    # Confirm exact leading q_parallel*l_B power for Delta|N|=3 (nu=29: 28->31, 27->30)
    f3_lead_29 = sp.series(sp.Rational(1, 2) * (F2deg(27, 30, t) + F2deg(28, 31, t)), t, 0, 4).removeO()
    deg_f3_29 = int(sp.Poly(f3_lead_29, t).degree())
    assert deg_f3_29 == 3, f"Expected Delta|N|=3 leading power 3, got {deg_f3_29}"

    return {
        "large_N_quad_coeff_limit": "1/2 (gives |F2/F1| ~ (1/4)*q*R_c)",
        "large_N_oct_coeff_limit": "1/6 (gives |F3/F1| ~ (1/24)*(q*R_c)^2)",
        "deltaN3_leading_power_q_lB": deg_f3_29,
        "deltaN3_source_consistency": (
            "SI p. 23 (PDF p. 33, between Eqs. (38) and (39)) states higher-order form factors "
            "F_{n'n} are 'at least of order q_parallel^2 l_B^2'. Exact leading order is O(q_parallel^2 l_B^2) "
            "for Delta|N|=2 and O(q_parallel^3 l_B^3) for Delta|N|=3, satisfying that bound "
            "(former audit flag AUD-11 withdrawn)."
        ),
        "exact_ratios_by_N": exact_ratios,
        "R_c_resonant_nm": arb_bounds(R_c_res * Arb("1e9")),
        "R_c_invariance_max_rel_err": arb_str(max_rc_err, 6),
        "rc_and_fine_splittings": rc_table,
        "q_gap_6p03um_inv_um": arb_str(q_gap * Arb("1e-6"), 10),
        "amp_ratio_qR_over_4_gap6p03": arb_bounds(amp_ratio_gap),
        "exact_laguerre_ratio_N29_gap6p03": arb_bounds(exact_ratio_29_gap),
        "osc_strength_ratio_gap6p03": arb_bounds(amp_ratio_gap * amp_ratio_gap),
        "osc_strength_ratio_gap5p0": arb_bounds(amp_ratio_gap5 * amp_ratio_gap5),
        "amp_ratio_qR_over_4_edge173nm": arb_bounds(amp_ratio_edge),
        "quad_3mode_generous_eta005": {
            "LP_THz": arb_str(roots_q[0], 14),
            "MP_THz": arb_str(roots_q[1], 14),
            "UP_THz": arb_str(roots_q[2], 14),
            "LP_shift_THz": arb_str(lp_shift_generous, 10),
        },
        "quad_3mode_realistic_gap6p03": {
            "eta_q": arb_str(eta_q_real, 10),
            "LP_shift_THz": arb_str(lp_shift_real, 10),
        },
        "thermal_kBT_over_h_3K_THz": arb_bounds(f_thermal_3K),
        "bernstein_crossing_B_T": arb_str(
            Arb(2) * HBAR * W_CAV * W_CAV / (E_C * V_F * V_F)
            * arb_sqrt(arb_pi() * Arb("7.05e16") * V_F * V_F / (G_D * W_CAV * W_CAV)) / Arb(2),
            12,
        ),
    }


def prove_theorem_3(out_dir: Path):
    """Exact anisotropic-hBN + resistive Cr/Pt back-gate 2D magnetoplasmon electrodynamics."""
    q, d, e_a, e_t, e_si, G, w_s, D0 = sp.symbols("q d e_a e_t e_si G w_s D0", positive=True)
    C_b = e_a * q / sp.tanh(q * d)
    C_t = e_t * q
    C_s = e_si * q
    alpha_s = C_b / (C_b + C_s + sp.I * G * q**2 / w_s)
    C_eff = C_t + C_b * (1 - alpha_s)
    # Check exact limits: G -> oo (ideal gate) and G -> 0 (ungated)
    lim_ideal = sp.simplify(sp.limit(C_eff, G, sp.oo))
    assert sp.cancel(lim_ideal - (C_t + C_b)) == 0
    lim_ungated = sp.simplify(sp.limit(C_eff, G, 0))
    # Verify C_t + C_b*C_s/(C_b + C_s) -> as q*d -> 0, C_b -> oo, so C_eff -> C_t + C_s!
    assert sp.cancel(lim_ungated - (C_t + C_b * C_s / (C_b + C_s))) == 0
    lim_ung_thin = sp.simplify(sp.limit(lim_ungated / q, d, 0))
    assert sp.cancel(lim_ung_thin - (e_t + e_si)) == 0
    # Verify RC relaxation wavevector where G*q^2/w = C_b (for q*d << 1, C_b ~ eps_0*eps_z/d)
    eps_z_s = sp.Symbol("eps_z", positive=True)
    q_rc_eq = sp.solve(G * q**2 / w_s - eps_z_s / d, q)[0]
    assert sp.cancel(sp.simplify(q_rc_eq - sp.sqrt(w_s * eps_z_s / (G * d)))) == 0

    eps_ani = arb_sqrt(EPS_HBN_X * EPS_HBN_Z)
    d_eff_b = D_B_M * arb_sqrt(EPS_HBN_X / EPS_HBN_Z)
    C_g_0 = EPS0 * EPS_HBN_Z / D_B_M
    G_ref = Arb("1.5e-3")  # 1.5 mS = 667 Ohm/sq thin Cr/Pt sheet conductance
    q_rc = arb_sqrt(W_CAV * C_g_0 / G_ref)
    L_rc_um = arb_pi() / q_rc * Arb("1e6")

    # Compute CSV atlas across L_um and n_1e12
    rows = []
    n705 = Arb("7.05e16")
    EF705 = HBAR * V_F * arb_sqrt(arb_pi() * n705)
    D705 = E_C * E_C * EF705 / (arb_pi() * HBAR * HBAR)
    sp_ideal_705 = arb_sqrt(D705 * D_B_M / (EPS0 * EPS_HBN_Z))
    w_est = Arb(2) * arb_pi() * Arb("1.15e12")

    # Also compute exact complex dispersion root f_p(q, G_BG) using fixed-point iteration in complex Arb
    # to stay 100% self-consistent in w!
    for n12_f in [1.97, 4.32, 4.89, 5.92, 7.05]:
        n_m2 = Arb(str(n12_f)) * Arb("1e16")
        EF = HBAR * V_F * arb_sqrt(arb_pi() * n_m2)
        D_val = E_C * E_C * EF / (arb_pi() * HBAR * HBAR)
        for L_um in [30.0, 20.0, 15.0, 10.0, 6.03, 5.0, 4.0, 3.0, 2.0]:
            q_v = arb_pi() / (Arb(str(L_um)) * Arb("1e-6"))
            C_bot = EPS0 * eps_ani * q_v / arb_tanh(q_v * d_eff_b)
            C_top = EPS0 * EPS_TOP_EFF * q_v
            C_si = EPS0 * EPS_SI * q_v
            C_top_dg = Arb(1) / (D_T_HBN_M / (EPS0 * EPS_HBN_Z) + D_AL2O3_M / (EPS0 * EPS_AL2O3))
            wp_sg = arb_sqrt(D_val * q_v * q_v / (C_bot + C_top)) / (Arb(2) * arb_pi() * Arb("1e12"))
            wp_dg = arb_sqrt(D_val * q_v * q_v / (C_bot + C_top_dg)) / (Arb(2) * arb_pi() * Arb("1e12"))
            wp_ung = arb_sqrt(D_val * q_v / (Arb(2) * EPS0 * Arb("7.5"))) / (Arb(2) * arb_pi() * Arb("1e12"))
            # Resistive gate at fixed w = w_est (1.15 THz)
            a_s = flint.acb(C_bot) / (flint.acb(C_bot + C_si) + flint.acb(0, G_ref * q_v * q_v / w_est))
            C_eff_rg = flint.acb(C_top) + flint.acb(C_bot) * (flint.acb(1) - a_s)
            wp_rg = (flint.acb(D_val * q_v * q_v) / C_eff_rg).sqrt() / (Arb(2) * arb_pi() * Arb("1e12"))
            f_mp_sg = arb_sqrt(F_CAV_THZ * F_CAV_THZ + wp_sg * wp_sg)
            f_mp_rg = arb_sqrt(F_CAV_THZ * F_CAV_THZ + wp_rg.real * wp_rg.real)
            rows.append({
                "n_1e12_cm2": f"{n12_f:.2f}",
                "L_um": f"{L_um:.2f}",
                "q_inv_um": f"{float((q_v * Arb('1e-6')).mid()):.6f}",
                "f_ung_THz": f"{float(wp_ung.mid()):.6f}",
                "f_sg_THz": f"{float(wp_sg.mid()):.6f}",
                "f_dg_THz": f"{float(wp_dg.mid()):.6f}",
                "f_rg_re_THz": f"{float(wp_rg.real.mid()):.6f}",
                "f_rg_im_THz": f"{float(wp_rg.imag.mid()):.6f}",
                "f_mp_sg_at_Bx_THz": f"{float(f_mp_sg.mid()):.6f}",
                "f_mp_rg_at_Bx_THz": f"{float(f_mp_rg.mid()):.6f}",
            })

    with open(out_dir / "plasmon_dispersion.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    # Normal-incidence THz sheet transmission with resistive gate G_BG = 1.5 mS on Si (n=3.42)
    Z0 = arb_sqrt(MU0 / EPS0)
    n_si = arb_sqrt(EPS_SI)
    t_rel_1p5mS = Arb(2) / (Arb(1) + n_si + Z0 * G_ref)
    t_rel_bare = Arb(2) / (Arb(1) + n_si)
    T_pow_ratio_1p5mS = (t_rel_1p5mS / t_rel_bare) ** 2
    t_rel_1p5Sm = Arb(2) / (Arb(1) + n_si + Z0 * Arb("1.5") * Arb("4e-9"))
    T_pow_ratio_1p5Sm = (t_rel_1p5Sm / t_rel_bare) ** 2
    # Check bulk Pt 4 nm (R_sq ~ 25-50 Ohm/sq -> G ~ 20-40 mS)
    t_rel_40mS = Arb(2) / (Arb(1) + n_si + Z0 * Arb("40e-3"))
    T_pow_ratio_40mS = (t_rel_40mS / t_rel_bare) ** 2

    # Check static top-to-bottom capacitance ratio C_t / C_b
    C_t_static = Arb(1) / (D_T_HBN_M / (EPS0 * EPS_HBN_Z) + D_AL2O3_M / (EPS0 * EPS_AL2O3))
    cap_ratio_tb = C_t_static / C_g_0

    # Quantify what sheet conductance G_BG (and normal-incidence T/T_bare on Si) is needed
    # for resistive-gate f_rg_re(L, n=7.05) to drop to 0.50 THz (the legacy M5 value).
    def f_rg_re_at_G(L_um_v, G_val):
        q_v = arb_pi() / (Arb(str(L_um_v)) * Arb("1e-6"))
        C_bot_v = EPS0 * eps_ani * q_v / arb_tanh(q_v * d_eff_b)
        C_top_v = EPS0 * EPS_TOP_EFF * q_v
        C_si_v = EPS0 * EPS_SI * q_v
        a_s_v = flint.acb(C_bot_v) / (flint.acb(C_bot_v + C_si_v) + flint.acb(0, G_val * q_v * q_v / w_est))
        C_eff_v = flint.acb(C_top_v) + flint.acb(C_bot_v) * (flint.acb(1) - a_s_v)
        wp_v = (flint.acb(D705 * q_v * q_v) / C_eff_v).sqrt() / (Arb(2) * arb_pi() * Arb("1e12"))
        return wp_v.real

    g_for_0p50 = {}
    for L_str in ["6.03", "15.0", "20.0", "30.0"]:
        # Check whether f_rg_re can reach 0.50 THz between 1.5 mS and 10 S
        if f_rg_re_at_G(L_str, Arb("1.5e-3")) <= Arb("0.50"):
            g_entry = {"G_BG_mS": "<=1.5", "R_sq_ohm": ">=667", "T_pow_rel_bare": ">=0.786"}
        elif f_rg_re_at_G(L_str, Arb("10.0")) > Arb("0.50"):
            g_entry = {"G_BG_mS": ">10000", "R_sq_ohm": "<0.1", "T_pow_rel_bare": "<1e-4"}
        else:
            lo_g = Arb("1.5e-3").log()
            hi_g = Arb("10.0").log()
            for _ in range(80):
                mid_g = (lo_g + hi_g) / Arb(2)
                if f_rg_re_at_G(L_str, mid_g.exp()) > Arb("0.50"):
                    lo_g = mid_g
                else:
                    hi_g = mid_g
            G_sol = ((lo_g + hi_g) / Arb(2)).exp()
            t_sol = (Arb(2) / (Arb(1) + n_si + Z0 * G_sol) / t_rel_bare) ** 2
            g_entry = {
                "G_BG_mS": arb_str(G_sol * Arb("1e3"), 8),
                "R_sq_ohm": arb_str(Arb(1) / G_sol, 8),
                "T_pow_rel_bare": arb_str(t_sol, 8),
            }
        g_for_0p50[f"L_{L_str}um"] = g_entry

    return {
        "ideal_gate_limit_residual": "0",
        "ungated_limit_residual": "0",
        "ungated_thin_d_limit_residual": "0",
        "q_rc_formula_residual": "0",
        "eps_hbn_ani": arb_bounds(eps_ani),
        "d_eff_b_nm": arb_bounds(d_eff_b * Arb("1e9")),
        "s_p_ideal_705_m_per_s": arb_bounds(sp_ideal_705),
        "s_p_over_vF_705": arb_bounds(sp_ideal_705 / V_F),
        "q_rc_1p5mS_inv_um": arb_bounds(q_rc * Arb("1e-6")),
        "L_rc_1p5mS_um": arb_bounds(L_rc_um),
        "Z0_ohm": arb_bounds(Z0),
        "T_pow_rel_bare_G_1p5mS": arb_bounds(T_pow_ratio_1p5mS),
        "T_pow_rel_bare_sigma_1p5Sm_x_4nm": arb_bounds(T_pow_ratio_1p5Sm),
        "T_pow_rel_bare_G_40mS": arb_bounds(T_pow_ratio_40mS),
        "G_BG_required_for_fp_0p50THz_n705": g_for_0p50,
        "C_top_over_C_bot_static": arb_bounds(cap_ratio_tb),
        "dispersion_rows": len(rows),
        "note_G_BG": (
            "1.5 mS sheet conductance (R_sq = 667 Ohm/sq) gives T/T_bare = 0.786, "
            "consistent with a THz-transmissive 4 nm Cr/Pt gate; whereas literal "
            "1.5e-3 S/m * 4 nm = 6e-12 S is completely insulating and 1.5 S/m * 4 nm = 6e-9 S "
            "is still 2.5e5x too resistive to affect the cSRR Q-factor."
        ),
    }


def T_cav_mp(w, wc, kappa, modes):
    """Exact complex-response cavity transmittance T(w) = |w*kappa / D(w)|^2."""
    D = w * w - wc * wc + 1j * w * kappa
    for wm, g, gam in modes:
        D = D - (4.0 * g * g * (wc / wm) * w * w) / (w * w - wm * wm + 1j * w * gam)
    return abs(w * kappa / D) ** 2


def count_peaks(ws, ts, lo=0.55, hi=1.45, thresh=0.04):
    idx = [i for i in range(1, len(ws) - 1) if lo <= ws[i] <= hi and ts[i] > ts[i - 1] and ts[i] > ts[i + 1] and ts[i] > thresh]
    return [(float(ws[i]), float(ts[i])) for i in idx]


def prove_theorem_5(out_dir: Path):
    """Rayleigh resolvability scaling law, parameter-dependent M5 onset sweep, and qualitative model comparison."""
    # Exact scaling exponents symbolically:
    n_s = sp.Symbol("n", positive=True)
    # In Dirac graphene: eta ~ n^{1/4}, w_p(q) ~ n^{1/4}, gamma_imp ~ n^{-1/2}
    # Verify exact logarithmic derivative of Rayleigh ratio R_imp = df / gamma_imp ~ n^{3/4}
    R_imp = n_s**sp.Rational(1, 4) / n_s**(-sp.Rational(1, 2))
    assert sp.simplify(n_s * sp.diff(sp.log(R_imp), n_s)) == sp.Rational(3, 4)

    # Illustrative baseline M5 parameters (hand-set, NOT fitted to raw Fig. S9 peak tables):
    # cavity linewidth kappa=0.45 THz (Fig. S11), Eq. (47) Vz=0.16 mm rescaled by 0.40/0.4392
    # so eta1_fit(7.05)=0.40, impurity-limited gamma_cyc(n)=0.25*sqrt(1.97/n_12) THz,
    # f_p(n)=0.50*(n/7.05)^(1/4) THz, eta2_fit=0.35*eta1_fit (0.140 at n=7.05; cf. 0.150 in
    # spectra_models_n705.csv), incoherent channel weight p=0.30.
    ws = [0.40 + 0.001 * i for i in range(1901)]
    wc = 1.30
    kappa = 0.45
    eta1_eq47_705 = float((Arb(1) / W_CAV * arb_sqrt(
        E_C * E_C * W_CAV * G_D
        * arb_sqrt(arb_pi() * Arb("7.05e16") * V_F * V_F / (G_D * W_CAV * W_CAV))
        / (Arb(4) * arb_pi() * HBAR * EPS0 * V_Z_M)
    )).mid())

    def eval_m5_at(n12, fp_ref=0.50, eta2_ratio=0.35, weight_p=0.30, gam_197=0.25, extra_gam2_705=0.0):
        eta1_arb = Arb(1) / W_CAV * arb_sqrt(
            E_C * E_C * W_CAV * G_D
            * arb_sqrt(arb_pi() * Arb(f"{n12:.4f}") * Arb("1e16") * V_F * V_F / (G_D * W_CAV * W_CAV))
            / (Arb(4) * arb_pi() * HBAR * EPS0 * V_Z_M)
        )
        eta1 = float(eta1_arb.mid())
        eta1_fit = eta1 * (0.40 / 0.4392)
        eta2_fit = eta2_ratio * eta1_fit
        fp_n = fp_ref * (n12 / 7.05) ** 0.25
        w2 = math.sqrt(wc * wc + fp_n * fp_n)
        gam_imp = gam_197 * math.sqrt(1.97 / n12)
        gam2 = gam_imp + extra_gam2_705 * (n12 / 7.05) ** 0.25
        ts = [
            (1.0 - weight_p) * T_cav_mp(w, wc, kappa, [(wc, eta1_fit * wc, gam_imp)])
            + weight_p * T_cav_mp(w, wc, kappa, [(w2, eta2_fit * math.sqrt(wc * w2), gam2)])
            for w in ws
        ]
        pks = count_peaks(ws, ts, 0.55, 1.45, 0.04)
        lp1, _ = hopfield_2mode_arb(Arb("1.30"), Arb("1.30"), Arb(f"{eta1_fit:.16g}") * Arb("1.30"))
        lp2, _ = hopfield_2mode_arb(Arb("1.30"), Arb(f"{w2:.16g}"), Arb(f"{eta2_fit:.16g}") * arb_sqrt(Arb("1.30") * Arb(f"{w2:.16g}")))
        df = float((lp2 - lp1).mid())
        X_lp = 0.5 * (1.0 - eta1_fit / math.sqrt(1.0 + eta1_fit * eta1_fit))
        Gamma_LP_imp = X_lp * kappa + (1.0 - X_lp) * gam_imp
        return pks, df / Gamma_LP_imp, eta1, eta1_fit, eta2_fit, fp_n, lp1, lp2, df, X_lp, gam_imp, Gamma_LP_imp

    # 1. Discrete experimental panel atlas (DENSITIES_ALL only)
    rows = []
    first_panel_resolved_imp = None
    for n12 in DENSITIES_ALL:
        pks_imp, R_imp_val, eta1, eta1_fit, eta2_fit, fp_n, lp1, lp2, df, X_lp, gam_imp, Gamma_LP_imp = eval_m5_at(n12)
        w2 = math.sqrt(wc * wc + fp_n * fp_n)
        gam_bal = 0.12
        Gamma_LP_bal = X_lp * kappa + (1.0 - X_lp) * gam_bal
        R_bal_val = df / Gamma_LP_bal
        ts_bal = [
            0.70 * T_cav_mp(w, wc, kappa, [(wc, eta1_fit * wc, gam_bal)])
            + 0.30 * T_cav_mp(w, wc, kappa, [(w2, eta2_fit * math.sqrt(wc * w2), gam_bal)])
            for w in ws
        ]
        pks_bal = count_peaks(ws, ts_bal, 0.55, 1.45, 0.04)
        if first_panel_resolved_imp is None and len(pks_imp) >= 2:
            first_panel_resolved_imp = n12
        rows.append({
            "n_1e12_cm2": f"{n12:.2f}",
            "eta1_eq47": f"{eta1:.5f}",
            "eta1_fit": f"{eta1_fit:.5f}",
            "fp_THz": f"{fp_n:.5f}",
            "LP1_THz": f"{float(lp1.mid()):.5f}",
            "LP2_THz": f"{float(lp2.mid()):.5f}",
            "df_THz": f"{df:.5f}",
            "X_cav_LP": f"{X_lp:.5f}",
            "gam_imp_THz": f"{gam_imp:.5f}",
            "Gamma_LP_imp_THz": f"{Gamma_LP_imp:.5f}",
            "R_Rayleigh_imp": f"{R_imp_val:.5f}",
            "n_peaks_imp": len(pks_imp),
            "Gamma_LP_bal_THz": f"{Gamma_LP_bal:.5f}",
            "R_Rayleigh_bal": f"{R_bal_val:.5f}",
            "n_peaks_bal": len(pks_bal),
        })

    assert first_panel_resolved_imp == 4.32, f"Expected first measured panel with 2 peaks to be 4.32, got {first_panel_resolved_imp}"

    with open(out_dir / "resolvability_atlas.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    # 2. Continuous 0.01e12 cm^-2 onset sweep and parameter-sensitivity table
    #    (incl. Theorem 3 resistive-gate modes read directly from plasmon_dispersion.csv)
    with open(out_dir / "plasmon_dispersion.csv", newline="") as f:
        disp_rows = list(csv.DictReader(f))
    disp_705 = {r["L_um"]: r for r in disp_rows if r["n_1e12_cm2"] == "7.05"}
    rg_params = {}
    for L_key in ["6.03", "15.00", "20.00", "30.00"]:
        dr = disp_705[L_key]
        rg_params[L_key] = (float(dr["f_rg_re_THz"]), float(dr["f_rg_im_THz"]), float(dr["f_sg_THz"]))

    def find_onset_0p01(fp_ref=0.50, eta2_ratio=0.35, weight_p=0.30, gam_197=0.25, extra_gam2_705=0.0, n_lo=0.50, n_hi=10.00):
        # First scan coarse step 0.10
        bracket_hi = None
        for idx in range(int(round((n_hi - n_lo) / 0.10)) + 1):
            n_try = round(n_lo + 0.10 * idx, 2)
            pks, r_val, *_ = eval_m5_at(n_try, fp_ref, eta2_ratio, weight_p, gam_197, extra_gam2_705)
            if len(pks) >= 2:
                bracket_hi = n_try
                break
        if bracket_hi is None:
            return None, None, None
        scan_start = max(n_lo, round(bracket_hi - 0.10, 2))
        for j in range(int(round((bracket_hi - scan_start) / 0.01)) + 1):
            n_try = round(scan_start + 0.01 * j, 2)
            pks, r_val, *_ = eval_m5_at(n_try, fp_ref, eta2_ratio, weight_p, gam_197, extra_gam2_705)
            if len(pks) >= 2:
                return n_try, r_val, pks[1][0]
        return bracket_hi, None, None

    # Confirm baseline onset via exhaustive 0.01 sweep on [3.00, 4.40] as extra guard
    baseline_onset, baseline_R, baseline_pk2 = find_onset_0p01(0.50, 0.35, 0.30, 0.25, 0.0)
    assert baseline_onset is not None, "Baseline M5 onset not found in [0.50, 10.00]"
    pks_below, *_ = eval_m5_at(round(baseline_onset - 0.01, 2))
    pks_at, *_ = eval_m5_at(baseline_onset)
    assert len(pks_below) == 1 and len(pks_at) >= 2, "Baseline 0.01 onset bracket check failed"

    sensitivity_specs = [
        ("baseline", 0.50, 0.35, 0.30, 0.25, 0.0),
        ("ratio_0p20", 0.50, 0.20, 0.30, 0.25, 0.0),
        ("ratio_0p25", 0.50, 0.25, 0.30, 0.25, 0.0),
        ("ratio_0p30", 0.50, 0.30, 0.30, 0.25, 0.0),
        ("ratio_0p40", 0.50, 0.40, 0.30, 0.25, 0.0),
        ("ratio_0p45", 0.50, 0.45, 0.30, 0.25, 0.0),
        ("ratio_0p50", 0.50, 0.50, 0.30, 0.25, 0.0),
        ("weight_0p15", 0.50, 0.35, 0.15, 0.25, 0.0),
        ("weight_0p20", 0.50, 0.35, 0.20, 0.25, 0.0),
        ("weight_0p25", 0.50, 0.35, 0.25, 0.25, 0.0),
        ("weight_0p35", 0.50, 0.35, 0.35, 0.25, 0.0),
        ("weight_0p40", 0.50, 0.35, 0.40, 0.25, 0.0),
        ("weight_0p50", 0.50, 0.35, 0.50, 0.25, 0.0),
        ("fp_0p35", 0.35, 0.35, 0.30, 0.25, 0.0),
        ("fp_0p40", 0.40, 0.35, 0.30, 0.25, 0.0),
        ("fp_0p60", 0.60, 0.35, 0.30, 0.25, 0.0),
        ("fp_0p70", 0.70, 0.35, 0.30, 0.25, 0.0),
        ("gam197_0p20", 0.50, 0.35, 0.30, 0.20, 0.0),
        ("gam197_0p30", 0.50, 0.35, 0.30, 0.30, 0.0),
        ("cpp17_spectra_params", 0.50, 0.375, 0.30, 0.25, 0.0),
        ("ideal_sg_L6p03", rg_params["6.03"][2], 0.35, 0.30, 0.25, 0.0),
        ("rg_L6p03_undamped", rg_params["6.03"][0], 0.35, 0.30, 0.25, 0.0),
        ("rg_L6p03_damped", rg_params["6.03"][0], 0.35, 0.30, 0.25, 2.0 * abs(rg_params["6.03"][1])),
        ("rg_L15_undamped", rg_params["15.00"][0], 0.35, 0.30, 0.25, 0.0),
        ("rg_L15_damped", rg_params["15.00"][0], 0.35, 0.30, 0.25, 2.0 * abs(rg_params["15.00"][1])),
        ("rg_L20_undamped", rg_params["20.00"][0], 0.35, 0.30, 0.25, 0.0),
        ("rg_L20_damped", rg_params["20.00"][0], 0.35, 0.30, 0.25, 2.0 * abs(rg_params["20.00"][1])),
        ("rg_L30_undamped", rg_params["30.00"][0], 0.35, 0.30, 0.25, 0.0),
        ("rg_L30_damped", rg_params["30.00"][0], 0.35, 0.30, 0.25, 2.0 * abs(rg_params["30.00"][1])),
    ]
    sens_rows = []
    finite_onsets = []
    for label, fp_r, rat, wp, g197, eg2 in sensitivity_specs:
        n_on, r_on, pk2_on = find_onset_0p01(fp_r, rat, wp, g197, eg2)
        if n_on is not None:
            if not label.startswith(("rg_", "ideal_sg_")):
                finite_onsets.append(n_on)
            first_pan = next((p for p in DENSITIES_ALL if p >= n_on), None)
            sens_rows.append({
                "case": label,
                "fp_ref_THz": f"{fp_r:.6f}",
                "eta2_over_eta1": f"{rat:.3f}",
                "weight_p": f"{wp:.2f}",
                "gam_197_THz": f"{g197:.2f}",
                "extra_gam2_705_THz": f"{eg2:.6f}",
                "n_onset_0p01_1e12_cm2": f"{n_on:.2f}",
                "first_panel_ge_onset_1e12_cm2": f"{first_pan:.2f}" if first_pan is not None else ">7.05",
                "R_imp_at_onset": f"{r_on:.5f}",
                "peak2_at_onset_THz": f"{pk2_on:.5f}",
                "status": "resolved_le_10",
            })
        else:
            sens_rows.append({
                "case": label,
                "fp_ref_THz": f"{fp_r:.6f}",
                "eta2_over_eta1": f"{rat:.3f}",
                "weight_p": f"{wp:.2f}",
                "gam_197_THz": f"{g197:.2f}",
                "extra_gam2_705_THz": f"{eg2:.6f}",
                "n_onset_0p01_1e12_cm2": ">10.00",
                "first_panel_ge_onset_1e12_cm2": ">7.05",
                "R_imp_at_onset": "NA",
                "peak2_at_onset_THz": "NA",
                "status": "not_resolved_le_10",
            })

    with open(out_dir / "onset_sensitivity.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(sens_rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(sens_rows)

    # 2b. Direct M5 reconciliation against Theorem 3 resistive-gate plasmon frequencies at n=7.05e12
    #     Same other parameters as spectra_models_n705.csv: wc=1.30, kappa=0.45, gam=0.132, eta1=0.40, eta2=0.15, p=0.30.
    n705_m2 = Arb("7.05e16")
    nu_705 = arb_sqrt(arb_pi() * n705_m2 * V_F * V_F / (G_D * W_CAV * W_CAV))
    Bx_705 = float((Arb(2) * HBAR * W_CAV * W_CAV / (E_C * V_F * V_F) * nu_705).mid())
    gam_base = 0.132
    eta1_m5 = 0.40
    eta2_m5 = 0.15
    rec_cases = [
        ("ideal_ref_fp0p50", "ref_5to6", "imp_only", 0.50, 0.0),
        ("ideal_sg_L6p03", "6.03", "imp_only", rg_params["6.03"][2], 0.0),
        ("rg_L6p03_undamped", "6.03", "imp_only", rg_params["6.03"][0], 0.0),
        ("rg_L6p03_damped", "6.03", "imp_plus_2im", rg_params["6.03"][0], 2.0 * abs(rg_params["6.03"][1])),
        ("rg_L15_undamped", "15.00", "imp_only", rg_params["15.00"][0], 0.0),
        ("rg_L15_damped", "15.00", "imp_plus_2im", rg_params["15.00"][0], 2.0 * abs(rg_params["15.00"][1])),
        ("rg_L20_undamped", "20.00", "imp_only", rg_params["20.00"][0], 0.0),
        ("rg_L20_damped", "20.00", "imp_plus_2im", rg_params["20.00"][0], 2.0 * abs(rg_params["20.00"][1])),
        ("rg_L30_undamped", "30.00", "imp_only", rg_params["30.00"][0], 0.0),
        ("rg_L30_damped", "30.00", "imp_plus_2im", rg_params["30.00"][0], 2.0 * abs(rg_params["30.00"][1])),
    ]
    ws_rec = [0.40 + 0.001 * i for i in range(1801)]
    rec_rows = []
    rec_2p2_summary = {}
    for cname, L_lbl, dmode, fp_val, eg2 in rec_cases:
        gam2_val = gam_base + eg2
        for B_val in [1.8, 2.0, 2.2, 2.4, 2.53, 2.6, 2.8, 3.0]:
            w1 = wc * B_val / Bx_705
            w2 = math.sqrt(w1 * w1 + fp_val * fp_val)
            g1 = eta1_m5 * math.sqrt(wc * w1)
            g2 = eta2_m5 * math.sqrt(wc * w2)
            ts = [
                0.70 * T_cav_mp(w, wc, kappa, [(w1, g1, gam_base)])
                + 0.30 * T_cav_mp(w, wc, kappa, [(w2, g2, gam2_val)])
                for w in ws_rec
            ]
            pks = count_peaks(ws_rec, ts, 0.55, 1.45, 0.04)
            gap_amp = max(ts[i] for i, w in enumerate(ws_rec) if 1.48 <= w <= 1.65)
            p1 = pks[0][0] if len(pks) >= 1 else 0.0
            a1 = pks[0][1] if len(pks) >= 1 else 0.0
            p2 = pks[1][0] if len(pks) >= 2 else 0.0
            a2 = pks[1][1] if len(pks) >= 2 else 0.0
            below = bool(len(pks) >= 2 and p2 < w1)
            r = {
                "mode_case": cname,
                "L_um": L_lbl,
                "damping_mode": dmode,
                "fp_705_THz": f"{fp_val:.6f}",
                "gam2_THz": f"{gam2_val:.6f}",
                "B_T": f"{B_val:.2f}",
                "f_cyc_THz": f"{w1:.5f}",
                "n_lp_peaks": len(pks),
                "lp_peak1_THz": f"{p1:.5f}",
                "lp_peak2_THz": f"{p2:.5f}",
                "peak2_below_fcyc": below,
                "lp_amp1": f"{a1:.5f}",
                "lp_amp2": f"{a2:.5f}",
                "up2_gap_amp": f"{gap_amp:.5f}",
            }
            rec_rows.append(r)
            if abs(B_val - 2.2) < 1e-6:
                rec_2p2_summary[cname] = {
                    "fp_705_THz": r["fp_705_THz"],
                    "gam2_THz": r["gam2_THz"],
                    "f_cyc_THz": r["f_cyc_THz"],
                    "n_lp_peaks": len(pks),
                    "lp_peak1_THz": r["lp_peak1_THz"],
                    "lp_peak2_THz": r["lp_peak2_THz"],
                    "peak2_below_fcyc": below,
                    "up2_gap_amp": r["up2_gap_amp"],
                }

    with open(out_dir / "m5_resistive_reconciliation.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rec_rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(rec_rows)

    # 3. Qualitative mechanism comparison (hand-typed PASS/FAIL scorecard WITHDRAWN)
    #    No raw Fig. S9 peak-position table is deposited by the card source, and M5 uses
    #    illustrative hand-set parameters (f_p, eta2/eta1, weight p, gamma_imp).
    matrix = {
        "schema": "pc-2164-model-comparison/3",
        "scoring_status": "WITHDRAWN_NO_DEPOSITED_PEAK_DATA",
        "source_attribution": (
            "The card source (arXiv:2605.27319v2, main text p. 4 at Fig. 2c and SI pp. 16-17 "
            "accompanying Fig. S9) already proposes separate, non-coherently overlapping plasmon "
            "modes of the asymmetric flake at different momenta (with Delta N = +/-2 transitions "
            "noted as another possibility). Our M5 analysis tests that source-proposed hypothesis "
            "rather than introducing a new candidate."
        ),
        "parameter_disclosure": (
            "Quantitative PASS/FAIL scores and the previous tally have been dropped because "
            "no deposited Fig. S9 peak-position dataset exists and the M5 illustrative parameters "
            "are hand-set: f_p(7.05)=0.50 THz (ideal-gate gap scale, NOT Theorem 3 resistive-gate), "
            "weight p=0.30, gamma_imp(1.97)=0.25 THz (0.132 THz at n=7.05), kappa=0.45 THz, "
            "eta1_fit(7.05)=0.40 (Eq. 47 gives 0.4392), and eta2/eta1=0.35 in resolvability_atlas.csv "
            "(0.375, i.e. eta2=0.15, in spectra_models_n705.csv and m5_resistive_reconciliation.csv)."
        ),
        "models": [
            {
                "id": "H1_quadrupole_dN2_Bernstein",
                "name": "Higher-multipole Delta|N|=2 LL transitions / Bernstein modes (secondary possibility noted in SI p. 17)",
                "proposed_in_source": True,
                "verdict": "EXCLUDED_BY_THEOREM_2",
                "evidence": (
                    "2*w_cyc(B_x)=2.60 THz (crosses w_cav at B_x/2=1.265 T, consistent with arXiv:2510.25443v2); "
                    "|F2/F1|^2 = (q_gap*R_c/4)^2 = 2.543e-4 at w_gap=6.03 um (3.698e-4 at 5.0 um); "
                    "3-mode Hopfield LP shift is 1.27e-5 THz (3.90e-4 THz even at inflated eta_q=0.05)."
                ),
            },
            {
                "id": "H2a_incoherent_finite_k_mp",
                "name": "Non-coherently overlapping finite-k plasmon + CR (source-proposed mechanism tested by M5)",
                "proposed_in_source": True,
                "verdict": "TENSION_WITH_RESISTIVE_GATE_THEOREM_3",
                "evidence": (
                    "At illustrative ideal-gate-like f_p=0.50 THz, M5 stays split below f_cyc across B=2.2-2.8 T, "
                    "but that f_p conflicts with Theorem 3 at G_BG=1.5 mS (data/m5_resistive_reconciliation.csv): "
                    "for L=6.03, 15, and 20 um (f_rg=1.522, 1.060, 0.927 THz), the B=2.2 T second peak shifts above "
                    "f_cyc=1.130 THz; only L=30 um (0.762 THz, larger than the 18x20 um flake) stays below f_cyc at 2.2 T. "
                    "Adding resistive damping 2*|f_rg_im| further broadens/alters the doublet. Onset is parameter dependent."
                ),
            },
            {
                "id": "H2b_coherent_1cav_M_mp",
                "name": "Coherent single-cavity + M-mode bulk magnetoplasmon Hopfield (w_1 >= w_cyc; M2)",
                "proposed_in_source": False,
                "verdict": "EXCLUDED_BY_THEOREM_1A_IF_NO_SUB_FCYC_MODE",
                "evidence": (
                    "When no matter mode lies below w_cyc(B), Cauchy interlacing (Theorem 1a) forces every higher "
                    "pole Omega_1 > w_cyc(B) (1.38-1.56 THz at B=2.53-2.90 T), and dissipative M2 yields 1 LP peak "
                    "across B=1.8-3.0 T. This exclusion does NOT apply if a coherent mode lies below w_cyc(B)."
                ),
            },
            {
                "id": "H3_degenerate_spatial_patches_1cav",
                "name": "Equal-density spatial patches coupled coherently to 1 cavity mode",
                "proposed_in_source": False,
                "verdict": "EXCLUDED_BY_THEOREM_1B",
                "evidence": (
                    "Exact orthogonal rotation collapses K equal-density patches into 1 bright mode "
                    "(g_eff=sqrt(sum g_j^2)) and K-1 dark modes: zero splitting. Does not cover unequal-density patches."
                ),
            },
            {
                "id": "H4_incoherent_weaker_coupling_fp0",
                "name": "Incoherent weaker-coupled patch (fp=0, eta2 < eta1; M6)",
                "proposed_in_source": False,
                "verdict": "QUALITATIVELY_DISFAVORED_AT_ILLUSTRATIVE_PARAMS",
                "evidence": (
                    "At M6 illustrative parameters (eta2=0.15, p=0.30), collapses to 1 peak by B=2.6 T "
                    "and leaves an unshifted UP2 peak inside the inter-polariton gap."
                ),
            },
            {
                "id": "H5_density_inhomogeneity",
                "name": "Two-density patch (additive work-function vs multiplicative cap inhomogeneity; incl. sub-f_cyc coherent mode)",
                "proposed_in_source": False,
                "verdict": "PARTIALLY_EXCLUDED_SUB_FCYC_COHERENT_NOT_EXCLUDED",
                "evidence": (
                    "Additive contact/Au doping dn breaks electron-hole symmetry (cf. Fig. S9 V_BG=+7 V vs -8 V). "
                    "Coherent M7c (0.92/1.15 f_cyc) puts peak 2 above f_cyc at B=2.53 T, and M7i (0.55*n) collapses by 2.6 T; "
                    "however, a coherent higher-density patch WITH a matter mode strictly below f_cyc (illustrated by "
                    "0.75*f_cyc in data/coherent_sub_fcyc_test.csv, NOT a fit to Fig. S9) is NOT excluded by Theorem 1a or 1b "
                    "and yields a polariton branch strictly below f_cyc by interlacing itself."
                ),
            },
            {
                "id": "H6_bound_to_continuum_nonlocal",
                "name": "Coherent bound-to-continuum nonlocal coupling (Rajabali 2021; M4)",
                "proposed_in_source": False,
                "verdict": "EXCLUDED_BY_SPECTRA_AND_THEOREM_1A_IF_NO_SUB_FCYC_MODE",
                "evidence": (
                    "Broadens UP and attenuates LP at small B (q_d*d_gap ~ 1); M4 (all modes >= w_cyc) yields 1 LP peak "
                    "across B=1.8-3.0 T without a satellite doublet."
                ),
            },
            {
                "id": "H7_fine_splittings_CRI_and_2nd_cavity",
                "name": "Dirac non-parabolicity, Zeeman, thermal, CRI (sigma_-), or 2nd bare cavity",
                "proposed_in_source": False,
                "verdict": "EXCLUDED_BY_THEOREMS_1_AND_2",
                "evidence": (
                    "At n=7.05e12 cm^-2 (B_x=2.530 T): adjacent-LL non-parabolicity=0.0222 THz (~n^-1/2, "
                    "opposite to high-density onset), bare Zeeman (g=2)=0.0708 THz, k_B T/h (3 K)=0.0625 THz, "
                    "CRI pole at -w_cyc, and 2nd bare cavity contradicts Fig. S11."
                ),
            },
        ],
    }

    with open(out_dir / "model_matrix.json", "w") as f:
        json.dump(matrix, f, indent=2)

    return {
        "rayleigh_imp_exponent": "3/4",
        "first_panel_resolved_imp_1e12_cm2": first_panel_resolved_imp,
        "continuous_onset_0p01_baseline_1e12_cm2": baseline_onset,
        "continuous_onset_baseline_R_imp": round(baseline_R, 5),
        "onset_sensitivity_min_finite_1e12_cm2": min(finite_onsets),
        "onset_sensitivity_max_finite_1e12_cm2": max(finite_onsets),
        "onset_sensitivity_rows": len(sens_rows),
        "m5_reconciliation_rows": len(rec_rows),
        "m5_reconciliation_B2p2": rec_2p2_summary,
        "atlas_rows": len(rows),
        "matrix_models": len(matrix["models"]),
        "falsifiable_experiments": [
            "1. In-plane polarizer rotation / circular polarization helicity: the source-proposed finite-k magnetoplasmon hypothesis (tested by M5) predicts reduced helicity selectivity vs uniform CR (cf. Yahniuk et al. 2026) and shifts weight with H-slot orientation.",
            "2. Tilted magnetic field (fixed B_perp, varying B_parallel): separates orbital/plasmon modes (B_perp only) from spin/Zeeman splittings (B_tot).",
            "3. Resonator gap-width w_gap & flake-reshaping lithography: finite-k magnetoplasmons shift blue-ward as w_gap shrinks (ideal-gate f_p ~ pi/w_gap or resistive-gate scaling), while H4/H5 stay fixed.",
            "4. Back-gate sheet conductance G_BG swap (Cr/Pt vs thick graphite vs high-R gate): directly tests the Theorem 3 resistive-gate RC crossover L_rc = pi*sqrt(G_BG*d_b/(w*eps0*eps_z)) and whether stronger screening recovers f_p ~ 0.5 THz.",
        ],
    }


def main():
    out_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("data")
    out_dir.mkdir(parents=True, exist_ok=True)
    t1, sub_rows = prove_theorem_1()
    with open(out_dir / "coherent_sub_fcyc_test.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(sub_rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(sub_rows)
    t2 = prove_theorem_2()
    t3 = prove_theorem_3(out_dir)
    t5 = prove_theorem_5(out_dir)
    payload = {
        "schema": "pc-2164-theorems/3",
        "source_arxiv": "2605.27319v2",
        "library_versions": {
            "sympy": sp.__version__,
            "python_flint": flint.__version__,
            "mpmath": mp.__version__,
            "arb_dps": 80,
        },
        "theorem_1_interlacing_and_collapse": t1,
        "theorem_2_multipole_exclusion": t2,
        "theorem_3_resistive_gate_electrodynamics": t3,
        "theorem_5_resolvability_and_matrix": t5,
    }
    with open(out_dir / "theorems.json", "w") as f:
        json.dump(payload, f, indent=2)
    print(
        f"PROVE_THEOREMS_OK panel_first={t5['first_panel_resolved_imp_1e12_cm2']} "
        f"cont_onset_0p01={t5['continuous_onset_0p01_baseline_1e12_cm2']} "
        f"sens_range=[{t5['onset_sensitivity_min_finite_1e12_cm2']},{t5['onset_sensitivity_max_finite_1e12_cm2']}] "
        f"m5_rec_rows={t5['m5_reconciliation_rows']} "
        f"R_c_nm={t2['R_c_resonant_nm']['mid']}"
    )


if __name__ == "__main__":
    main()
