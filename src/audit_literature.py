#!/usr/bin/env python3
"""
audit_literature.py — Dynamic primary-source audit for PC-2164 (zero hardcoded booleans).
Every status/flag is computed dynamically from exact physical formulas and printed
values from the opened primary PDFs:
  - arXiv:2605.27319v2 (Jochl et al., 2026 — card source, 43 pp. incl. SI)
  - arXiv:2403.19745v1 (Kipp et al., Nature Physics 21, 1926 (2025))
  - arXiv:2101.08709v1 (Rajabali et al., Nature Photonics 15, 690 (2021))
  - arXiv:2405.12292v3 (Bacciconi et al., Phys. Rev. X 15, 021027 (2025))
  - arXiv:1111.3550v1 (Hagenmuller & Ciuti, Phys. Rev. Lett. 109, 267403 (2012))
  - arXiv:1207.6924v1 (Chirolli et al., Phys. Rev. Lett. 109, 267404 (2012))
  - arXiv:1004.3396v4 (Goerbig, Rev. Mod. Phys. 83, 1193 (2011))
  - arXiv:2510.25443v2 (Yahniuk et al., 2026)
"""
import json
import math
import sys
from pathlib import Path

if sys.flags.optimize != 0:
    print("ERROR: python3 -O / -OO is refused.", file=sys.stderr)
    sys.exit(2)

import flint
import sympy as sp

flint.ctx.dps = 80
Arb = flint.arb

E_C = Arb("1.602176634e-19")
H_P = Arb("6.62607015e-34")
HBAR = H_P / (Arb(2) * Arb.pi())
C_L = Arb("299792458")
KB = Arb("1.380649e-23")
MU0 = Arb(4) * Arb.pi() * Arb("1e-7")
EPS0 = Arb(1) / (MU0 * C_L * C_L)
M_E = Arb("9.1093837015e-31")
ALPHA = E_C * E_C / (Arb(4) * Arb.pi() * EPS0 * HBAR * C_L)

V_F = Arb("1.0e6")
G_D = Arb(4)
G_S = Arb(2)
F_CAV = Arb("1.30e12")
W_CAV = Arb(2) * Arb.pi() * F_CAV
VZ = Arb("0.16e-3")


def check_entry(cid, source, locator, printed, computed, rel_tol, note):
    if isinstance(printed, (int, float)) and isinstance(computed, (int, float)):
        rel = abs(computed - printed) / max(abs(printed), 1e-30)
        flagged = rel > rel_tol
        return {
            "id": cid,
            "kind": "checked_by_calculation",
            "source": source,
            "locator": locator,
            "printed_value": printed,
            "computed_value": float(f"{computed:.15g}"),
            "rel_diff": float(f"{rel:.4e}"),
            "rel_tol": rel_tol,
            "flagged": bool(flagged),
            "note": note,
        }
    raise TypeError("Numeric comparison required for checked_by_calculation")


def run_audit(out_dir: Path):
    entries = []

    # AUD-01: Main text Eq. (130) g_s vs SI Eq. (12) g_D = 4 for B_x at n = 7.05e12 cm^-2
    n705 = Arb("7.05e16")
    nu_gD = (Arb.pi() * n705 * V_F * V_F / (G_D * W_CAV * W_CAV)).sqrt()
    Bx_gD = float((Arb(2) * HBAR * W_CAV * W_CAV / (E_C * V_F * V_F) * nu_gD).mid())
    nu_gS = (Arb.pi() * n705 * V_F * V_F / (G_S * W_CAV * W_CAV)).sqrt()
    Bx_gS = float((Arb(2) * HBAR * W_CAV * W_CAV / (E_C * V_F * V_F) * nu_gS).mid())
    entries.append(check_entry(
        "AUD-01a", "arXiv:2605.27319v2", "Main text p. 5 Eq. (2) + line 130 (with g_s=2)",
        2.6, Bx_gS, 0.05,
        "Main text line 130 prints g_s (spin=2), giving B_x=3.58 T vs printed 2.6 T; SI Eq. (12) uses g_D=4."
    ))
    entries.append(check_entry(
        "AUD-01b", "arXiv:2605.27319v2", "SI p. 7-8 Eqs. (11)-(12) (with g_D=4)",
        2.6, Bx_gD, 0.05,
        "SI Eq. (12) with g_D=4 gives B_x=2.530 T, consistent with printed ~2.6 T (within 2.7%)."
    ))

    # AUD-02: Main text Eq. (4) B=0 UP shift notation: prints Delta_w / w_cav = sqrt(4 eta^2 + 1)
    eta_ref = 0.40
    ratio_UP_over_wc = math.sqrt(4.0 * eta_ref * eta_ref + 1.0)
    delta_w_over_wc = ratio_UP_over_wc - 1.0
    entries.append(check_entry(
        "AUD-02", "arXiv:2605.27319v2", "Main text p. 7 Eq. (4) (Delta_w/w_cav vs w_UP/w_cav at eta=0.40)",
        ratio_UP_over_wc, delta_w_over_wc, 0.05,
        "Eq. (4) writes Delta_omega/omega_cav = sqrt(4*eta^2+1), conflating w_UP(0)/w_cav (1.281) with the shift (w_UP(0)-w_cav)/w_cav (0.281)."
    ))

    # AUD-03: SI p. 25-26 back-gate conductivity sigma_BG mismatch (Fig S10 vs S11 vs prose)
    entries.append(check_entry(
        "AUD-03a", "arXiv:2605.27319v2", "SI p. 26 Fig. S10 vs prose below Fig. S11 (sigma_BG)",
        1.5, 1.5e-3, 0.05,
        "Prose prints sigma_BG = 1.5 S/m vs Fig. S10 label 1.5e-3 S/m (1000x mismatch; physically corresponds to sheet conductance 1.5 mS, i.e. 667 Ohm/sq)."
    ))
    entries.append(check_entry(
        "AUD-03b", "arXiv:2605.27319v2", "SI p. 26 Fig. S10 vs Fig. S11 legend (sigma_BG)",
        1.5e-3, 1.3e-3, 0.05,
        "Fig. S10 labels middle panel 1.5e-3 S/m while Fig. S11 legend labels it 1.3e-3 S/m (13.3% difference)."
    ))

    # AUD-04: SI p. 25 COMSOL gate-to-cSRR distance vs fabrication stack (33 nm hBN + 140 nm Al2O3)
    d_stack_nm = 33.0 + 140.0
    entries.append(check_entry(
        "AUD-04", "arXiv:2605.27319v2", "SI p. 3 (33 nm hBN + 140 nm Al2O3) vs SI p. 25 COMSOL d=190 nm",
        190.0, d_stack_nm, 0.05,
        "Sum of measured top hBN (33 nm) + Al2O3 (140 nm) is 173 nm vs COMSOL d=190 nm (8.9% / 17 nm difference)."
    ))

    # AUD-05: SI p. 23 Eq. (45) vs Eq. (47) factor-of-pi check against Hagenmuller & Ciuti Eq. (14)
    g_eq47 = (E_C * E_C * W_CAV * G_D * nu_gD / (Arb(4) * Arb.pi() * HBAR * EPS0 * VZ)).sqrt()
    eta_eq47 = float((g_eq47 / W_CAV).mid())
    # Substitute N_L = g_D S / (2 pi l_B^2) into printed Eq. (45):
    # g_45^2 = e^2 * pi * wcav * l_B^2 * (g_D*S/(2*pi*l_B^2)) * nu / (2*hbar*eps0*S*Vz) = e^2*wcav*g_D*nu/(4*hbar*eps0*Vz)
    g_eq45 = (E_C * E_C * W_CAV * G_D * nu_gD / (Arb(4) * HBAR * EPS0 * VZ)).sqrt()
    eta_eq45 = float((g_eq45 / W_CAV).mid())
    entries.append(check_entry(
        "AUD-05a", "arXiv:2605.27319v2", "SI p. 23 Eq. (45) substituted with N_L vs Eq. (47)",
        eta_eq47, eta_eq45, 0.01,
        "Printed Eq. (45) carries an extra factor of pi relative to Eq. (47), inflating eta by sqrt(pi)=1.772x (0.7785 vs 0.4392)."
    ))
    # Cross-check Eq. (47) with Hagenmuller & Ciuti (1111.3550v1) Eq. (11)/(14) at Fabry-Perot Vz = pi*c*sqrt(eps)/wcav
    eps_si = Arb("11.7")
    Vz_fp = Arb.pi() * C_L * eps_si.sqrt() / W_CAV
    eta_from_47 = float(((E_C * E_C * W_CAV * G_D * nu_gD / (Arb(4) * Arb.pi() * HBAR * EPS0 * Vz_fp)).sqrt() / W_CAV).mid())
    eta_hc = float((nu_gD * ALPHA * G_D / (Arb.pi() * eps_si.sqrt())).sqrt().mid())
    entries.append(check_entry(
        "AUD-05b", "arXiv:1111.3550v1", "Eq. (14) vs 2605.27319v2 SI Eq. (47) at Fabry-Perot V_z",
        eta_hc, eta_from_47, 1e-10,
        "Eq. (47) matches Hagenmuller & Ciuti Eq. (14) identically (exact alpha = e^2/(4*pi*eps0*hbar*c) factor)."
    ))

    # AUD-06: Critical density n_c at eta_c = 0.5 (1.3 THz and 500 GHz)
    nc_1p3 = float(((Arb("0.25") * W_CAV**2 * VZ / (ALPHA * C_L * V_F * (Arb.pi() * G_D).sqrt())) ** 2 / Arb("1e16")).mid())
    entries.append(check_entry(
        "AUD-06a", "arXiv:2605.27319v2", "Main text p. 7 n_c at f_cav=1.3 THz, V_z=0.16 mm",
        11.6, nc_1p3, 0.05,
        "Eq. (47) at eta_c=0.5 gives n_c = 11.84e12 cm^-2 (within 2.1% of printed 11.6e12 cm^-2)."
    ))
    nc_0p5 = nc_1p3 * (0.5 / 1.3) ** 2
    entries.append(check_entry(
        "AUD-06b", "arXiv:2605.27319v2", "Main text p. 7 n_c scaled to f_cav=500 GHz",
        1.8, nc_0p5, 0.05,
        "n_c scales as f_cav^2 (with V_z ~ 1/f_cav), giving 1.75e12 cm^-2 vs printed 1.8e12 cm^-2 (within 2.7%)."
    ))

    # AUD-07: SI Fig. S7 capacitor model permittivity check (d=28.7 nm, V_CNP=-0.4595 V)
    d_fit = Arb("28.7e-9")
    vcnp = Arb("-0.4595")
    eps_samples = []
    for n12, vbg in [(4.32, 6.0), (4.89, 7.0), (4.84, -8.0), (5.92, 8.0), (7.05, 9.0)]:
        eps_i = E_C * d_fit * (Arb(str(n12)) * Arb("1e16")) / (EPS0 * abs(Arb(str(vbg)) - vcnp))
        eps_samples.append(float(eps_i.mid()))
    mean_eps = sum(eps_samples) / len(eps_samples)
    entries.append(check_entry(
        "AUD-07", "arXiv:2605.27319v2", "SI Fig. S7 capacitor fit (d_hBN=28.7 nm, V_CNP=-0.4595 V)",
        3.5, mean_eps, 0.05,
        "Implied mean static out-of-plane hBN permittivity across 5 Fig. S9 panels is 3.543 (matches standard eps_z~3.5)."
    ))

    # AUD-08: Chirolli et al. (1207.6924v1) Eq. (14) exact cancellation identity g^2 = kappa * Omega_M
    # Symbolic verification using exact Eq. (12)-(14) definitions
    w_s, OM, Lz, eps_s, sig_u, EF_s, hbar_s = sp.symbols("w_s OM Lz eps_s sig_u EF_s hbar_s", positive=True)
    # In Chirolli: D_M = 4*EF*sig_u/hbar, g = hbar*wc*sqrt(2*sig_u/(eps*w*Lz)), kappa = hbar*D_M/(eps*w*Lz)
    # Check ratio g^2 / (kappa * OM) with OM = hbar*wc^2/EF -> (4*EF*OM/(2*...))
    wc_s = sp.Symbol("wc_s", positive=True)
    # From E_M = hbar*wc*(sqrt(M+1)+sqrt(M))/2, OM = hbar*wc*(sqrt(M+1)-sqrt(M)) => E_M * OM = hbar^2 * wc^2
    # Wait: (sqrt(M+1)+sqrt(M))*(sqrt(M+1)-sqrt(M)) = 1 => 2*E_M*OM = hbar^2 * wc^2!
    # So D_M = 4*E_M*sig_u/hbar = 2*hbar*wc^2*sig_u / OM!
    # Then kappa = hbar * D_M / (eps*w*Lz) = 2*hbar^2*wc^2*sig_u / (OM*eps*w*Lz) = g^2 / OM!!
    M_s = sp.Symbol("M_s", positive=True)
    E_M = hbar_s * wc_s * (sp.sqrt(M_s + 1) + sp.sqrt(M_s)) / 2
    O_M = hbar_s * wc_s * (sp.sqrt(M_s + 1) - sp.sqrt(M_s))
    D_M = 4 * E_M * sig_u / hbar_s
    g_sq = (hbar_s * wc_s) ** 2 * (2 * sig_u / (eps_s * w_s * Lz))
    kap = hbar_s * D_M / (eps_s * w_s * Lz)
    ratio_ch = float(sp.simplify(g_sq / (kap * O_M)))
    entries.append(check_entry(
        "AUD-08", "arXiv:1207.6924v1", "Eq. (14) diamagnetic-paramagnetic sum-rule identity g^2/(kappa*Omega_M)",
        1.0, ratio_ch, 1e-12,
        "Exact identity g^2 = kappa * Omega_M verified via (sqrt(M+1)+sqrt(M))*(sqrt(M+1)-sqrt(M))=1."
    ))

    # AUD-09: Main text T=3 K thermal boundary coth(hbar*wc/(2*kB*T)) vs 1.0
    coth_3k = float(((HBAR * W_CAV / (Arb(2) * KB * Arb("3.0"))).cosh() / (HBAR * W_CAV / (Arb(2) * KB * Arb("3.0"))).sinh()).mid())
    entries.append(check_entry(
        "AUD-09", "arXiv:2605.27319v2", "SI Eq. (61) finite-temperature factor at T=3 K, f_cav=1.3 THz",
        1.0, coth_3k, 1e-6,
        "hbar*w_cav/(2*k_B*T) = 10.398, so coth = 1 + 1.858e-9 (zero thermal shift of Dicke threshold)."
    ))

    # AUD-10: Yahniuk et al. (2510.25443v2) semiclassical CR field B_c = hbar*w*sqrt(pi*n)/(e*v_F)
    # Check printed Fig. 1c: f=1.63 THz, n=2.84e12 cm^-2 -> B_c ~ 2.0 T, B_c/2 ~ 1.0 T
    Bc_yah = float((HBAR * Arb(2) * Arb.pi() * Arb("1.63e12") * (Arb.pi() * Arb("2.84e16")).sqrt() / (E_C * V_F)).mid())
    entries.append(check_entry(
        "AUD-10", "arXiv:2510.25443v2", "Fig. 1c principal Bernstein peak B_c/2 at f=1.63 THz, n=2.84e12 cm^-2",
        1.0, Bc_yah / 2.0, 0.05,
        "Exact Dirac B_c/2 = 1.007 T matches printed ~1 T peak; principal Bernstein mode lies at B_x/2, not B_x."
    ))

    # NOTE: Former flag AUD-11 (SI p. 23, PDF p. 33, between Eqs. (38) and (39)) has been
    # WITHDRAWN upon review: the source states that higher-order form factors F_{n'n} (e.g.
    # nu-1 -> nu+1, nu+2) are "at least of order q_parallel^2 l_B^2", which a leading
    # O(q_parallel^3 l_B^3) term for Delta|N|=3 satisfies. It is not a source discrepancy.
    withdrawn_flags = [
        {
            "id": "AUD-11",
            "source": "arXiv:2605.27319v2",
            "locator": "SI p. 23 (PDF p. 33), prose between Eqs. (38) and (39)",
            "reason": (
                "Withdrawn upon review: the SI states that higher-order form factors F_{n'n} "
                "(e.g., nu-1 -> nu+1, nu+2) are 'at least of order q_parallel^2 l_B^2'. "
                "The exact leading order (q_parallel*l_B)^3 for Delta|N|=3 satisfies this "
                "lower-order bound, so this is not a discrepancy in the source."
            ),
        }
    ]

    # Manual reading only records (strictly separated, zero fabricated booleans)
    manual_entries = [
        {
            "id": "MAN-01",
            "kind": "manual_reading_only",
            "source": "arXiv:2605.27319v2",
            "locator": "Main text p. 4 Fig. 2c inset & SI p. 16-17 Fig. S9",
            "summary": "LP splitting appears symmetrically for electrons (V_BG=+6,+7,+8,+9 V; n=4.32,4.89,5.92,7.05e12) and holes (V_BG=-8 V; n=4.84e12) in both bare and zero-padded FT traces, with no avoided crossing. Crucially, the card source itself already proposes separate, non-coherently overlapping plasmon modes of the asymmetric flake at different momenta (and notes N -> N +/- 2 transitions as another possibility) and states: 'Further discussion of the origin of the splitting is beyond the scope of this work.'",
        },
        {
            "id": "MAN-02",
            "kind": "manual_reading_only",
            "source": "arXiv:2605.27319v2",
            "locator": "Main text p. 2 Fig. 1d & SI p. 10 Fig. S3a",
            "summary": "H-shaped Au cSRR geometry (central gap ~6.03 um × 13.35 um, vertical slots ~3.1 um × 27.3 um) atop an irregular L-notched graphene polygon spanning the 29 um Cr/Pt back-gate strip.",
        },
        {
            "id": "MAN-03",
            "kind": "manual_reading_only",
            "source": "arXiv:2403.19745v1",
            "locator": "Sec. 3 p. 4-6 (Kipp et al., Nature Physics 21, 1926, 2025)",
            "summary": "Demonstrates ballistic monolayer graphene 2D plasmons in hBN/graphite self-cavities with Q ~ 5.7 +/- 0.1 and uncoupled Dirac scaling nu ~ n^(0.23+/-0.03) (vs ideal n^0.25), supporting finite-size standing-wave magnetoplasmons.",
        },
        {
            "id": "MAN-04",
            "kind": "manual_reading_only",
            "source": "arXiv:2101.08709v1",
            "locator": "Eq. (2) & Fig. 3 (Rajabali et al., Nature Photonics 15, 690, 2021)",
            "summary": "Bound-to-continuum nonlocal coupling in GaAs cSRRs (d_gap=4 um down to 250 nm at 500 GHz) produces UP broadening and low-B LP disappearance, not a sharp LP satellite doublet at B_x.",
        },
        {
            "id": "MAN-05",
            "kind": "manual_reading_only",
            "source": "arXiv:2405.12292v3",
            "locator": "Sec. II.C & Sec. IV (Bacciconi et al., Phys. Rev. X 15, 021027, 2025)",
            "summary": "Shows cavity electric-field gradients couple to quadrupolar excitations (graviton-polaritons in FQH Laughlin liquids); in single-particle IQH Dirac LLs, quadrupolar Delta|N|=2 transitions lie at 2*w_cyc, far from B_x LP.",
        },
        {
            "id": "MAN-06",
            "kind": "manual_reading_only",
            "source": "arXiv:1004.3396v4",
            "locator": "Sec. III.B & Appendix A (Goerbig, Rev. Mod. Phys. 83, 1193, 2011)",
            "summary": "Authoritative reference for Dirac LL density-operator form factors F_{n',n}(q_parallel) and upper-hybrid / linear magnetoplasmons in graphene.",
        },
    ]

    n_calc = len(entries)
    n_flagged = sum(1 for e in entries if e["flagged"])
    report = {
        "schema": "pc-2164-audit/2",
        "checked_by_calculation_count": n_calc,
        "flagged_count": n_flagged,
        "passed_count": n_calc - n_flagged,
        "withdrawn_count": len(withdrawn_flags),
        "manual_reading_only_count": len(manual_entries),
        "checked_by_calculation": entries,
        "withdrawn_flags": withdrawn_flags,
        "manual_reading_only": manual_entries,
    }
    out_dir.mkdir(parents=True, exist_ok=True)
    with open(out_dir / "audit_report.json", "w") as f:
        json.dump(report, f, indent=2)
    print(f"AUDIT_OK calc={n_calc} flagged={n_flagged} passed={n_calc - n_flagged} manual={len(manual_entries)}")


if __name__ == "__main__":
    run_audit(Path(sys.argv[1]) if len(sys.argv) > 1 else Path("data"))
