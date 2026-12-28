# PC-2164 · Origin of Lower-Polariton Branch Splitting in Ultrastrongly Coupled Graphene Landau Polaritons

Partial result for OpenRSI Physics Commons problem **PC-2164** (`PC-002164`), analyzing the unexplained high-density lower-polariton (LP) splitting observed in `arXiv:2605.27319v2` (Jöchl et al., 2026).

## Main Findings

1. **Exact No-Go Theorems (Theorem 1):**
   - Exact Power–Zienau–Woolley isospectrality between $A^2$- and $P^2$-gauge Hopfield Hamiltonians (`residual = 0`), resonant LP photonic fraction $|X_{\mathrm{cav}}^{\mathrm{LP}}|^2 = \frac{1}{2}(1 - \eta/\sqrt{1+\eta^2})$ (`0.31430` at $\eta = 0.40$), and $T=3\,\mathrm{K}$ thermal factor $\coth(\hbar\omega_c/(2k_B T)) - 1 = 1.858\times 10^{-9}$.
   - **Cauchy Interlacing No-Go (Theorem 1a):** Any coherent single-cavity + $M$-matter Hopfield Hamiltonian with lowest mode $\omega_1(B) = \omega_{\mathrm{cyc}}(B)$ enforces $0 < \Omega_0 < \omega_{\mathrm{cyc}}(B) < \Omega_1 < \cdots$, excluding coherent bulk-magnetoplasmon or higher-LL explanations for the satellite peak observed strictly below $\omega_{\mathrm{cyc}}(B)$ near/above $B_\times$.
   - **Bright/Dark Collapse (Theorem 1b):** Equal-density spatial patches coupled coherently to one cavity mode decouple into one bright mode ($g_{\mathrm{eff}} = \sqrt{\sum g_j^2}$) and $K-1$ dark modes (zero splitting).
2. **Higher-Multipole & Fine-Splitting Exclusion (Theorem 2):**
   - Exact SymPy derivation from `arXiv:2605.27319v2` Eqs. (34)–(35) gives $|F_{N-1,N+1}/F_{N-1,N}| \simeq \frac{1}{4} q_\parallel R_c$ ($\Delta|N|=2$) and $|F_{N-1,N+2}/F_{N-1,N}| \simeq \frac{1}{24}(q_\parallel R_c)^2$ ($\Delta|N|=3$), with **density-invariant** resonant orbit radius $R_c(B_\times) = v_F/\omega_{\mathrm{cav}} = 122.427\,\mathrm{nm}$ (80-dps Arb error `0`).
   - At the measured H-cSRR gap $w_{\mathrm{gap}} \approx 6.03\,\mu\mathrm{m}$, the quadrupole oscillator strength is $2.543\times 10^{-4}$ (LP shift $1.27\times 10^{-5}\,\mathrm{THz}$; $3.90\times 10^{-4}\,\mathrm{THz}$ even at inflated $\eta_q = 0.05$), and $2\omega_{\mathrm{cyc}}$ crosses $\omega_{\mathrm{cav}}$ at $B_\times/2 = 1.265\,\mathrm{T}$, not $B_\times = 2.530\,\mathrm{T}$.
   - Dirac non-parabolicity ($0.0222\,\mathrm{THz}$, $\propto n^{-1/2}$), Zeeman ($0.0708\,\mathrm{THz}$), and thermal energy ($0.0625\,\mathrm{THz}$) are all ruled out.
3. **Resistive Cr/Pt Back-Gate Electrodynamics (Theorem 3):**
   - Exact anisotropic-hBN + resistive-sheet Laplace model yields RC crossover $q_{\mathrm{RC}} = 2.598\,\mu\mathrm{m}^{-1}$ ($L_{\mathrm{RC}} = 1.209\,\mu\mathrm{m}$) for $G_{\mathrm{BG}} = 1.5\,\mathrm{mS}$ ($R_\square = 667\,\Omega/\square$, $T/T_{\mathrm{bare}} = 0.786$), lifting $15\text{–}30\,\mu\mathrm{m}$ flake modes to $0.76\text{–}1.06\,\mathrm{THz}$ while ideal-gate gap-scale modes ($5\text{–}6\,\mu\mathrm{m}$) sit at $0.44\text{–}0.53\,\mathrm{THz}$.
4. **Zero-Warning ISO C++17 2D Flake Magnetoplasmon & 8-Model Simulation (Theorem 4):**
   - `src/flake_mp_sim.cpp` solves the finite-volume Neumann + exact Hermitian Hall/Fetter eigenproblem on the L-notched Fig. S3a polygon (`10x10` vs `12x12` convergence `4.28%`/`1.21%`, `12x12` rectangular benchmark `0.57%`, Hall skew error `0`), reveals high gap-field overlap on gap-resonant Mode 8 (`k = 0.4611 um^-1`, `f_p^ideal = 0.398 THz`, overlap `0.3770`) alongside Modes 1 (`0.4750`) and notch-activated 2 (`0.3573`), simulates all 8 dissipative polariton models (`data/spectra_models_n705.csv`; `M5` uniquely stays split strictly below `f_cyc` across `B = 2.2-2.8 T`), and maps the coherent 2-cavity $J$-crossover (`0.00-0.15 THz` doublet merging to singlet at `0.20 THz`).
5. **Rayleigh Resolvability Onset & Dynamic Primary-Source Audit (Theorem 5):**
   - Impurity-limited linewidth $\gamma_{\mathrm{imp}} \propto n^{-1/2}$ gives $R_{\mathrm{imp}} \propto n^{3/4}$, switching the incoherent finite-$k$ magnetoplasmon model (`M5`, leading candidate passing `6/6` empirical constraints) from 1 to 2 resolved peaks right at **`n = 4.32e12 cm^-2`**.
   - Dynamic audit (`src/audit_literature.py`): `15` calculated checks (`7` dynamically flagged, `8` passed; zero hardcoded booleans) and `6` manual-reading entries across 8 opened primary PDFs.

## Reproducing All Checks

```bash
bash verify.sh --run-tamper
```

Requirements: `g++` (ISO C++17), `python3` (with `sympy`, `python-flint`, `mpmath`), and `PYTHONDONTWRITEBYTECODE=1` (`python3 -O` and `PYTHONOPTIMIZE=1` are intentionally refused with exit code `2`).

To regenerate all data from scratch:

```bash
python3 -B src/prove_theorems.py data
python3 -B src/audit_literature.py data
g++ -O2 -std=c++17 -Wall -Wextra -Wpedantic -Werror src/flake_mp_sim.cpp -o /tmp/flake_mp_sim
/tmp/flake_mp_sim data
```

## Repository Contents

- `proof.md` — Complete mathematical proofs, parameter tables, audit findings, and 4 falsifiable experiments.
- `log.md` — Chronological investigation and caught-bug notes.
- `src/prove_theorems.py` — SymPy 1.14.0 + 80-dps `python-flint` 0.9.0 Arb + `mpmath` 1.4.1 proofs.
- `src/audit_literature.py` — Dynamic primary-source audit (zero hardcoded booleans).
- `src/flake_mp_sim.cpp` — Zero-dependency ISO C++17 2D polygonal flake magnetoplasmon & 8-model simulator.
- `data/` — Certified JSON/CSV outputs (`theorems.json`, `audit_report.json`, `model_matrix.json`, `plasmon_dispersion.csv`, `resolvability_atlas.csv`, `flake_modes_*.csv`, `flake_B_sweep_705.csv`, `spectra_models_n705.csv`, `two_cavity_crossover.csv`, `sim_summary.json`).
- `verify.sh` / `verify.py` — Recompiles C++17, checks byte-identical rebuild, validates all theorems/audit/data/cross-checks, checks hygiene (`PYC_COUNT=0`, `LEAK_HITS=0`), verifies `manifest.json` SHA-256 digests, and runs `26` adversarial tamper tests.
- `trace/events.jsonl` — Redacted `pc-trace/1` provenance log.
- `manifest.json` / `check_output.txt` — SHA-256 manifest and deterministic verifier output.

## License

Code under **Apache-2.0**; text, derived tables, and certificates under **CC BY 4.0** (see `LICENSE`). No third-party PDFs or LaTeX sources are redistributed.
