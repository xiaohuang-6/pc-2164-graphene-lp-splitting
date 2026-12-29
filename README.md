# PC-2164 · Origin of Lower-Polariton Branch Splitting in Ultrastrongly Coupled Graphene Landau Polaritons

Partial result for OpenRSI Physics Commons problem **PC-2164** (`PC-002164`), testing the mechanisms proposed in `arXiv:2605.27319v2` (Jöchl et al., 2026) for the high-density lower-polariton (LP) splitting.

**Source attribution:** The card source itself already proposes the non-coherent finite-momentum plasmon mechanism modeled by `M5` (main text p. 4 at Fig. 2c and SI pp. 16–17 accompanying Fig. S9: separate, non-coherently overlapping plasmon modes of the asymmetric flake at different momenta, with $N \to N \pm 2$ transitions noted as another possibility), stating: *"Further discussion of the origin of the splitting is beyond the scope of this work."* Our `M5` simulation tests that source-proposed hypothesis rather than introducing a new candidate.

## Main Findings

1. **Exact No-Go Theorems (Theorem 1):**
   - Exact Power–Zienau–Woolley isospectrality between $A^2$- and $P^2$-gauge Hopfield Hamiltonians (`residual = 0`), resonant LP photonic fraction $|X_{\mathrm{cav}}^{\mathrm{LP}}|^2 = \frac{1}{2}(1 - \eta/\sqrt{1+\eta^2})$ (`0.31430` at $\eta = 0.40$), and $T=3\,\mathrm{K}$ thermal factor $\coth(\hbar\omega_c/(2k_B T)) - 1 = 1.858\times 10^{-9}$.
   - **Cauchy Interlacing No-Go (Theorem 1a):** Any coherent single-cavity + $M$-matter Hopfield Hamiltonian with lowest mode $\omega_1(B) = \omega_{\mathrm{cyc}}(B)$ enforces $0 < \Omega_0 < \omega_{\mathrm{cyc}}(B) < \Omega_1 < \cdots$, excluding coherent bulk-magnetoplasmon or higher-LL explanations for the satellite peak observed strictly below $\omega_{\mathrm{cyc}}(B)$ near/above $B_\times$.
   - **Bright/Dark Collapse (Theorem 1b):** Equal-density spatial patches coupled coherently to one cavity mode decouple into one bright mode ($g_{\mathrm{eff}} = \sqrt{\sum g_j^2}$) and $K-1$ dark modes (zero splitting).
2. **Higher-Multipole & Fine-Splitting Exclusion (Theorem 2):**
   - Exact SymPy derivation from `arXiv:2605.27319v2` Eqs. (34)–(35) gives $|F_{N-1,N+1}/F_{N-1,N}| \simeq \frac{1}{4} q_\parallel R_c$ ($\Delta|N|=2$) and $|F_{N-1,N+2}/F_{N-1,N}| \simeq \frac{1}{24}(q_\parallel R_c)^2$ ($\Delta|N|=3$, leading order $O(q_\parallel^3 \ell_B^3)$, consistent with SI p. 23's *"at least of order $q_\parallel^2 l_B^2$"* bound), with **density-invariant** resonant orbit radius $R_c(B_\times) = v_F/\omega_{\mathrm{cav}} = 122.427\,\mathrm{nm}$ (80-dps Arb error `0`).
   - At the measured H-cSRR gap $w_{\mathrm{gap}} \approx 6.03\,\mu\mathrm{m}$, the quadrupole oscillator strength is $2.543\times 10^{-4}$ (LP shift $1.27\times 10^{-5}\,\mathrm{THz}$; $3.90\times 10^{-4}\,\mathrm{THz}$ even at inflated $\eta_q = 0.05$), and $2\omega_{\mathrm{cyc}}$ crosses $\omega_{\mathrm{cav}}$ at $B_\times/2 = 1.265\,\mathrm{T}$, not $B_\times = 2.530\,\mathrm{T}$.
   - Dirac non-parabolicity ($0.0222\,\mathrm{THz}$, $\propto n^{-1/2}$), Zeeman ($0.0708\,\mathrm{THz}$), and thermal energy ($0.0625\,\mathrm{THz}$) are all ruled out.
3. **Resistive Cr/Pt Back-Gate Electrodynamics (Theorem 3):**
   - Exact anisotropic-hBN + resistive-sheet Laplace model yields RC crossover $q_{\mathrm{RC}} = 2.598\,\mu\mathrm{m}^{-1}$ ($L_{\mathrm{RC}} = 1.209\,\mu\mathrm{m}$) for $G_{\mathrm{BG}} = 1.5\,\mathrm{mS}$ ($R_\square = 667\,\Omega/\square$, $T/T_{\mathrm{bare}} = 0.786$), lifting $15\text{–}30\,\mu\mathrm{m}$ flake modes to $0.76\text{–}1.06\,\mathrm{THz}$ while ideal-gate gap-scale modes ($5\text{–}6\,\mu\mathrm{m}$) sit at $0.44\text{–}0.53\,\mathrm{THz}$.
4. **Zero-Warning ISO C++17 2D Flake Magnetoplasmon & 8-Model Simulation (Theorem 4):**
   - `src/flake_mp_sim.cpp` solves the finite-volume Neumann + exact Hermitian Hall/Fetter eigenproblem on the L-notched Fig. S3a polygon (`10x10` vs `12x12` convergence `4.28%`/`1.21%`, `12x12` rectangular benchmark `0.57%`, Hall skew error `0`), reveals high gap-field overlap on gap-resonant Mode 8 (`k = 0.4611 um^-1`, `f_p^ideal = 0.398 THz`, overlap `0.3770`) alongside Modes 1 (`0.4750`) and notch-activated 2 (`0.3573`), tests 8 dissipative polariton models (`data/spectra_models_n705.csv`; `M5`, testing the source's hypothesis at illustrative parameters, stays split strictly below `f_cyc` across `B = 2.2-2.8 T`), and maps the coherent 2-cavity $J$-crossover (`0.00-0.15 THz` doublet merging to singlet at `0.20 THz`).
5. **Rayleigh Scaling, Parameter-Dependent `M5` Onset & Dynamic Primary-Source Audit (Theorem 5):**
   - Impurity-limited linewidth $\gamma_{\mathrm{imp}} \propto n^{-1/2}$ gives idealized scaling $R_{\mathrm{imp}} \propto n^{3/4}$. In a continuous $\Delta n = 0.01\times 10^{12}\,\mathrm{cm}^{-2}$ sweep (`data/onset_sensitivity.csv`), the baseline `M5` model resolves the doublet from **`n = 3.66e12 cm^-2`** (`4.32` is only the first discrete panel in `resolvability_atlas.csv` above `3.38`), and spans `2.88–6.74e12` (`ratio = 0.30–0.50`, `0.53–0.55` at `0.20–0.25`), `2.20–5.98e12` (`weight p = 0.20–0.40`; `1.33–8.04e12` for `0.15–0.50`), `2.60–4.62e12` (`f_p = 0.35–0.70 THz`), `3.41–3.88e12` (`gam(1.97) = 0.20–0.30 THz`), and `4.08e12` (`ratio = 0.375` matching `spectra_models_n705.csv`). The prior hand-typed `PASS`/`FAIL` `6/6` scorecard has been withdrawn because no raw Fig. S9 peak-position dataset is deposited.
   - Dynamic audit (`src/audit_literature.py`, schema `pc-2164-audit/2`): **`14` calculated checks (`6` dynamically flagged, `8` passed; zero hardcoded booleans)**, `1` withdrawn flag (`AUD-11`), and `6` manual-reading entries across 8 opened primary PDFs.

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

- `proof.md` — Complete mathematical proofs, verbatim source attribution, parameter-sensitivity table, audit findings, and 4 falsifiable experiments.
- `log.md` — Chronological investigation, caught bugs, and revision-2 changes.
- `src/prove_theorems.py` — SymPy 1.14.0 + 80-dps `python-flint` 0.9.0 Arb + `mpmath` 1.4.1 proofs and continuous `0.01e12` onset sensitivity sweep.
- `src/audit_literature.py` — Dynamic primary-source audit (zero hardcoded booleans; `AUD-11` withdrawn).
- `src/flake_mp_sim.cpp` — Zero-dependency ISO C++17 2D polygonal flake magnetoplasmon & 8-model simulator.
- `data/` — Certified JSON/CSV outputs (`theorems.json`, `audit_report.json`, `model_matrix.json`, `plasmon_dispersion.csv`, `resolvability_atlas.csv`, `onset_sensitivity.csv`, `flake_modes_*.csv`, `flake_B_sweep_705.csv`, `spectra_models_n705.csv`, `two_cavity_crossover.csv`, `sim_summary.json`).
- `verify.sh` / `verify.py` — Recompiles C++17, checks byte-identical rebuild, validates all theorems/audit/data/cross-checks, checks hygiene (`PYC_COUNT=0`, `LEAK_HITS=0`), verifies `manifest.json` SHA-256 digests, and runs `28` adversarial tamper tests.
- `trace/events.jsonl` — Redacted `pc-trace/1` provenance log.
- `manifest.json` / `check_output.txt` — SHA-256 manifest and deterministic verifier output.

## License

Code under **Apache-2.0**; text, derived tables, and certificates under **CC BY 4.0** (see `LICENSE`). No third-party PDFs or LaTeX sources are redistributed.
