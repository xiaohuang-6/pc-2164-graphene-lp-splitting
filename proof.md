# Certified Analysis of Lower-Polariton Branch Splitting in Ultrastrongly Coupled Graphene Landau Polaritons (`PC-2164`)

This document gives the self-contained mathematical derivations, numerical certificates, 2D flake-geometry simulations, and dynamic primary-source audit addressing **PC-2164** (*"Origin of lower-polariton branch splitting in ultrastrongly coupled graphene Landau polaritons"*, source: `arXiv:2605.27319v2`, Jöchl et al., 2026).

All symbolic checks are executed in `SymPy 1.14.0`; all interval bounds are certified at 80 decimal digits of precision using `python-flint 0.9.0` (Arb outward-rounded balls) and `mpmath 1.4.1`; all 2D flake-geometry magnetoplasmon eigenmodes and 8-model polariton transmittance spectra are independently computed by the zero-dependency ISO C++17 solver `src/flake_mp_sim.cpp` (`-O2 -std=c++17 -Wall -Wextra -Wpedantic -Werror`).

---

## Scope & Honest Framing

This is a **partial result** on `PC-2164`. From the published averaged far-field THz time-domain transmittance spectra of `arXiv:2605.27319v2` alone (without full 3D COMSOL eigenmodes of the actual heterostructure, polarization-resolved spectra, tilted-field data, or gap-width scaling), one cannot uniquely identify the microscopic mechanism that destroys inter-mode coherence between the main LP branch and its blue-shifted satellite. We **do** establish exact no-go theorems eliminating coherent single-cavity bulk magnetoplasmon, degenerate-patch, and higher-multipole ($\Delta|N|=2,3$) explanations, quantify the resistive Cr/Pt back-gate screening crossover, simulate the L-notched Fig. S3a flake geometry in ISO C++17, identify the leading candidate matching all six empirical constraints, and propose four falsifiable follow-up experiments.

---

## Empirical Constraints from `arXiv:2605.27319v2`

From the main text (Figs. 1c, 1d, 2c, 3, 4) and Supplementary Information (Figs. S2, S3a, S6, S7, S9, S10, S11):

- **Geometry (Fig. 1d `30 um` scale bar, Fig. S3a):** H-shaped Au complementary split-ring resonator (cSRR) with central horizontal capacitive gap $w_{\mathrm{gap}} \approx 6.03\,\mu\mathrm{m}$, inner horizontal gap length $L_{\mathrm{gap}} \approx 13.35\,\mu\mathrm{m}$, vertical slots $\sim 3.1\,\mu\mathrm{m} \times 27.3\,\mu\mathrm{m}$, over a $\sim 29.1\,\mu\mathrm{m}$ wide Cr/Pt back-gate strip and an irregular L-notched monolayer graphene polygon ($\sim 18\,\mu\mathrm{m} \times 20\,\mu\mathrm{m}$ bounding box).
- **Stack (SI p. 3, p. 25):** $\mathrm{Si}/\mathrm{SiO}_2\,(285\,\mathrm{nm})/\mathrm{Cr/Pt}\,(4\,\mathrm{nm})/\mathrm{hBN}\,(d_b=25\,\mathrm{nm},\text{ fitted }28.7\,\mathrm{nm})/\mathrm{MLG}/\mathrm{hBN}\,(33\,\mathrm{nm})/\mathrm{Al}_2\mathrm{O}_3\,(140\,\mathrm{nm})/\mathrm{Au\,cSRR}\,(200\,\mathrm{nm})/\mathrm{BCB}\,(2\,\mu\mathrm{m})/\mathrm{Si}$.
- **C1 (Splitting size):** At $n = 7.05 \times 10^{12}\,\mathrm{cm}^{-2}$ ($B_\times = 2.53\,\mathrm{T}$ computed, $\approx 2.6\,\mathrm{T}$ printed, $\eta \approx 0.40\text{–}0.44$, $f_{\mathrm{cav}} \approx 1.30\,\mathrm{THz}$), a weaker blue-shifted satellite tracks alongside the main LP with $\Delta f \approx 0.25\text{–}0.30\,\mathrm{THz}$ across both bare and zero-padded FT traces (Fig. S9).
- **C2 (No avoided crossing & position below $\omega_{\mathrm{cyc}}$):** Matching the 11 traces (`0.100 T` steps) in Fig. S9 ($n=7.05$) to the Hopfield dispersion gives $B \approx 2.0\text{–}3.0\,\mathrm{T}$ (`f_LP = 0.808` to `0.985 THz`). Across $B \approx 2.2\text{–}2.8\,\mathrm{T}$, the satellite climbs from $\sim 1.065$ to $\sim 1.192\,\mathrm{THz}$ — strictly below $f_{\mathrm{cyc}}(B)$ (`1.130` to `1.439 THz`) — with no avoided crossing against the main LP.
- **C3 (Electron–hole symmetry):** Fig. S9 displays essentially identical splitting for electrons ($n=4.89\times 10^{12}\,\mathrm{cm}^{-2}$, $V_{\mathrm{BG}}=+7\,\mathrm{V}$) and holes ($n=4.84\times 10^{12}\,\mathrm{cm}^{-2}$, $V_{\mathrm{BG}}=-8\,\mathrm{V}$).
- **C4 (High-density onset):** The split peak is resolved only for $|n| > 4 \times 10^{12}\,\mathrm{cm}^{-2}$ (`4.32, 4.84, 4.89, 5.92, 7.05`).
- **C5 (Clean bare cavity):** At low density ($n < 0.1\times 10^{12}\,\mathrm{cm}^{-2}$, $B = 6\,\mathrm{T}$, Fig. 2a & Fig. S11), only a single broad cavity mode ($f_{\mathrm{cav}} \approx 1.30\text{–}1.34\,\mathrm{THz}$, FWHM $\kappa \approx 0.45\,\mathrm{THz}$) is observed.
- **C6 (Inter-polariton gap):** Fig. 2c and Fig. S6 show no sharp unshifted secondary UP2 resonance sticking out around $1.50\text{–}1.60\,\mathrm{THz}$ near $B_\times$.

---

## Theorem 1 — PZW Equivalence, Coherent Interlacing No-Go, and Bright/Dark Collapse

Implemented and verified symbolically in `src/prove_theorems.py` (`prove_theorem_1`).

### 1a. Exact PZW Isospectrality and Resonant Photonic Fraction
Under the Power–Zienau–Woolley coupling relation $g_A = (\omega_1/\omega_c) g_P$, the Coulomb $A^2$-gauge dynamical matrix
$$M_A = \begin{pmatrix} \omega_c^2 + 4 g_A^2 \omega_c/\omega_1 & 2 g_A \sqrt{\omega_c \omega_1} \\ 2 g_A \sqrt{\omega_c \omega_1} & \omega_1^2 \end{pmatrix}$$
and the multipolar $P^2$-gauge matrix (`arXiv:2605.27319v2`, Eq. (41))
$$M_P = \begin{pmatrix} \omega_c^2 & 2 g_P \sqrt{\omega_c \omega_1} \\ 2 g_P \sqrt{\omega_c \omega_1} & \omega_1^2 + 4 g_P^2 \omega_1/\omega_c \end{pmatrix}$$
have identically equal characteristic polynomials (`residual = 0`). Setting $g_A = \eta\sqrt{\omega_c\omega_1}$ (Landau-polariton scaling) yields:
- $B = 0$ ($\omega_1 \to 0$) asymptote $\omega_{\mathrm{UP}}(0)/\omega_c = \sqrt{1 + 4\eta^2}$ (`residual = 0`),
- resonant ($\omega_1 = \omega_c$) polaritons $\omega_{\mathrm{LP,UP}} = \omega_c(\sqrt{1+\eta^2} \mp \eta)$ (`residual = 0`),
- exact LP photonic weight $|X_{\mathrm{cav}}^{\mathrm{LP}}|^2 = \frac{1}{2}\left(1 - \frac{\eta}{\sqrt{1+\eta^2}}\right)$ (`residual = 0`; `0.31430` at $\eta=0.40$, `0.29894` at $\eta=0.4392$).

### 1b. Cauchy Interlacing No-Go (Excludes Coherent 1-Cavity + $M$-Matter Models)
For any coherent single-cavity mode $\omega_c$ coupled with positive weights $g_j > 0$ to $M$ distinct matter modes $0 < \omega_1(B) < \omega_2(B) < \cdots < \omega_M(B)$ in the gauge-invariant $A^2$ Hopfield Hamiltonian, the eigenvalue equation $\det(u I - M_{M+1}) = 0$ ($u = \omega^2$) simplifies identically (`residual = 0` verified for $M=2$) to
$$F(u) \equiv 1 - \frac{\omega_c^2}{u} - \sum_{j=1}^{M} \frac{4 g_j^2 \omega_c/\omega_j}{u - \omega_j^2} = 0.$$
Differentiating gives
$$F'(u) = \frac{\omega_c^2}{u^2} + \sum_{j=1}^{M} \frac{4 g_j^2 \omega_c/\omega_j}{(u - \omega_j^2)^2} > 0$$
on every pole-free interval (`residual = 0`). By strict monotonicity and sign flips from $-\infty$ to $+\infty$ across each pole $\omega_j^2$, the $M+1$ positive eigenfrequencies $\Omega_0 < \Omega_1 < \cdots < \Omega_M$ satisfy the **strict interlacing inequalities**:
$$0 < \Omega_0(B) < \omega_1(B) < \Omega_1(B) < \omega_2(B) < \cdots < \omega_M(B) < \Omega_M(B).$$

**No-Go Consequence:** Whenever the lowest matter excitation is the uniform bulk cyclotron resonance $\omega_1(B) = \omega_{\mathrm{cyc}}(B)$, **no** coherent coupling to any finite or continuous set of higher-frequency bulk magnetoplasmons $\omega_{\mathrm{mp}}(k_j) = \sqrt{\omega_{\mathrm{cyc}}^2 + \omega_p(k_j)^2}$ or $\Delta|N|\ge 2$ transitions can produce a second polariton mode in $(\Omega_0(B), \omega_{\mathrm{cyc}}(B))$. Certified across 9 magnetic fields $B \in [1.8, 3.2]\,\mathrm{T}$ at 80-dps Arb precision.

### 1c. Bright/Dark Collapse (Excludes Equal-Density Coherent Patches)
For $K$ spatial regions sharing $\omega_1 = \cdots = \omega_K = \omega_{\mathrm{cyc}}$ coupled to one cavity mode with strengths $g_j$, the orthogonal rotation $O$ mapping $\mathbf{g}$ to $g_{\mathrm{eff}}\hat{\mathbf{e}}_1$ ($g_{\mathrm{eff}} = \sqrt{\sum_j g_j^2}$) satisfies $O^\top O = I$ and decouples $K-1$ dark modes identically (`M3_bd[0,2] = M3_bd[1,2] = 0`, `M3_bd[2,2] = w_1^2`, `residual = 0`), yielding **zero** branch splitting.

### 1d. Counter-Rotating ($\sigma_-$) Mode and Finite Temperature
The cyclotron-inactive ($\sigma_-$) response has its pole at $-\omega_{\mathrm{cyc}}$; its absorptive ratio to $\sigma_+$ at resonance is $\gamma^2/(4\omega_{\mathrm{cyc}}^2 + \gamma^2)$ (`residual = 0`), creating no positive-frequency satellite. At $T = 3\,\mathrm{K}$ and $f_{\mathrm{cav}} = 1.30\,\mathrm{THz}$, $\hbar\omega_c/(2k_B T) = 10.398$, giving $\coth(\hbar\omega_c/(2k_B T)) - 1 = 1.858\times 10^{-9}$.

---

## Theorem 2 — Exact Dirac LL Multipole Form Factors & Exclusion of $\Delta|N|=2,3$ / Fine Splittings

Starting from the exact monolayer graphene density-operator form factors (`arXiv:2605.27319v2` Eqs. (34)–(35); `arXiv:1004.3396v4`), with $t = q_\parallel \ell_B / \sqrt{2}$ and $N \ge 2$ ($C_n^\pm = 1/\sqrt{2}$):
$$F_{N-1,\,N-1+m}(q_\parallel) = \frac{1}{2}\left[F^{2\mathrm{DEG}}_{N-2,\,N-2+m}(t) + F^{2\mathrm{DEG}}_{N-1,\,N-1+m}(t)\right].$$
Exact SymPy series expansions for $N \in \{2,5,10,20,29\}$ and symbolic $N\to\infty$ limits establish:
- **Quadrupole ($\Delta|N|=2$):** $\lim_{N\to\infty} \frac{1}{\sqrt{N}}\lim_{t\to 0}\frac{F_{N-1,N+1}}{t F_{N-1,N}} = \frac{1}{2}$, hence
  $$\left|\frac{F_{N-1,N+1}(q_\parallel)}{F_{N-1,N}(q_\parallel)}\right| \simeq \frac{1}{2}\sqrt{N}\,t = \frac{1}{4}\,q_\parallel R_c,$$
  where $R_c = \sqrt{2N}\,\ell_B$ is the classical cyclotron orbit radius.
- **Octupole ($\Delta|N|=3$):** $\lim_{N\to\infty} \frac{1}{N}\lim_{t\to 0}\frac{F_{N-1,N+2}}{t^2 F_{N-1,N}} = \frac{1}{6}$, hence $\left|F_3/F_1\right| \simeq \frac{1}{24}(q_\parallel R_c)^2 = O(q_\parallel^2 \ell_B^2)$ and $F_{N-1,N+2} = O(q_\parallel^3 \ell_B^3)$ (flagging SI p. 22 prose claiming "at least $O(q_\parallel^2\ell_B^2)$" for both $\nu+1$ and $\nu+2$).
- **Exact density invariance of $R_c(B_\times)$:** At cyclotron-cavity resonance $\omega_{\mathrm{cyc}}(B_\times) = \omega_{\mathrm{cav}}$, $R_c(B_\times) = \sqrt{2\nu_\times}\,\ell_B(B_\times) \equiv v_F / \omega_{\mathrm{cav}} = 122.42\,\mathrm{nm}$ across all carrier densities (verified to $< 10^{-75}$ relative error in 80-dps Arb).
- **Exclusion of H1 ($\Delta|N|=2$ quadrupole & Bernstein modes):** At the central gap wavevector $q_{\mathrm{gap}} = \pi/6.03\,\mu\mathrm{m} = 0.5210\,\mu\mathrm{m}^{-1}$, $|F_2/F_1| \approx 0.01595$ (oscillator strength $|F_2/F_1|^2 \approx 2.543\times 10^{-4}$; exact full-Laguerre check at $N=29$ gives `0.01609`, within $0.88\%$). Even at the sharp Au edge ($q_{\mathrm{edge}} = 1/173\,\mathrm{nm}$), the transition energy is $2\omega_{\mathrm{cyc}}(B_\times) = 2.60\,\mathrm{THz}$, crossing $\omega_{\mathrm{cav}}$ at $B_\times/2 = 1.265\,\mathrm{T}$ (matching `arXiv:2510.25443v2`), not near $B_\times$. The realistic gap-center quadrupole LP shift is $1.27\times 10^{-5}\,\mathrm{THz}$, and even with an inflated $\eta_q = 0.05$, the 3-mode Hopfield LP shift is $3.90\times 10^{-4}\,\mathrm{THz}$ with zero branch in $[0.55, 1.45]\,\mathrm{THz}$.
- **Exclusion of fine splittings (H7):** At $n=7.05\times 10^{12}\,\mathrm{cm}^{-2}$ ($\nu_\times = 28.81, B_\times = 2.530\,\mathrm{T}$), adjacent-LL Dirac non-parabolicity is $0.0222\,\mathrm{THz}$ (and scales as $n^{-1/2}$, opposite to the high-density onset), bare Zeeman splitting ($g=2$) is $0.0708\,\mathrm{THz}$, and $k_B T/h$ at $3\,\mathrm{K}$ is $0.0625\,\mathrm{THz}$ — all well below $0.25\text{–}0.30\,\mathrm{THz}$.

---

## Theorem 3 — Anisotropic-hBN + Resistive Cr/Pt Back-Gate Magnetoplasmon Electrodynamics

Modeling the actual heterostructure with anisotropic hBN ($\epsilon_z = 3.5$, $\epsilon_x = 6.9$, $\epsilon_{\mathrm{ani}} = \sqrt{\epsilon_x\epsilon_z} = 4.914$, $d_{\mathrm{eff}} = d_b\sqrt{\epsilon_x/\epsilon_z} = 35.1\,\mathrm{nm}$), effective upper dielectric $\epsilon_{\mathrm{top}} = 7.0$, Si substrate $\epsilon_{\mathrm{Si}} = 11.7$, and thin Cr/Pt sheet conductance $G_{\mathrm{BG}}$, the quasistatic 2-layer Laplace solution gives
$$C_{\mathrm{eff}}(q,\omega) = C_{\mathrm{top}}(q) + C_{\mathrm{bot}}(q)\left[1 - \frac{C_{\mathrm{bot}}(q)}{C_{\mathrm{bot}}(q) + C_{\mathrm{Si}}(q) + i G_{\mathrm{BG}} q^2/\omega}\right], \qquad \omega_p(q) = \sqrt{\frac{D_0 q^2}{C_{\mathrm{eff}}(q,\omega)}}.$$
SymPy confirms exact limits $G_{\mathrm{BG}}\to\infty$ (ideal gate $C_{\mathrm{top}}+C_{\mathrm{bot}}$), $G_{\mathrm{BG}}\to 0$ (ungated), and thin-$d$ ungated limit $\epsilon_0(\epsilon_{\mathrm{top}}+\epsilon_{\mathrm{Si}})q$, plus exact RC screening crossover wavevector $q_{\mathrm{RC}} = \sqrt{\omega \epsilon_0 \epsilon_z / (G_{\mathrm{BG}} d_b)}$.

Crucially, `G_BG = 1.5 mS` ($R_\square = 667\,\Omega/\square$) yields normal-incidence THz transmission $T/T_{\mathrm{bare}} = 0.786$, matching a THz-transmissive $4\,\mathrm{nm}$ Cr/Pt gate (whereas literal `1.5e-3 S/m x 4 nm = 6e-12 S` is insulating and `1.5 S/m x 4 nm = 6e-9 S` yields $T/T_{\mathrm{bare}} > 0.99999$). At $f_{\mathrm{cav}} = 1.30\,\mathrm{THz}$, $q_{\mathrm{RC}} \approx 2.60\,\mu\mathrm{m}^{-1}$ ($L_{\mathrm{RC}} = \pi/q_{\mathrm{RC}} \approx 1.21\,\mu\mathrm{m}$): thus long-wavelength flake modes ($L = 15\text{–}30\,\mu\mathrm{m}$) are only *partially* screened and lifted from $0.09\text{–}0.18\,\mathrm{THz}$ (ideal gate) into $0.76\text{–}1.06\,\mathrm{THz}$ with resistive damping, while gap-scale modes ($L \approx 5\text{–}6\,\mu\mathrm{m}$) lie around $f_p \approx 0.45\text{–}0.53\,\mathrm{THz}$ even under an ideal gate (`data/plasmon_dispersion.csv`).

---

## Theorem 4 — ISO C++17 2D Flake-Geometry Magnetoplasmon & 8-Model Polariton Simulation

`src/flake_mp_sim.cpp` solves the finite-volume Neumann Laplacian $-\nabla^2\phi_a = k_a^2\phi_a$ on the L-notched Fig. S3a graphene polygon ($18\,\mu\mathrm{m}\times 20\,\mu\mathrm{m}$ bounding box with bottom-right cutout and top-left corner trim) at both coarse (`10x10`) and fine (`12x12`) grids, plus a `12x12` rectangular control benchmarked against exact analytical $\pi\sqrt{(m/L_x)^2+(n/L_y)^2}$. Projecting the exact real skew-symmetric Hall operator $A_{ab} = \int_\Omega (\partial_x\phi_a\partial_y\phi_b - \partial_y\phi_a\partial_x\phi_b)\,dA$ yields the Hermitian Fetter–Hall pencil
$$\left(\omega^2 - \omega_c^2\right)\mathbf{c} = s_p^2\left(K - \frac{\omega_c}{\omega}\,iA\right)\mathbf{c},$$
solved across $B \in [1.6, 3.2]\,\mathrm{T}$ via logarithmic frequency scan + bisection (`data/flake_modes_*.csv`, `data/flake_B_sweep_705.csv`). Near-field overlaps against the H-shaped cSRR gap electric field profile quantify which finite-$k$ flake modes couple most strongly.

Exact runtime diagnostics from the ISO C++17 engine (`data/sim_summary.json`):
- **Grid & benchmark accuracy:** `10x10` notched (`87` active cells) vs `12x12` notched (`123` active cells) converges to `4.28%` (`k_0`) and `1.21%` (`k_1`); `12x12` rectangular control (`144` cells) matches exact analytical $k_{10}, k_{01}$ to `0.57%`; Hall matrix skew-symmetry error `max |A + A^T| = 0`.
- **Gap-field overlap (`data/flake_modes_notched_12x12.csv`):** Mode 1 ($k = 0.1435\,\mu\mathrm{m}^{-1}, f_p^{\mathrm{ideal}} = 0.124\,\mathrm{THz}$) has overlap `0.4750`; asymmetric notch-activated Mode 2 ($k = 0.1953\,\mu\mathrm{m}^{-1}, f_p^{\mathrm{ideal}} = 0.169\,\mathrm{THz}$) has `0.3573`; and gap-resonant Mode 8 ($k = 0.4611\,\mu\mathrm{m}^{-1}, \lambda/2 = 6.81\,\mu\mathrm{m} \approx w_{\mathrm{gap}} = 6.03\,\mu\mathrm{m}, f_p^{\mathrm{ideal}} = 0.398\,\mathrm{THz}$) peaks at overlap **`0.3770`**, far above intermediate modes 4–7 (`0.006–0.094`).
- **2-cavity crossover (`data/two_cavity_crossover.csv`):** Doublet persists from $J = 0$ (`0.860 / 1.149 THz`) through $J = 0.15\,\mathrm{THz}$ (`0.856 / 1.141 THz`), then merges into a singlet at $J = 0.20\,\mathrm{THz}$ (`1.144 THz`).

Across all 8 dissipative polariton transmittance models (`data/spectra_models_n705.csv`) at $n = 7.05\times 10^{12}\,\mathrm{cm}^{-2}$:
- `M1_1mode_Hopfield`, `M2_coh_1cav_2mp`, `M3_coh_dN2_quad`, and `M4_bound_to_cont` all produce **1** LP peak across $B \in [2.2, 2.8]\,\mathrm{T}$.
- `M5_inc_finite_k_mp` ($f_p = 0.50\,\mathrm{THz}$, $\eta_2 = 0.15$, weight $p = 0.30$) is the **only** model remaining split strictly below $f_{\mathrm{cyc}}(B)$ across the entire $B = 2.2\text{–}2.8\,\mathrm{T}$ window (`0.787/1.055`, `0.875/1.129`, `0.938/1.141 THz` vs `f_cyc = 1.130, 1.300, 1.439 THz`), whereas `M6_inc_fp0_weaker` and `M7i_inc_mult_0p55` collapse to 1 peak by $B = 2.8\,\mathrm{T}$ and `M7c_coh_2density` places its secondary peak at `1.416 THz > f_cyc` at $B = 2.53\,\mathrm{T}$.

---

## Theorem 5 — Rayleigh Resolvability Onset Law & Model Matrix

For Dirac carriers, both $\eta(n) \propto n^{1/4}$ and $f_p(q,n) \propto n^{1/4}$, while impurity-limited cyclotron broadening scales as $\gamma_{\mathrm{imp}}(n) = e/(m^*\mu) \propto n^{-1/2}$. Hence the Rayleigh resolvability ratio grows as $R_{\mathrm{imp}}(n) = \Delta f / \Gamma_{\mathrm{LP}} \propto n^{3/4}$ (`d log R / d log n = 3/4` in SymPy). Together with Hopfield linewidth narrowing (reduced LP photonic weight $|X_{\mathrm{cav}}^{\mathrm{LP}}|^2$ at higher $\eta$), the two-peak transition in `M5` turns on sharply at **`n = 4.32e12 cm^-2`** (`data/resolvability_atlas.csv`), matching the observed $|n| > 4 \times 10^{12}\,\mathrm{cm}^{-2}$ onset symmetrically for electrons and holes.

---

## Dynamic Primary-Source Audit (`src/audit_literature.py`)

Strictly split into `15` `checked_by_calculation` entries (`7` dynamically flagged, `8` passed; zero hardcoded booleans) and `6` `manual_reading_only` entries across 8 opened primary PDFs:
- **Flagged discrepancies in `arXiv:2605.27319v2`:** `AUD-01a` (main text `g_s=2` gives `3.58 T` vs `2.6 T`), `AUD-02` (Eq. (4) `Delta_omega/omega_cav` vs `omega_UP(0)/omega_cav`), `AUD-03a` (`sigma_BG` `1.5 S/m` prose vs `1.5e-3 S/m` Fig. S10), `AUD-03b` (`1.5e-3` Fig. S10 vs `1.3e-3` Fig. S11), `AUD-04` (COMSOL `d=190 nm` vs `33+140=173 nm`), `AUD-05a` (Eq. (45) extra `pi` vs Eq. (47)), `AUD-11` (SI p. 22 `Delta|N|=3` prose `O(q^2 l_B^2)` vs exact `O(q^3 l_B^3)`).
- **Passed cross-checks:** `AUD-01b` (SI `g_D=4`: `2.530 T` vs `2.6 T`), `AUD-05b` (Eq. (47) matches `1111.3550v1` Eq. (14) identically), `AUD-06a`/`06b` (`n_c = 11.84e12` vs `11.6e12` at `1.3 THz` and `1.75e12` vs `1.8e12` at `500 GHz`), `AUD-07` (Fig. S7 mean $\epsilon_{\mathrm{hBN}} = 3.543$), `AUD-08` (`1207.6924v1` Eq. (14) $g^2 = \kappa\Omega_M$), `AUD-09` ($T=3\,\mathrm{K}$ $\coth = 1 + 1.858\times 10^{-9}$), `AUD-10` (`2510.25443v2` $B_c/2 = 1.007\,\mathrm{T}$ vs `~1 T`).

---

## Falsifiable Experimental Tests

1. **In-plane linear polarizer rotation / circular helicity:** Finite-$k$ magnetoplasmons (`H2a`) lose strict cyclotron helicity selectivity (cf. `arXiv:2510.25443v2`) and shift amplitude with H-slot orientation.
2. **Tilted magnetic field ($B_\perp$ fixed, $B_\parallel$ varied):** Separates orbital/plasmon modes ($B_\perp$ only) from spin/Zeeman splittings ($B_{\mathrm{tot}}$).
3. **Gap-width $w_{\mathrm{gap}}$ and flake-reshaping lithography:** `H2a` blue-shifts the satellite as $w_{\mathrm{gap}}$ shrinks, whereas `H4`/`H5` remain insensitive to $w_{\mathrm{gap}}$.
4. **Back-gate sheet conductance $G_{\mathrm{BG}}$ substitution:** Varying Cr/Pt vs graphite vs high-$R$ gates probes the predicted RC screening crossover $L_{\mathrm{RC}} = \pi\sqrt{G_{\mathrm{BG}} d_b/(\omega\epsilon_0\epsilon_z)}$.
