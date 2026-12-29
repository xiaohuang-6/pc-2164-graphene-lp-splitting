# Certified Analysis of Lower-Polariton Branch Splitting in Ultrastrongly Coupled Graphene Landau Polaritons (`PC-2164`)

This document gives the self-contained mathematical derivations, numerical certificates, 2D flake-geometry simulations, parameter-sensitivity analysis, and dynamic primary-source audit addressing **PC-2164** (*"Origin of lower-polariton branch splitting in ultrastrongly coupled graphene Landau polaritons"*, source: `arXiv:2605.27319v2`, Jöchl et al., 2026).

All symbolic checks are executed in `SymPy 1.14.0`; all interval bounds are certified at 80 decimal digits of precision using `python-flint 0.9.0` (Arb outward-rounded balls) and `mpmath 1.4.1`; all 2D flake-geometry magnetoplasmon eigenmodes and 8-model polariton transmittance spectra are independently computed by the zero-dependency ISO C++17 solver `src/flake_mp_sim.cpp` (`-O2 -std=c++17 -Wall -Wextra -Wpedantic -Werror`).

---

## Scope, Source Attribution & Honest Framing

This is a **partial result** on `PC-2164`. **Crucially, the card source (`arXiv:2605.27319v2`, Jöchl et al., 2026) already proposes the non-coherent finite-momentum plasmon mechanism modeled by `M5`** (and also notes $\Delta N = \pm 2$ quadrupole transitions as another possibility). We quote the relevant passages verbatim:

- **Main text (p. 4, at Fig. 2c, lines 108–112):**
  > "An emergent feature is highlighted in the inset of Figure 2c with increased contrast. The LP appears to be split into two distinct branches close to $B_\times$. This splitting is consistently observed for high graphene carrier densities (Supplementary Figure S9) and could stem from separate plasmonic modes interacting independently with the cavity. Further discussion of the origin of the splitting is beyond the scope of this work."

- **Supplementary Information ("Lower Polariton Splitting", pp. 16–17, accompanying Fig. S9):**
  > "The origin of the splitting might arise from two separate plasmon modes interacting with the cavity mode centered at the same frequency. These distinct plasmon modes can be induced by the asymmetric shape of the graphene flake, as studied in detail in Ref. [5]. The lack of anti-crossing between the two LP modes suggests that their spectra are non-coherently overlapping. An interaction of this form could be explained by the interaction of the respective plasmon modes with the cavity at different momenta of the photonic field. Since the cavity field is dominated by electromagnetic contributions around $k \approx 0$, the low-momentum plasmon couples more strongly than that at finite momentum, leading to a splitting of the two LP branches."
  >
  > "We would like to note, that the inclusion of a high-momentum photonic mode is moreover theorized to weaken the selection rule for dipolar LL transitions from $N \rightarrow N \pm 1$ to allow for quadrupole (and higher order) transitions $N \rightarrow N \pm 2$ [6]. In this case, the same argument for the weaker coupling strength to the electromagnetic field at finite momentum holds as above."

Accordingly, our `M5` comparison (together with the 2D flake-geometry and resistive-gate calculations) is presented as a **quantitative test of the source's already-proposed hypothesis**, **not** as a newly identified candidate mechanism. Simultaneously, Theorem 1b excludes coherent single-cavity coupling **when no matter mode lies below $\omega_{\mathrm{cyc}}(B)$**, Theorem 1c excludes equal-density coherent patches, and Theorem 2 excludes the source's secondary $\Delta|N|=2$ quadrupole possibility at $B_\times$. **Important revision-3 update:** Reconciling `M5` with our own Theorem 3 resistive back-gate dispersion (`G_BG = 1.5 mS`) reveals an explicit quantitative tension — for $L = 6.03, 15, 20\,\mu\mathrm{m}$ ($f_{\mathrm{rg}} = 1.522, 1.060, 0.927\,\mathrm{THz}$), the `M5` second peak moves *above* $f_{\mathrm{cyc}} = 1.130\,\mathrm{THz}$ at $B = 2.2\,\mathrm{T}$ and the doublet onset collapses to $0.55\text{–}2.08\times 10^{12}\,\mathrm{cm}^{-2}$ — reported transparently in Theorem 4 and Theorem 5 below. Likewise, Theorem 1b does **not** exclude coherent models with a matter mode strictly below $f_{\mathrm{cyc}}(B)$ (e.g., from a higher-density patch), which we illustrate explicitly in `data/coherent_sub_fcyc_test.csv`.

From the published averaged far-field THz time-domain transmittance spectra of `arXiv:2605.27319v2` alone — without deposited raw Fig. S9 peak-position tables, full 3D COMSOL eigenmodes of the actual heterostructure, polarization-resolved spectra, tilted-field data, or gap-width scaling — one cannot uniquely identify the microscopic mechanism that destroys inter-mode coherence between the main LP branch and its blue-shifted satellite. Hand-typed `PASS`/`FAIL` scores and the prior `6/6` tally from revision 1 have been **dropped**, and the `M5` doublet onset density is reported as **strongly parameter dependent** (not fixed at $n = 4.32\times 10^{12}\,\mathrm{cm}^{-2}$).

---

## Qualitative Empirical Observations from `arXiv:2605.27319v2`

From the main text (Figs. 1c, 1d, 2c, 3, 4) and Supplementary Information (Figs. S2, S3a, S6, S7, S9, S10, S11). No raw digitized Fig. S9 peak-position table is deposited by the authors, so these serve as qualitative constraints rather than quantitative score targets:

- **Geometry (Fig. 1d `30 um` scale bar, Fig. S3a):** H-shaped Au complementary split-ring resonator (cSRR) with central horizontal capacitive gap $w_{\mathrm{gap}} \approx 6.03\,\mu\mathrm{m}$, inner horizontal gap length $L_{\mathrm{gap}} \approx 13.35\,\mu\mathrm{m}$, vertical slots $\sim 3.1\,\mu\mathrm{m} \times 27.3\,\mu\mathrm{m}$, over a $\sim 29.1\,\mu\mathrm{m}$ wide Cr/Pt back-gate strip and an irregular L-notched monolayer graphene polygon ($\sim 18\,\mu\mathrm{m} \times 20\,\mu\mathrm{m}$ bounding box).
- **Stack (SI p. 3, p. 25):** $\mathrm{Si}/\mathrm{SiO}_2\,(285\,\mathrm{nm})/\mathrm{Cr/Pt}\,(4\,\mathrm{nm})/\mathrm{hBN}\,(d_b=25\,\mathrm{nm},\text{ fitted }28.7\,\mathrm{nm})/\mathrm{MLG}/\mathrm{hBN}\,(33\,\mathrm{nm})/\mathrm{Al}_2\mathrm{O}_3\,(140\,\mathrm{nm})/\mathrm{Au\,cSRR}\,(200\,\mathrm{nm})/\mathrm{BCB}\,(2\,\mu\mathrm{m})/\mathrm{Si}$.
- **Splitting & position below $\omega_{\mathrm{cyc}}$ (Fig. 2c inset, Fig. S9):** At $n = 7.05 \times 10^{12}\,\mathrm{cm}^{-2}$ ($B_\times = 2.53\,\mathrm{T}$ computed, $\approx 2.6\,\mathrm{T}$ printed, $\eta \approx 0.40\text{–}0.44$, $f_{\mathrm{cav}} \approx 1.30\,\mathrm{THz}$), a weaker blue-shifted satellite tracks alongside the main LP ($\Delta f \sim 0.25\text{–}0.30\,\mathrm{THz}$ visually across bare and zero-padded FT traces) with no avoided crossing against the main LP. Matching the 11 traces (`0.100 T` steps) in Fig. S9 ($n=7.05$) to the Hopfield dispersion gives $B \approx 2.0\text{–}3.0\,\mathrm{T}$ (`f_LP = 0.808` to `0.985 THz`); across $B \approx 2.2\text{–}2.8\,\mathrm{T}$, the satellite lies roughly around $1.065\text{–}1.192\,\mathrm{THz}$, strictly below $f_{\mathrm{cyc}}(B)$ (`1.130` to `1.439 THz`).
- **Electron–hole symmetry & high-density panels (Fig. S2, Fig. S9):** Splitting is visible symmetrically for electrons ($n=4.89\times 10^{12}\,\mathrm{cm}^{-2}$, $V_{\mathrm{BG}}=+7\,\mathrm{V}$) and holes ($n=4.84\times 10^{12}\,\mathrm{cm}^{-2}$, $V_{\mathrm{BG}}=-8\,\mathrm{V}$) across the five high-density panels $|n| > 4 \times 10^{12}\,\mathrm{cm}^{-2}$ (`4.32, 4.84, 4.89, 5.92, 7.05`). Note that `3.38` is the highest measured panel below `4.32`.
- **Clean bare cavity & inter-polariton gap (Fig. 2a, Fig. S6, Fig. S11):** At low density ($n < 0.1\times 10^{12}\,\mathrm{cm}^{-2}$, $B = 6\,\mathrm{T}$), only a single broad cavity mode ($f_{\mathrm{cav}} \approx 1.30\text{–}1.34\,\mathrm{THz}$, FWHM $\kappa \approx 0.45\,\mathrm{THz}$) is observed, and Fig. 2c / Fig. S6 show no sharp unshifted secondary UP2 peak around $1.50\text{–}1.60\,\mathrm{THz}$ near $B_\times$.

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

### 1b. Cauchy Interlacing No-Go (Coherent 1-Cavity + $M$-Matter Models with No Matter Mode Below $\omega_{\mathrm{cyc}}$)
For any coherent single-cavity mode $\omega_c$ coupled with positive weights $g_j > 0$ to $M$ distinct matter modes $0 < \omega_1(B) < \omega_2(B) < \cdots < \omega_M(B)$ in the gauge-invariant $A^2$ Hopfield Hamiltonian, the eigenvalue equation $\det(u I - M_{M+1}) = 0$ ($u = \omega^2$) simplifies identically (`residual = 0` verified for $M=2$) to
$$F(u) \equiv 1 - \frac{\omega_c^2}{u} - \sum_{j=1}^{M} \frac{4 g_j^2 \omega_c/\omega_j}{u - \omega_j^2} = 0.$$
Differentiating gives
$$F'(u) = \frac{\omega_c^2}{u^2} + \sum_{j=1}^{M} \frac{4 g_j^2 \omega_c/\omega_j}{(u - \omega_j^2)^2} > 0$$
on every pole-free interval (`residual = 0`). By strict monotonicity and sign flips from $-\infty$ to $+\infty$ across each pole $\omega_j^2$, the $M+1$ positive eigenfrequencies $\Omega_0 < \Omega_1 < \cdots < \Omega_M$ satisfy the **strict interlacing inequalities**:
$$0 < \Omega_0(B) < \omega_1(B) < \Omega_1(B) < \omega_2(B) < \cdots < \omega_M(B) < \Omega_M(B).$$

**Scoped No-Go Consequence:** **Provided no matter mode lies below $\omega_{\mathrm{cyc}}(B)$** (i.e., $\omega_1(B) \ge \omega_{\mathrm{cyc}}(B)$), **no** coherent single-cavity coupling to any finite or continuous set of higher-frequency bulk magnetoplasmons $\omega_{\mathrm{mp}}(k_j) = \sqrt{\omega_{\mathrm{cyc}}^2 + \omega_p(k_j)^2}$ or $\Delta|N|\ge 2$ transitions can produce a second polariton mode in $(\Omega_0(B), \omega_{\mathrm{cyc}}(B))$. Certified across 9 magnetic fields $B \in [1.8, 3.2]\,\mathrm{T}$ at 80-dps Arb precision.

**Counterexample / Boundary of the No-Go — Coherent Sub-$f_{\mathrm{cyc}}$ Mode (`data/coherent_sub_fcyc_test.csv`, illustration only, NOT a fit to Fig. S9):** The no-go does **not** exclude coherent single-cavity models containing a matter mode strictly below $f_{\mathrm{cyc}}(B)$ — for example, a higher-density region ($n_{\mathrm{patch}} > n$, giving $\omega_{\mathrm{sub}} = \omega_{\mathrm{cyc}}\sqrt{n/n_{\mathrm{patch}}} < \omega_{\mathrm{cyc}}$, which Theorem 1c's equal-density collapse does not cover). By the same interlacing theorem, adding a coherent mode at $f_{\mathrm{sub}} = 0.75\,f_{\mathrm{cyc}}$ (corresponding to $n_{\mathrm{patch}} = n/0.75^2 = 1.778\,n$) to `M1` (`f_cav = 1.30`, `eta1 = 0.40`, `kappa = 0.45`, `gam = 0.132 THz`) guarantees $\Omega_1 \in (0.75\,f_{\mathrm{cyc}}, f_{\mathrm{cyc}})$ and produces **2 LP peaks strictly below $f_{\mathrm{cyc}}$** across all 8 tested fields $B \in [1.8, 3.0]\,\mathrm{T}$. Specifically, at $B = 2.53\,\mathrm{T}$ ($f_{\mathrm{sub}} = 0.975\,\mathrm{THz}$, $f_{\mathrm{cyc}} = 1.300\,\mathrm{THz}$):
- with normalized coupling $\eta_{\mathrm{sub}} = 0.15$ ($g_{\mathrm{sub}} = 0.15\sqrt{f_{\mathrm{cav}} f_{\mathrm{sub}}} = 0.16887\,\mathrm{THz}$): exact eigenvalues $\Omega = (0.811, 1.038, 1.957)\,\mathrm{THz}$, transmittance peaks **`0.799 / 1.045 THz`** (`peak2 < f_cyc`);
- with constant coupling $g_{\mathrm{sub}} = 0.150\,\mathrm{THz}$: exact eigenvalues $\Omega = (0.822, 1.029, 1.949)\,\mathrm{THz}$, transmittance peaks **`0.809 / 1.034 THz`** (`peak2 < f_cyc`).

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
- **Octupole ($\Delta|N|=3$):** $\lim_{N\to\infty} \frac{1}{N}\lim_{t\to 0}\frac{F_{N-1,N+2}}{t^2 F_{N-1,N}} = \frac{1}{6}$, hence $\left|F_3/F_1\right| \simeq \frac{1}{24}(q_\parallel R_c)^2 = O(q_\parallel^2 \ell_B^2)$ and $F_{N-1,N+2} = O(q_\parallel^3 \ell_B^3)$. **Consistency with source SI p. 23 (PDF p. 33):** between Eqs. (38) and (39), `arXiv:2605.27319v2` states: *"For all other higher order transitions with $n' \in N_{\mathrm{unocc}}$ and $n \in N_{\mathrm{occ}}$, e.g., for transition from $\nu - 1$ to $\nu + 1$, $\nu + 2$ etc, we find that $F_{n'n}$ is at least of order $q_\parallel^2 l_B^2$."* A leading $O(q_\parallel^3 \ell_B^3)$ term for $\Delta|N|=3$ satisfies that lower-order bound, so former audit flag `AUD-11` has been **withdrawn** (not a source discrepancy).
- **Exact density invariance of $R_c(B_\times)$:** At cyclotron-cavity resonance $\omega_{\mathrm{cyc}}(B_\times) = \omega_{\mathrm{cav}}$, $R_c(B_\times) = \sqrt{2\nu_\times}\,\ell_B(B_\times) \equiv v_F / \omega_{\mathrm{cav}} = 122.427\,\mathrm{nm}$ across all carrier densities (verified to $< 10^{-75}$ relative error in 80-dps Arb).
- **Exclusion of H1 ($\Delta|N|=2$ quadrupole & Bernstein modes, secondary possibility noted in SI p. 17):** At the central gap wavevector $q_{\mathrm{gap}} = \pi/6.03\,\mu\mathrm{m} = 0.5210\,\mu\mathrm{m}^{-1}$, $|F_2/F_1| \approx 0.01595$ (oscillator strength $|F_2/F_1|^2 \approx 2.543\times 10^{-4}$; `3.698e-4` at $5.0\,\mu\mathrm{m}$; exact full-Laguerre check at $N=29$ gives `0.01609`, within $0.88\%$). Even at the sharp Au edge ($q_{\mathrm{edge}} = 1/173\,\mathrm{nm}$), the transition energy is $2\omega_{\mathrm{cyc}}(B_\times) = 2.60\,\mathrm{THz}$, crossing $\omega_{\mathrm{cav}}$ at $B_\times/2 = 1.265\,\mathrm{T}$ (matching `arXiv:2510.25443v2`), not near $B_\times$. The realistic gap-center quadrupole LP shift is $1.27\times 10^{-5}\,\mathrm{THz}$, and even with an inflated $\eta_q = 0.05$, the 3-mode Hopfield LP shift is $3.90\times 10^{-4}\,\mathrm{THz}$ with zero branch in $[0.55, 1.45]\,\mathrm{THz}$.
- **Exclusion of fine splittings (H7):** At $n=7.05\times 10^{12}\,\mathrm{cm}^{-2}$ ($\nu_\times = 28.81, B_\times = 2.530\,\mathrm{T}$), adjacent-LL Dirac non-parabolicity is $0.0222\,\mathrm{THz}$ (and scales as $n^{-1/2}$, opposite to the high-density onset), bare Zeeman splitting ($g=2$) is $0.0708\,\mathrm{THz}$, and $k_B T/h$ at $3\,\mathrm{K}$ is $0.0625\,\mathrm{THz}$ — all well below $0.25\text{–}0.30\,\mathrm{THz}$.

---

## Theorem 3 — Anisotropic-hBN + Resistive Cr/Pt Back-Gate Magnetoplasmon Electrodynamics

Modeling the actual heterostructure with anisotropic hBN ($\epsilon_z = 3.5$, $\epsilon_x = 6.9$, $\epsilon_{\mathrm{ani}} = \sqrt{\epsilon_x\epsilon_z} = 4.914$, $d_{\mathrm{eff}} = d_b\sqrt{\epsilon_x/\epsilon_z} = 35.1\,\mathrm{nm}$), effective upper dielectric $\epsilon_{\mathrm{top}} = 7.0$, Si substrate $\epsilon_{\mathrm{Si}} = 11.7$, and thin Cr/Pt sheet conductance $G_{\mathrm{BG}}$, the quasistatic 2-layer Laplace solution gives
$$C_{\mathrm{eff}}(q,\omega) = C_{\mathrm{top}}(q) + C_{\mathrm{bot}}(q)\left[1 - \frac{C_{\mathrm{bot}}(q)}{C_{\mathrm{bot}}(q) + C_{\mathrm{Si}}(q) + i G_{\mathrm{BG}} q^2/\omega}\right], \qquad \omega_p(q) = \sqrt{\frac{D_0 q^2}{C_{\mathrm{eff}}(q,\omega)}}.$$
SymPy confirms exact limits $G_{\mathrm{BG}}\to\infty$ (ideal gate $C_{\mathrm{top}}+C_{\mathrm{bot}}$), $G_{\mathrm{BG}}\to 0$ (ungated), and thin-$d$ ungated limit $\epsilon_0(\epsilon_{\mathrm{top}}+\epsilon_{\mathrm{Si}})q$, plus exact RC screening crossover wavevector $q_{\mathrm{RC}} = \sqrt{\omega \epsilon_0 \epsilon_z / (G_{\mathrm{BG}} d_b)}$.

Crucially, `G_BG = 1.5 mS` ($R_\square = 667\,\Omega/\square$) yields normal-incidence THz transmission $T/T_{\mathrm{bare}} = 0.786$, matching a THz-transmissive $4\,\mathrm{nm}$ Cr/Pt gate (whereas literal `1.5e-3 S/m x 4 nm = 6e-12 S` is insulating and `1.5 S/m x 4 nm = 6e-9 S` yields $T/T_{\mathrm{bare}} > 0.99999$). At $f_{\mathrm{cav}} = 1.30\,\mathrm{THz}$, $q_{\mathrm{RC}} \approx 2.60\,\mu\mathrm{m}^{-1}$ ($L_{\mathrm{RC}} = \pi/q_{\mathrm{RC}} \approx 1.21\,\mu\mathrm{m}$): thus long-wavelength flake modes ($L = 15\text{–}30\,\mu\mathrm{m}$) are only *partially* screened and lifted from $0.09\text{–}0.18\,\mathrm{THz}$ (ideal gate) into $0.76\text{–}1.06\,\mathrm{THz}$ with resistive damping, while gap-scale modes ($L = 6.03\,\mu\mathrm{m}$) lift from $0.444\,\mathrm{THz}$ (ideal gate) to $1.522\,\mathrm{THz}$ (`f_rg_im = -0.421 THz`, `data/plasmon_dispersion.csv`).

**Sheet conductance needed to recover $f_{\mathrm{rg,re}} = 0.50\,\mathrm{THz}$ (`theorems.json`):** Bringing `f_rg_re` at $n = 7.05\times 10^{12}\,\mathrm{cm}^{-2}$ back down to the legacy `M5` value of `0.50 THz` would require **`G_BG = 31.99 mS`** ($R_\square = 31.3\,\Omega/\square$, normal-incidence **`T/T_bare = 0.072`**) for $L = 6.03\,\mu\mathrm{m}$, or **`G_BG = 17.56–17.79 mS`** ($R_\square \approx 56\text{–}57\,\Omega/\square$, **`T/T_bare = 0.158–0.161`**) for $L = 15\text{–}30\,\mu\mathrm{m}$. That strong THz attenuation conflicts with a THz-transmissive gate, so an ideal-gate back-plane cannot be invoked without additional justification (e.g., local screening directly beneath the thick Au cSRR metal arms where `f_dg = 0.40 THz` at `6.03 um`, which does not cover the open capacitive gap).

---

## Theorem 4 — ISO C++17 2D Flake-Geometry Magnetoplasmon & 8-Model Test of Source-Proposed Hypothesis

`src/flake_mp_sim.cpp` solves the finite-volume Neumann Laplacian $-\nabla^2\phi_a = k_a^2\phi_a$ on the L-notched Fig. S3a graphene polygon ($18\,\mu\mathrm{m}\times 20\,\mu\mathrm{m}$ bounding box with bottom-right cutout and top-left corner trim) at both coarse (`10x10`) and fine (`12x12`) grids, plus a `12x12` rectangular control benchmarked against exact analytical $\pi\sqrt{(m/L_x)^2+(n/L_y)^2}$. Projecting the exact real skew-symmetric Hall operator $A_{ab} = \int_\Omega (\partial_x\phi_a\partial_y\phi_b - \partial_y\phi_a\partial_x\phi_b)\,dA$ yields the Hermitian Fetter–Hall pencil
$$\left(\omega^2 - \omega_c^2\right)\mathbf{c} = s_p^2\left(K - \frac{\omega_c}{\omega}\,iA\right)\mathbf{c},$$
solved across $B \in [1.6, 3.2]\,\mathrm{T}$ via logarithmic frequency scan + bisection (`data/flake_modes_*.csv`, `data/flake_B_sweep_705.csv`). Near-field overlaps against the H-shaped cSRR gap electric field profile quantify which finite-$k$ flake modes couple most strongly.

Exact runtime diagnostics from the ISO C++17 engine (`data/sim_summary.json`):
- **Grid & benchmark accuracy:** `10x10` notched (`87` active cells) vs `12x12` notched (`123` active cells) converges to `4.28%` (`k_0`) and `1.21%` (`k_1`); `12x12` rectangular control (`144` cells) matches exact analytical $k_{10}, k_{01}$ to `0.57%`; Hall matrix skew-symmetry error `max |A + A^T| = 0`.
- **Gap-field overlap (`data/flake_modes_notched_12x12.csv`):** Mode 1 ($k = 0.1435\,\mu\mathrm{m}^{-1}, f_p^{\mathrm{ideal}} = 0.124\,\mathrm{THz}$) has overlap `0.4750`; asymmetric notch-activated Mode 2 ($k = 0.1953\,\mu\mathrm{m}^{-1}, f_p^{\mathrm{ideal}} = 0.169\,\mathrm{THz}$) has `0.3573`; and gap-resonant Mode 8 ($k = 0.4611\,\mu\mathrm{m}^{-1}, \lambda/2 = 6.81\,\mu\mathrm{m} \approx w_{\mathrm{gap}} = 6.03\,\mu\mathrm{m}, f_p^{\mathrm{ideal}} = 0.398\,\mathrm{THz}$) peaks at overlap **`0.3770`**, far above intermediate modes 4–7 (`0.006–0.094`).
- **2-cavity crossover (`data/two_cavity_crossover.csv`):** Doublet persists from $J = 0$ (`0.860 / 1.149 THz`) through $J = 0.15\,\mathrm{THz}$ (`0.856 / 1.141 THz`), then merges into a singlet at $J = 0.20\,\mathrm{THz}$ (`1.144 THz`).

**8-model test of `arXiv:2605.27319v2`'s hypothesis** (`data/spectra_models_n705.csv`, using illustrative hand-set parameters at $n = 7.05\times 10^{12}\,\mathrm{cm}^{-2}$: $f_p = 0.50\,\mathrm{THz}$ [ideal-gate gap scale — **NOT** Theorem 3 resistive-gate!], $\eta_1 = 0.40$, $\eta_2 = 0.15$ [ratio $0.375$], incoherent channel weight $p = 0.30$, $\gamma = 0.132\,\mathrm{THz}$, $\kappa = 0.45\,\mathrm{THz}$):
- `M1_1mode_Hopfield`, `M2_coh_1cav_2mp`, `M3_coh_dN2_quad`, and `M4_bound_to_cont` (all having no matter mode below $\omega_{\mathrm{cyc}}$) produce **1** LP peak across $B \in [2.2, 2.8]\,\mathrm{T}$, consistent with the scoped Theorem 1b/Theorem 2 exclusions.
- `M5_inc_finite_k_mp` — implementing the card source's proposed non-coherent finite-$k$ plasmon hypothesis — stays split strictly below $f_{\mathrm{cyc}}(B)$ across $B = 2.2\text{–}2.8\,\mathrm{T}$ (`0.787/1.055`, `0.875/1.129`, `0.938/1.141 THz` vs `f_cyc = 1.130, 1.300, 1.439 THz`) **only** at the ideal-gate-like $f_p = 0.50\,\mathrm{THz}$ (leaving residual `UP2` gap amplitude `0.144–0.338`). By contrast, `M6_inc_fp0_weaker` and `M7i_inc_mult_0p55` collapse to 1 peak by $B = 2.6\text{–}2.8\,\mathrm{T}$, and `M7c_coh_2density` places its secondary peak at `1.416 THz > f_cyc` at $B = 2.53\,\mathrm{T}$.

**Explicit reconciliation of `M5` with Theorem 3 resistive-gate modes (`data/m5_resistive_reconciliation.csv`):** Substituting Theorem 3's `G_BG = 1.5 mS` frequencies from `data/plasmon_dispersion.csv` at $n = 7.05\times 10^{12}\,\mathrm{cm}^{-2}$ — keeping all other `M5` parameters identical ($\eta_1 = 0.40$, $\eta_2 = 0.15$, $p = 0.30$, $\gamma_{\mathrm{imp}} = 0.132\,\mathrm{THz}$, $\kappa = 0.45\,\mathrm{THz}$), both without and with additive resistive damping $\gamma_2 = \gamma_{\mathrm{imp}} + 2|f_{\mathrm{rg,im}}|$ — substantially **breaks** the claimed $B = 2.2\,\mathrm{T}$ agreement for every mode fitting inside the $18\times 20\,\mu\mathrm{m}$ flake:

| `M5` mode ($n = 7.05\times 10^{12}$) | $f_p$ (THz) | $\gamma_2$ (THz) | `B = 2.2 T` peaks (`f_cyc = 1.130`) | `pk2 < f_cyc` at `2.2 T`? | `B = 2.53 T` peaks (`f_cyc = 1.300`) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `ideal_ref_fp0p50` (legacy, not Thm. 3) | `0.500` | `0.132` | `0.787 / 1.055` | Yes | `0.875 / 1.129` |
| `ideal_sg_L6p03` (ideal gate, not Thm. 3) | `0.444` | `0.132` | `0.787 / 1.041` | Yes | `0.875 / 1.119` |
| `rg_L6p03_undamped` (gap scale) | `1.522` | `0.132` | `0.787 / 1.258` | **No** (`+0.128`) | `0.874 / 1.256` |
| `rg_L6p03_damped` (`+2|f_im|`) | `1.522` | `0.974` | `0.787 / 1.262` | **No** (`+0.132`) | `0.874 / 1.255` |
| `rg_L15_undamped` ($L=15\,\mu\mathrm{m}$) | `1.060` | `0.132` | `0.787 / 1.199` | **No** (`+0.069`) | `0.874 / 1.219` |
| `rg_L15_damped` (`+2|f_im|`) | `1.060` | `0.399` | `0.787 / 1.195` | **No** (`+0.065`) | `0.874 / 1.212` |
| `rg_L20_undamped` (flake box) | `0.927` | `0.132` | `0.787 / 1.171` | **No** (`+0.041`) | `0.874 / 1.202` |
| `rg_L20_damped` (`+2|f_im|`) | `0.927` | `0.309` | `0.787 / 1.164` | **No** (`+0.034`) | `0.874 / 1.194` |
| `rg_L30_undamped` ($>18\times 20\,\mu\mathrm{m}$ flake) | `0.762` | `0.132` | `0.787 / 1.128` | Yes (`-0.002`) | `0.875 / 1.176` |
| `rg_L30_damped` (`+2|f_im|`) | `0.762` | `0.230` | `0.787 / 1.121` | Yes (`-0.009`) | `0.875 / 1.168` |

At `B = 2.40 T` (`f_cyc = 1.233 THz`), `rg_L6p03` also stays above `f_cyc` (`1.258 THz`), while `rg_L15` and `rg_L20` drop below `f_cyc` for $B \ge 2.40\,\mathrm{T}$. Only `L = 30 um` (`0.762 THz`, larger than the $18\times 20\,\mu\mathrm{m}$ flake — comparable only to the $\sim 29.1\,\mu\mathrm{m}$ back-gate width) stays just below `f_cyc = 1.130 THz` at `2.2 T` (and still crosses above `f_cyc` at $B \le 2.00\,\mathrm{T}$). Thus, **reconciling `M5` with Theorem 3 at `G_BG = 1.5 mS` does not preserve the earlier ideal-gate agreement across `B = 2.2–2.8 T`**.

---

## Theorem 5 — Rayleigh Scaling Law, Parameter-Dependent `M5` Onset, and Withdrawn Scorecard

For Dirac carriers, both $\eta(n) \propto n^{1/4}$ and $f_p(q,n) \propto n^{1/4}$, while impurity-limited cyclotron broadening scales as $\gamma_{\mathrm{imp}}(n) = e/(m^*\mu) \propto n^{-1/2}$. SymPy verifies the exact scaling exponent $n\,\partial_n \ln R_{\mathrm{imp}} = 3/4$ for the idealized Rayleigh ratio $R_{\mathrm{imp}}(n) = \Delta f / \Gamma_{\mathrm{LP}}$ (before Hopfield photonic-weight narrowing).

**Correction of onset density (withdrawing the sharp `n = 4.32e12 cm^-2` claim):** In our discrete `data/resolvability_atlas.csv` table (evaluated at the 11 experimental panel densities of Fig. S2/S7/S9 with illustrative parameters $f_p(7.05) = 0.50\,\mathrm{THz}$, $\eta_1^{\mathrm{fit}}(7.05) = 0.40$ [rescaling Eq. (47)'s $0.4392$], $\eta_2/\eta_1 = 0.35$ [i.e., $\eta_2(7.05) = 0.140$; cf. $0.150$ in `spectra_models_n705.csv`], $p = 0.30$, $\gamma_{\mathrm{imp}}(n) = 0.25\sqrt{1.97/n_{12}}\,\mathrm{THz}$, $\kappa = 0.45\,\mathrm{THz}$), `n = 4.32e12 cm^-2` is **merely the first measured panel** above `3.38e12 cm^-2` where `M5` exhibits two peaks. A continuous $\Delta n = 0.01\times 10^{12}\,\mathrm{cm}^{-2}$ sweep of the exact same baseline `M5` model resolves the doublet starting at **`n = 3.66e12 cm^-2`** ($R_{\mathrm{imp}} = 0.92403$), and the onset varies strongly across modest parameter variations (`data/onset_sensitivity.csv`):

| Parameter sweep (others at baseline) | Range tested | Continuous onset $n_{\mathrm{onset}}$ ($10^{12}\,\mathrm{cm}^{-2}$, $\Delta n = 0.01$) |
| :--- | :--- | :--- |
| Baseline (`fp=0.50`, `eta2/eta1=0.35`, `p=0.30`, `gam197=0.25`) | — | **`3.66`** (`first panel >= onset`: `4.32`) |
| `spectra_models_n705.csv` ratio (`eta2/eta1 = 0.375`) | `0.375` | **`4.08`** (`first panel`: `4.32`) |
| Coupling ratio `eta2/eta1` | `0.30` – `0.50` | **`2.88` – `6.74`** (`0.55`, `0.53` at `0.20`, `0.25` from bare-cavity peak) |
| Channel weight `p` | `0.20` – `0.40` (`0.15` – `0.50`) | **`5.98` – `2.20`** (**`8.04` – `1.33`**) |
| Plasmon frequency `f_p(7.05)` (THz) | `0.35` – `0.70` | **`4.62` – `2.60`** |
| Impurity linewidth `gam(1.97)` (THz) | `0.20` – `0.30` | **`3.41` – `3.88`** |
| **Theorem 3 `ideal_sg_L6p03`** (`f_p = 0.444 THz`, ideal gate) | — | **`4.01`** (first panel `4.32`, `pk2 = 1.108 THz`) |
| **Theorem 3 `rg_L6p03`** (`1.522 THz`, undamped / damped) | — | **`0.58` / `0.55`** (panel `0.75`, `pk2 = 1.226 / 1.261 THz`) |
| **Theorem 3 `rg_L15`** (`1.060 THz`, undamped / damped) | — | **`1.39` / `1.64`** (panel `1.97`, `pk2 = 1.176 / 1.180 THz`) |
| **Theorem 3 `rg_L20`** (`0.927 THz`, undamped / damped) | — | **`1.75` / `2.08`** (panel `1.97 / 2.63`, `pk2 = 1.162 / 1.165 THz`) |
| **Theorem 3 `rg_L30`** (`0.762 THz`, undamped / damped) | — | **`2.34` / `2.70`** (panel `2.63 / 3.38`, `pk2 = 1.148 / 1.143 THz`) |

At `eta2/eta1 = 0.20` and `0.25`, the weak secondary channel stays close to the unperturbed cavity peak around `1.30 THz`, creating a low-density shoulder peak already at `0.53–0.55e12 cm^-2` (`R_imp ~ 0.40–0.44`). Crucially, the same happens under **Theorem 3's resistive-gate frequencies** (`G_BG = 1.5 mS`): even `L = 30 um` turns on at `2.34–2.70e12 cm^-2` (first panel `2.63–3.38e12`, well below `4e12`), and `L = 6.03, 15, 20 um` turn on at `0.55–2.08e12 cm^-2`. Thus the `n > 4e12 cm^-2` onset in `M5` is a **parameter-dependent ideal-gate illustration**, not preserved when Theorem 3's `G_BG = 1.5 mS` dispersion is substituted at unchanged `M5` parameters.

**Withdrawal of hand-typed `PASS`/`FAIL` (`6/6`) scorecard:** Because no raw Fig. S9 peak-position dataset is deposited and `M5` uses hand-set illustrative parameters, all hand-typed `PASS`/`FAIL` entries and the prior `6/6` tally have been removed from `data/model_matrix.json` (schema `pc-2164-model-comparison/3`, `scoring_status: WITHDRAWN_NO_DEPOSITED_PEAK_DATA`). Each of the 8 hypotheses is documented solely by whether it was proposed in the card source, its scoped Theorem 1/2 analytical status (explicitly noting the Theorem 3 tension for `M5` and the non-exclusion of coherent sub-$f_{\mathrm{cyc}}$ modes), and its qualitative behavior in `spectra_models_n705.csv`.

---

## Dynamic Primary-Source Audit (`src/audit_literature.py`, schema `pc-2164-audit/2`)

Strictly split into **`14` `checked_by_calculation` entries (`6` dynamically flagged, `8` passed; zero hardcoded booleans)**, `1` explicitly withdrawn flag (`AUD-11`), and `6` `manual_reading_only` entries across 8 opened primary PDFs:
- **Flagged discrepancies in `arXiv:2605.27319v2` (`6`):** `AUD-01a` (main text `g_s=2` gives `3.58 T` vs `2.6 T`), `AUD-02` (Eq. (4) `Delta_omega/omega_cav` vs `omega_UP(0)/omega_cav`), `AUD-03a` (`sigma_BG` `1.5 S/m` prose vs `1.5e-3 S/m` Fig. S10), `AUD-03b` (`1.5e-3` Fig. S10 vs `1.3e-3` Fig. S11), `AUD-04` (COMSOL `d=190 nm` vs `33+140=173 nm`), and `AUD-05a` (Eq. (45) extra `pi` vs Eq. (47)).
- **Withdrawn flag (`1`):** `AUD-11` — SI p. 23 (PDF p. 33, between Eqs. (38) and (39)) says higher-order form factors are *"at least of order $q_\parallel^2 l_B^2$"*, which the exact $O(q_\parallel^3 \ell_B^3)$ leading term for $\Delta|N|=3$ satisfies; therefore this is **not** a source discrepancy.
- **Passed cross-checks (`8`):** `AUD-01b` (SI `g_D=4`: `2.530 T` vs `2.6 T`), `AUD-05b` (Eq. (47) matches `1111.3550v1` Eq. (14) identically), `AUD-06a`/`06b` (`n_c = 11.84e12` vs `11.6e12` at `1.3 THz` and `1.75e12` vs `1.8e12` at `500 GHz`), `AUD-07` (Fig. S7 mean $\epsilon_{\mathrm{hBN}} = 3.543$), `AUD-08` (`1207.6924v1` Eq. (14) $g^2 = \kappa\Omega_M$), `AUD-09` ($T=3\,\mathrm{K}$ $\coth = 1 + 1.858\times 10^{-9}$), and `AUD-10` (`2510.25443v2` $B_c/2 = 1.007\,\mathrm{T}$ vs `~1 T`).

---

## Falsifiable Experimental Tests

1. **In-plane linear polarizer rotation / circular helicity:** Finite-$k$ magnetoplasmons (the source-proposed hypothesis tested by `M5`) lose strict cyclotron helicity selectivity (cf. `arXiv:2510.25443v2`) and shift amplitude with H-slot orientation.
2. **Tilted magnetic field ($B_\perp$ fixed, $B_\parallel$ varied):** Separates orbital/plasmon modes ($B_\perp$ only) from spin/Zeeman splittings ($B_{\mathrm{tot}}$).
3. **Gap-width $w_{\mathrm{gap}}$ and flake-reshaping lithography:** Finite-$k$ magnetoplasmons blue-shift as $w_{\mathrm{gap}}$ shrinks, whereas `H4`/`H5` remain insensitive to $w_{\mathrm{gap}}$.
4. **Back-gate sheet conductance $G_{\mathrm{BG}}$ substitution:** Varying Cr/Pt vs graphite vs high-$R$ gates probes the predicted RC screening crossover $L_{\mathrm{RC}} = \pi\sqrt{G_{\mathrm{BG}} d_b/(\omega\epsilon_0\epsilon_z)}$.
