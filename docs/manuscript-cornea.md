# Falsifiable 3D Electrodiffusive Bioelectric Modeling Separates Passive Liquid-Junction Physics from Active Chloride-Regulated Transport in Corneal Wound Currents

**Authors:** Piatra Institute Galvanomics Program  
**Date:** 8 December 2026 · **Status:** Preprint Draft (retrospective benchmarks & in-silico experimental design complete; prospective blinded wet-lab validation `0` completed, companion contract in [`docs/cornea-prospective-protocol.md`](cornea-prospective-protocol.md))  
**Code & Frozen Archives:** `galvanomics` monorepo (MIT / CC BY 4.0; figure regeneration `python3 scripts/build_paper_figures.py` → `docs/figures/paper/manifest.json`)

---

## Abstract

Endogenous electric currents at mammalian corneal epithelial wounds drive directional cell migration, yet computational bioelectric models are seldom audited against held-out multi-drug interventions, evaluated through an explicit extracellular probe forward operator, or benchmarked against zero-dimensional (0D) voltage-scaling baselines. Here we present `episolver`, a conservative three-dimensional polarized prism epithelial solver coupling Goldman–Hodgkin–Katz (GHK) membrane electrodiffusion, Na⁺/K⁺-ATPase energetics, basolateral NKCC1 cotransport, voltage-gated gap junctions, ion-resolved GHK tight junctions and wound shunts, and an exact finite-depth Laplace 3D vibrating-probe forward operator. Calibrated exclusively to intact normal rat corneal physiology (`TEP = 30.0 mV`, `[Cl⁻]i = 35.0 mM`, `50/50 Na⁺/Cl⁻` transcellular current share) with zero fitting to wound or pharmacological data, the fixed-conductance 3D solver (`C1`) cleared **5 / 6** pre-registered published interventions (Reid et al. 2005; Vieira et al. 2011: `Na⁺-free -44.8%`, `furosemide -38.8%`, `DIDS -58.5%`, `apical ouabain 0.0%`, `aminophylline +56.2%`) and **2 / 2** untouched ion-specific wound-flux signatures (`Cl⁻` influx carrying `52.6%` of wound current; `K⁺` reversing from outward `+0.069` to inward `-57.35 nmol/cm²/s` in `20 mM K⁺`) while conserving Kirchhoff current (`<= 2.75 × 10⁻¹¹`) and intracellular charge (`<= 1.63 × 10⁻¹²`). A post-hoc 0D proportional-TEP comparator cleared `4 / 6` Ohmic H2 criteria, isolating **aminophylline** (`+56.2%` 3D probe vs. `+7.6%` 0D TEP vs. `+48%` measured) and ion-resolved wound fluxes as the concrete predictive gain of 3D series-resistance modeling. Crucially, passive electrodiffusion (`C1`) **failed** Reid et al.'s `Cl⁻-free` apical tear surge (`-10.9%` vs. `+137%` measured), remaining bounded between `-27.1%` and `+5.9%` across `10:1` tight-junction selectivity, acute `0 s` bath switching, and all five 3D fluid vibrating-probe geometries (`25–100 µm` standoff and height)—ruling out passive liquid-junction and probe-sampling explanations. Structured rival testing eliminated global intracellular low-`[Cl⁻]i` WNK/SPAK regulation (`C2`, which breaks `Na⁺-free` and inverts `furosemide`), leaving two apical extracellular-`[Cl⁻]_ap`-gated mechanisms that pass **6 / 6** benchmarks with `0.0%` collateral shift: apical `Cl⁻`/NKCC1 recruitment (`C3`, `3.25×`) and ENaC `Cl⁻` self-inhibition relief (`C4`, `7.08×`, Collier & Snyder 2009). Fisher-information analysis across five experimental designs (`D1`–`D5`) proved that steady-state pump homeostasis hides `α_NaK` (`86.1%` CRLB) until intracellular `[Na⁺]i` is added (`D5`: `κ = 6.65`, max CRLB `16.1%`, noisy synthetic recovery max error `7.78%`), while sensor metrology demonstrated that single-trial `19 mV` optical voltage FLIM resolves only `0.025 bits` across a `30 mV` degenerate corneal family vs. `1.581 bits` for sheet ATP/O₂ respirometry. Finally, we rank untouched prospective experiments—identifying intact-sheet O₂/ATP respirometry (`1.576 / 1.585 bits`: `-6.8%` vs. `+20.2%` vs. `+59.8%`) and paired `Cl⁻-free + DIDS`/`furosemide` vs. `amiloride` vibrating-probe assays (`154–165 pp` opposite-sign splits across all probe standoffs)—and provide a cryptographically sealed `prospective-freeze` / `prospective-score` CLI for blinded wet-lab testing alongside near-linear `100 → 10,000`-cell laptop scaling (`β = 0.95`, `327 ms/step`, `570 MiB` RSS).

---

## 1. Introduction

Wounding a transporting mammalian epithelium short-circuits its endogenous transepithelial potential (TEP), driving steady lateral extracellular electric fields (`~10–150 mV/mm`) and outward wound-margin electric currents (`~20–50 µA/cm²`) that direct epithelial migration via electrotaxis (Barker, Jaffe & Vanable 1982; Reid et al. 2005; Zhao et al. 2006; Nuccitelli et al. 2008). Among mammalian preparations, the ex vivo rat corneal epithelium offers the richest published multi-drug pharmacological dataset for testing mechanistic bioelectric models: Reid et al. (2005) and Vieira et al. (2011) measured vibrating-probe wound currents and ion-selective self-referencing fluxes across apical ion substitutions (`Na⁺-free`, `Cl⁻-free`, `20 mM K⁺`), cotransporter inhibition (`furosemide`), apical `Cl⁻` channel block (`DIDS`), apical pump exposure (`ouabain`), and cAMP elevation (`aminophylline`).

Despite decades of biophysical data, computational bioelectricity faces four recurring methodological gaps:
1. **Unpolarized geometries:** Established general-purpose bioelectric simulators such as BETSE (Pietak & Levin 2016) model 2D clusters without distinct apical and basolateral fluid compartments separated by tight junctions, so they cannot generate a short-circuitable transepithelial wound battery (confirmed quantitatively in our audited BETSE reference run `runs/wound-default/result.json`).
2. **Post-hoc fitting without 0D baselines:** Computational papers rarely freeze tolerances prior to simulation, preserve failed predictions, or test whether a complex spatial PDE/circuit solver outperforms a trivial zero-dimensional voltage rule (`ΔI% ≈ ΔTEP_intact%`).
3. **Missing instrument forward models:** Vibrating probes and Kelvin field imagers do not read cell-membrane voltage $V_{\text{mem}}$ or total wound shunt current; they integrate extracellular potential gradients across finite probe footprints, fluid standoffs, and solution conductivities.
4. **Unaudited inverse identifiability and sensor metrology:** Distinct combinations of tight-junction resistance, channel densities, and pump rates can share identical intact TEP while differing more than two-fold in metabolic ATP turnover—a degeneracy invisible to low-precision optical voltage dyes.

We designed `galvanomics` to address all four gaps simultaneously. Rather than treating simulation as post-hoc curve fitting, we follow a strict falsification workflow: calibrate solely to intact baseline physiology, predict held-out perturbations with pre-registered tolerances, preserve failures untouched, test rival hypotheses against collateral-damage constraints, verify robustness through explicit 3D instrument forward models, and emit ranked, cryptographically sealed prospective tests ready for an independent laboratory.

---

## 2. Methods

### 2.1 Conservative 3D Polarized Prism Epithelium (`episolver`)

The corneal epithelium is represented as a hexagonal monolayer of $N = 30 \times 30 = 900$ prismatic cells (cell radius $r_{\text{cell}} = 27.0\text{ }\mu\text{m}$, epithelial height $h = 50.0\text{ }\mu\text{m}$, shrink factor $0.9$, giving apical area $A_{\text{ap}}$ and basolateral area $A_{\text{bl}} = A_{\text{ap}} + A_{\text{lat}}$) sandwiched between two conductive 2D fluid bath sheets—an apical tear layer ($H_{\text{ap}} = 200\text{ }\mu\text{m}$) and a basolateral stromal layer ($H_{\text{bl}} = 200\text{ }\mu\text{m}$)—discretized on a regular Cartesian `BathGrid` ($\Delta x = 20\text{ }\mu\text{m}$, outer margin $100\text{ }\mu\text{m}$) with Dirichlet ground ($\phi_{\text{ap}} = 0$) along the outer tear rim. A circular central wound of radius $r_w = 200\text{ }\mu\text{m}$ removes dead cells and opens an extracellular shunt connecting the apical and basolateral baths across the cut footprint.

Each living cell $i$ carries intracellular potential $\phi_i$ and cytoplasmic concentrations $c_{s,i}$ for six electroneutral species $s \in \{\text{Na}^+, \text{K}^+, \text{Cl}^-, M^-, P^-, \text{Ch}^+\}$ matching Reid et al.'s Artificial Tear Solution (ATS). Membrane potentials on domain $d \in \{\text{ap}, \text{bl}\}$ are $V_{d,i} = \phi_i - \bar{\phi}_{d,i}$, where $\bar{\phi}_{d,i}$ is bilinearly interpolated from the four enclosing bath nodes. Passive electrodiffusion across membranes of thickness $\delta_m = 7.5\text{ nm}$ follows the Goldman–Hodgkin–Katz (GHK) flux equation ported verbatim from BETSE:
$$J_{s,d}^{\text{pass}} = -\frac{D_{s,d}}{\delta_m} \cdot \frac{\alpha_s \left(c_{s,i} e^{\alpha_s} - c_{s,d}^{\text{bath}}\right)}{e^{\alpha_s} - 1}, \qquad \alpha_s = \frac{z_s F V_{d,i}}{R T}$$
with smooth Taylor expansion as $|\alpha_s| \to 0$. Active basolateral transport includes the thermodynamic Na⁺/K⁺-ATPase pump (`pump_nak`, $3\text{ Na}^+$ out : $2\text{ K}^+$ in per ATP, $\Delta G_{\text{ATP}}^\circ = -37\text{ kJ/mol}$, actual $\Delta G_{\text{ATP}} \approx -67.7\text{ kJ/mol}$ at $310\text{ K}$) and electroneutral basolateral $\text{Na}^+\text{–K}^+\text{–2Cl}^-$ cotransport (`nkcc_flux`):
$$J_{\text{NKCC1}} = \alpha_{\text{NKCC}} \frac{P_{\text{out}} - P_{\text{in}}}{P_{\text{out}} + P_{\text{in}}}, \qquad P = [\text{Na}^+][\text{K}^+][\text{Cl}^-]^2$$
Neighboring living cells couple through voltage-gated gap junctions (`GapJunctionGate`, threshold $15\text{ mV}$, minimum open fraction $0.1$).

At each time step $\Delta t$, channel and gap-junction gates advance first, ionic currents are chord-linearized around the prior-step voltages via centered differences ($\delta V = 1\text{ }\mu\text{V}$), and a single sparse backward-Euler Kirchhoff system of dimension $N + 2G$ is assembled and solved directly (`scipy.sparse.linalg.spsolve`). Intracellular concentrations update from the exact linearized fluxes so capacitive membrane charge and summed ionic charge match to floating-point precision (`charge_error <= 1e-12`, `KCL_residual <= 1e-11`).

### 2.2 Ion-Resolved GHK Electrodiffusive Tight Junctions and Wound Shunts (`H2b`)

In the baseline Ohmic model (`H2`), paracellular tight junctions ($R_t = 2,000\text{ }\Omega\cdot\text{cm}^2$) and wound-shunt columns carry scalar Ohmic conductances. To evaluate asymmetric apical bath substitutions (`Na⁺-free`, `Cl⁻-free`, `20 mM K⁺`) without free parameters, `H2b` upgrades every paracellular and wound-shunt branch to ion-resolved GHK electrodiffusion using each species' free-solution diffusivity $D_{s,\text{free}}$ weighted by optional selectivity $w_s$ (default $w_s = 1$). The branch geometric factor is normalized to the reference basal-bath conductivity $\sigma_{\text{ref}} = (F^2/RT)\sum_s z_s^2 w_s D_{s,\text{free}} c_{s,\text{bl}}$ so that on any symmetric bath ($c_{s,\text{ap}} = c_{s,\text{bl}}$) the electrodiffusive branch reduces **identically** to the Ohmic limit (verified to `< 1.4 × 10⁻¹²%` against the frozen `H2` archive, with explicit missing-reference guard in `evaluate_symmetric_invariance`).

### 2.3 Exact Layer 0 Bioenergetics (`episolver.energetics`)

At every simulation state, `model.energy_budget()` evaluates exact instantaneous chemical power input $P_{\text{ATP}} = -\Delta G_{\text{ATP}} \sum_{i,d} A_{d,i} J_{\text{pump},d,i}$ and decomposes non-negative Second Law entropy production across passive membrane electrodiffusion ($\sum -J_s \Delta\tilde{\mu}_s \ge 0$), pump dissipation, NKCC1 dissipation, gap-junction dissipation, tight-junction and wound-shunt electrodiffusive/Joule dissipation, and lateral bath Joule heating. Steady-state First Law conservation ($P_{\text{ATP}} = \Phi_{\text{total}}$) and finite-pool closed-system mixing free-energy balances hold to `< 0.2%` (`EN1`–`EN3`).

### 2.4 3D Finite-Depth Laplace Vibrating-Probe Forward Operator (`episolver.instrument`)

To close the electrode forward-model gap identified in [`docs/project-critique.md`](project-critique.md), `cornea_vibrating_probe` lifts the solver's depth-averaged apical bath potential $\phi_{\text{ap}}(x, y)$ (zero Dirichlet outer rim) into exact 3D Laplace potential $\phi_{3\text{D}}(x, y, z)$ inside the tear bath $0 < z \le H_{\text{ap}}$ with an insulating air–tear interface ($\partial_z \phi|_{z=H_{\text{ap}}} = 0$) and zero free parameters. Expanding the interior grid via an orthonormal 2D Type-I Discrete Sine Transform (eigenvalues $k_{m,n} = \sqrt{\lambda_m^2 + \lambda_n^2}$ of the exact discrete 5-point Kirchhoff Laplacian, dimensionless vertical wavenumber $u = k_{m,n} H_{\text{ap}}$, fractional height $\zeta = z / H_{\text{ap}}$):
$$\hat{\phi}_{3\text{D}}(m, n; z) = \hat{\phi}_{\text{ap}}(m, n) \cdot M(u, \zeta), \qquad M(u, \zeta) = u \frac{e^{-u\zeta} + e^{-u(2-\zeta)}}{1 - e^{-2u}}$$
For every mode $u > 0$, $\frac{1}{H_{\text{ap}}}\int_0^{H_{\text{ap}}} M(u, z/H_{\text{ap}})\,dz = 1$ identically, so the depth average of $\phi_{3\text{D}}$ equals $\phi_{\text{ap}}$ to machine precision (`4.97 × 10⁻¹⁶`), while high-wavenumber modes decay exponentially as $e^{-u\zeta}$ at any physical probe height $z > 0$. The self-referencing radial vibrating probe (`excursion` $d = 30\text{ }\mu\text{m}$, `standoff` $s \in \{25, 50, 100\}\text{ }\mu\text{m}$ outside $r_w$, `height` $z \in \{25, 50, 100\}\text{ }\mu\text{m}$) samples bilinear differences across 36 azimuths:
$$J_{\text{probe},r}(r_0, z) = -\sigma_{\text{ap}} \frac{\phi_{3\text{D}}(r_0 + d/2, z) - \phi_{3\text{D}}(r_0 - d/2, z)}{d}$$
automatically incorporating exact bathing-solution conductivity $\sigma_{\text{ap}}$ (which falls to `0.7332×` normal in `Cl⁻-free` methanesulfonate ATS).

### 2.5 Intact-Only Baseline Calibration, 0D Comparator & Active Rivals

Baseline apical `NaLeak` ($1.513 \times 10^{-17}\text{ m}^2/\text{s}$), apical `ClLeak` ($1.621 \times 10^{-16}\text{ m}^2/\text{s}$), and basolateral `NKCC1` ($1.071 \times 10^{-7}\text{ mol/m}^2\text{/s}$) were solved uniquely from intact normal-ATS steady-state physics alone (`TEP = 30.00 mV`, `[Cl⁻]i = 35.0 mM`, `50.0% Na⁺` split, `R_t = 2,000 Ω·cm²`, `α_NaK = 3 × 10⁻⁷ mol/m²/s`), yielding $V_{\text{ap}} = -51.5\text{ mV}$, $V_{\text{bl}} = -81.5\text{ mV}$, $[\text{Na}^+]_i = 12.38\text{ mM}$, intact current $15.0\text{ }\mu\text{A/cm}^2$, and sheet ATP power $4.31\text{ }\mu\text{W/cm}^2$. Each drug or bath perturbation was pre-equilibrated intact for $30\text{ min}$ via stiff BDF ODE integration before 3D wounding.

- **0D Proportional-TEP Comparator:** $\Delta I_{0\text{D}}\% = 100 \times (\text{TEP}_{\text{intact,treated}} / \text{TEP}_{\text{intact,ctrl}} - 1)$ evaluated from the identical frozen simulations.
- **Active Low-`[Cl⁻]` Rivals:**
  - **`C2` (intracellular WNK/SPAK):** Hill upregulation of apical `ClLeak` and basolateral `NKCC1` gated by $[\text{Cl}^-]_i$ ($K_{1/2} = 25\text{ mM}, n = 2, F_{\max} = 10\times$).
  - **`C3` (extracellular `[Cl⁻]_ap`-gated `Cl⁻`/NKCC1):** Hill upregulation gated strictly by apical bath $[\text{Cl}^-]_{\text{ap}}$ ($K_{1/2} = 30\text{ mM}, n = 2$, calibrated to $F_{\max} = 3.2538\times$).
  - **`C4` (ENaC `Cl⁻` self-inhibition relief, Collier & Snyder 2009):** Apical `NaLeak` disinhibition gated by $[\text{Cl}^-]_{\text{ap}}$ ($K_{1/2} = 30\text{ mM}, n = 2$, calibrated to $F_{\max} = 7.0778\times$).

### 2.6 Fisher Identifiability, Optimal Experiment Planning & Prospective CLI

Log-parameter Fisher Information Matrices $F = J^\top \Sigma^{-1} J$ and Cramér–Rao Lower Bounds $\text{CRLB}_k = \sqrt{(F^{-1})_{kk}}$ were evaluated across five designs (`D1`–`D5`) on the 5-parameter vector $\theta = (R_t, D_{\text{Na,ap}}, D_{\text{Cl,ap}}, \alpha_{\text{NKCC}}, \alpha_{\text{NaK}})$ with noisy nonlinear least-squares recovery from $\pm 30\%$ perturbed initial guesses (`biocompiler.identifiability`). Candidate assays separating rival sets were ranked by exact equal-prior Gaussian-mixture mutual information $I(H; Y)$ [bits] (`biocompiler.planner`). Cryptographic pre-unblinding manifest sealing (`biocompiler prospective-freeze`) and tamper-checked Bayesian scoring (`biocompiler prospective-score`) are implemented in `biocompiler.prospective`.

---

## 3. Results

### 3.1 Held-Out Multi-Drug Performance, 0D Comparator & 3D Vibrating Probe (**Figures 1 & 6**)

Across all `H2` (31 runs), `H2b` (14 runs), `C3/C4` (17 runs), and `VP` (15 runs) 3D simulations, Kirchhoff residuals never exceeded `2.75 × 10⁻¹¹` and charge-consistency error never exceeded `1.63 × 10⁻¹²`. Table 1 compares published measurements against the 0D intact-TEP comparator, whole-wound shunt density, and the 3D finite-depth Laplace vibrating probe (`50 µm` standoff, `50 µm` height, `30 µm` excursion).

| Intervention | Published Δ% | 0D TEP (Ohmic / GHK) | 3D Shunt (H2b) | 3D Probe `s50,h50` | Probe Range (`25–100 µm`) | H2 Verdict (`C1`) |
| --- | ---: | ---: | ---: | ---: | ---: | :---: |
| `H2_na_free` (choline⁺) | `-60.5%` (`n=8`) | `-37.4%` / `-41.0%` | `-44.8%` | **`-44.8%`** | `-44.8%` to `-44.8%` | **PASS** |
| `H2_furosemide` (`20 µM`) | `-36.0%` (`n=10`) | `-31.9%` / `-31.9%` | `-38.8%` | **`-38.8%`** | `-38.8%` to `-38.8%` | **PASS** |
| `H2_dids` (`200 µM`) | `~-50.0%` | `-37.3%` / `-37.3%` | `-58.5%` | **`-58.5%`** | `-58.5%` to `-58.5%` | **PASS** |
| `H2_ouabain_apical` (`2 mM`) | n.s. (`n=7`) | `0.0%` / `0.0%` | `0.0%` | **`0.0%`** | `0.0%` to `0.0%` | **PASS** |
| `H2_aminophylline` (`10 mM`) | `+48.0%` (`n=6`) | **`+7.6%`** / `+7.6%` | `+56.2%` | **`+56.2%`** | `+56.1%` to `+56.2%` | **PASS** *(3D > 0D)* |
| `H2_cl_free` (MSA⁻) | `+137.0%` (`n=12`) | `+14.3%` / `+53.9%` | `-10.9%` | **`-10.9%`** | `-10.9%` to `-10.9%` | **FAIL** *(passive falsified)* |

Two structural insights emerge directly from Table 1:
1. **Where 3D physics earns its keep:** On Ohmic `H2`, the 0D proportional-TEP comparator clears `4 / 6` criteria; **`H2_aminophylline`** (`+56.2%` 3D probe vs. `+7.6%` 0D TEP vs. `+48.0%` measured) is the decisive pharmacological separator because elevating apical `Cl⁻` conductance lowers transcellular series resistance around the short-circuited wound even when open-circuit intact TEP changes modestly. In addition, `H2b` passes both untouched ion-specific wound-flux benchmarks from Vieira et al. (2011): inward `Cl⁻` flux (`-1.83 nmol/cm²/s`) carries **`52.6%`** of outward wound current (`H2b_cl_influx: PASS`), and `20 mM K⁺` reverses wound `K⁺` flux from outward (`+0.069`) to inward (`-57.35 nmol/cm²/s`, `H2b_high_k_reversal: PASS`).
2. **Passive `Cl⁻-free` failure is NOT an electrode artifact (`VP1`–`VP2: PASS`):** Although the 3D fluid vibrating probe attenuates absolute current density monotonically from `336.2 µA/cm²` (shunt) to `171.8` (`25 µm`), `153.4` (`50 µm`), and `112.3 µA/cm²` (`100 µm` standoff) — and resolves the vertical return current loop reversing from `+68.1` (`25 µm`) to `-2.4 µA/cm²` (`100 µm`) — relative drug shifts remain invariant to `< 0.04 pp` across every tested standoff and height (`25–100 µm`). Passive `C1` stays at **`-10.9%`** (bounded `[-27.1%, +5.9%]` across `10:1` anion/cation TJ selectivity and `0 s` acute switches), proving passive electrodiffusion cannot explain `+137%` because the `26.7%` drop in apical bath conductivity (`σ_ap_ratio = 0.7332`) and GHK zero-`[Cl⁻]_ap` conductance decline outweigh the rising EMF.

### 3.2 Eliminating `C2` and Separating Surviving Rivals `C3` vs. `C4` (**Figure 3 & 6**)

Global intracellular low-`[Cl⁻]i` WNK/SPAK upregulation (`C2`) reached only `+80.5%` on `Cl⁻-free` while destroying `Na⁺-free` (`-0.8%` vs. `-60.5%`) and inverting `furosemide` (`+16.8%` vs. `-36.0%`), falsifying global intracellular `[Cl⁻]i` feedback (`runs/phase3-cornea/result.json`). By contrast, both apical external-`[Cl⁻]_ap`-gated rivals **`C3`** (`3.25×` `Cl⁻`/NKCC1 → `+135.6%` 3D probe) and **`C4`** (`7.08×` ENaC disinhibition → `+136.1%` 3D probe) pass **6 / 6** published criteria with **`0.0%`** collateral shift on all normal-ATS drugs (`runs/phase3-cornea-c3c4/result.json`).

Across six untouched assays (theoretical ceiling $\log_2 3 = 1.585\text{ bits}$), two experimental tracks cleanly separate all three models (`VP3: PASS`):
- **Highest-information single assay (no wounding required):** Intact-sheet O₂/ATP respirometry (`I4_cl_free_atp_power`) achieves **`1.576 / 1.585 bits`** (`C1 = -6.8%`, `C3 = +20.2%`, `C4 = +59.8%`).
- **Zero-new-hardware vibrating-probe pair (robust across `25–100 µm` standoff):**
  - `Cl⁻-free + 200 µM DIDS`: **`C3 = -60.6%`** vs. **`C4 = +94.0%`** (`154.6 pp` opposite sign);
  - `Cl⁻-free + 20 µM furosemide`: **`C3 = -63.4%`** vs. **`C4 = +101.1%`** (`164.5 pp` opposite sign);
  - `Cl⁻-free + apical amiloride`: **`C3 = +110.3%`** vs. **`C4 = -43.3%`** (`153.6 pp` mirror-opposite sign).

### 3.3 Inverse Identifiability (`D1`–`D5`) & Optical Metrology Limits (**Figures 2 & 4A**)

Fisher-information analysis on the 5-parameter 3D corneal model (`runs/phase3-cornea/`, `phase3-cornea-d5/`) revealed a mechanistic degeneracy driven by steady-state pump homeostasis:
- `D1` (intact TEP alone): rank `1 / 5`, `UNIDENTIFIABLE`.
- `D2` (TEP + 4 wound drugs): `κ = 189.6`, max CRLB `631.0%` (`α_NaK`), `UNIDENTIFIABLE`.
- `D3` (`D2` + `V_ap`, `[Cl⁻]i`): `κ = 27.9`, max CRLB `89.5%` (`α_NaK`), `UNIDENTIFIABLE`.
- `D4` (`D3` + sheet ATP + furosemide TEP): solves 4/5 parameters (`7.9%–17.9%`), yet `α_NaK` remains unidentifiable (`86.1%`) because demand-matched pump turnover trades off with resting `[Na⁺]i`.
- **`D5` (`D4` + intracellular `[Na⁺]i` microelectrode):** collapses `κ` to **`6.65`**, caps all five CRLBs at **`7.4%–16.1%`**, and recovers all five parameters from `±30%` perturbed noisy synthetic data with max error **`7.78%`** (`0.44%–7.78%`).

Evaluating sensor metrology across three distinct corneas sharing identical `30.0 mV` intact TEP (`R_t = 1,000, 2,000, 4,000 Ω·cm²`, spanning `2.25×` ATP power; `runs/phase3-metrology/`) showed sharp information cliffs: sheet ATP/O₂ respirometry (`1.581 bits`), `0.5 mV` patch clamp (`1.574 bits`), and calibrated vibrating probe (`1.570 bits`) saturate the `1.585`-bit ceiling, whereas within-cell calibrated FLIM (`3.5 mV` RMSD, Lazzari-Dean et al. 2019) drops to `0.495 bits`, single-trial between-cell FLIM (`19 mV` RMSD) collapses to **`0.025 bits`**, and intact TEP alone conveys `0.000 bits`.

### 3.4 Laptop-Scale 3D Throughput (`SC1`–`SC2`) & Cross-Tissue Generalization (**Figures 4B & 5**)

Isolated-process benchmarks on an Apple M4 Max laptop (`runs/scaling-benchmark/result.json`, `SC1`–`SC2` `2/2 PASS`) show near-linear scaling **`β = 0.95` (`R² = 0.975`)** across `100 → 10,000` 3D hexagonal cells: `10,000` cells (`24,720` DOFs) step in **`326.8 ms`** (`570.5 MiB` peak RSS, `0.34 s` mesh build, `11.9 ms` `energy_budget()`, `KCL 7.41 × 10⁻¹³`), projecting **`65.4 s`** for a full `2 s` simulation on a single CPU core. On 3D polyhedral skin (`SkinModel`), Ruge–Stüben AMG-preconditioned CG achieves mesh-independent convergence (`20.4` vs. `19.8` iterations from `36,902` to `161,143` DOFs; `196 ms` and `607 ms/step`). Applying the identical failure-driven workflow to mouse skin (`runs/skin-amiloride/`, `runs/skin-rivals-c/`, Figure 5) preserved the `H1` failure (`97.2%` vs. `64 ± 7%`), eliminated wound-edge `Cl⁻` channels (`Rival B/B2`), and separated limited topical penetration (`Rival A`, `d* = 177 µm`) from a `7.42%` amiloride-insensitive apical cation battery (`Rival C`) with opposite-sign far-band predictions (`+164.8%` vs. `-59.6%`, `9.66 SD`, `1.000 bit`; `+87.2%` vs. `-60.8%` even under Nuccitelli's `320 × 700 µm` BFI probe).

---

## 4. Discussion & Explicit Limitations

1. **Retrospective vs. prospective status:** All six Reid/Vieira drugs and both Vieira flux signatures were published prior to simulation. They establish a rigorous retrospective benchmark, not prospective proof. Our prospective blinded counter explicitly remains **`0`** until an independent lab signs off on [`docs/cornea-prospective-protocol.md`](cornea-prospective-protocol.md) and executes `biocompiler prospective-freeze` prior to unblinding.
2. **Probe forward-model boundaries:** Our 3D finite-depth Laplace operator captures finite tear-layer height, insulating air-tear boundary, radial excursion, and exact bath conductivity with zero free parameters, but does not model platinum-tip steric shielding, double-layer capacitance, or non-circular epithelial scrapes.
3. **Acute time scale:** Simulations resolve acute electrodiffusive steady states (`2 s` post-cut after `30 min` drug pre-incubation), omitting minute-to-hour cell swelling, wound-margin retraction, and transcriptional channel turnover.
4. **Biological replicate power:** Idealized normal-approximation power formulas underestimate biological inter-cornea variance (`n ~ 1` in naive calculations); accordingly, all wet-lab partner briefs (`docs/partner-protocols.md`) specify `n = 5–6` independent corneas/arm and explicit joint-falsification triggers.
5. **Reproducible empirical companions:** To verify that our 3-valued `FeatureContract` compiler generalizes across independent published datasets without solver coupling, `biocompiler` reproduces (a) Chen et al. (2024, *Nature*, Fig. 4; `158` paired migration rows, `F = 14.027` and `5.648`, flagging a `35 vs. 37` row-count discrepancy), (b) Chen et al. (2024, Fig. 3f & 3b; `60` whole-cell $\text{Ba}^{2+}$ recordings, `F(3, 56) = 25.341`, plus `110` Fura-2 traces demonstrating `+0.0127` aggregation order non-commutativity and `UNKNOWN` cross-assay cell linkage), and (c) Cole et al. (2019, *ACS Synth. Biol.*, Table S1; `140` multi-day CFPS reactions passing within-day `<= 10%` CV while returning `UNKNOWN` on unidentifiable pooled cross-day CV; `docs/reproduce-chen2024.md`).

---

## 5. References

- Barker, A. T., Jaffe, L. F. & Vanable, J. W. (1982). The glabrous epidermis of cavies contains a powerful battery. *Am. J. Physiol.* 242, R358–R366.
- Chen, X. et al. (2024). Antisense oligonucleotide therapeutic approach for Timothy syndrome. *Nature* 628, 818–825.
- Cole, S. D. et al. (2019). Methodologies for preparation of prokaryotic extracts for cell-free expression systems. *ACS Synth. Biol.* 8, 2080–2091.
- Collier, D. M. & Snyder, P. M. (2009). Extracellular chloride regulates the epithelial sodium channel. *J. Biol. Chem.* 284, 29320–29325.
- Lazzari-Dean, J. R., Gest, A. M. M. & Miller, E. W. (2019). Optical estimation of absolute membrane potential using fluorescence lifetime imaging. *eLife* 8, e44522.
- Nuccitelli, R. et al. (2008). A role for endogenous electric fields in wound healing. *Wound Repair Regen.* 16, 432–441.
- Pietak, A. & Levin, M. (2016). Exploring instructive physiological signaling with the BioElectric Tissue Simulation Engine (BETSE). *Front. Bioeng. Biotechnol.* 4, 55.
- Reid, B., Song, B., McCaig, C. D. & Zhao, M. (2005). Wound healing in rat cornea: the role of electric currents. *FASEB J.* 19, 379–386.
- Vieira, A. C. et al. (2011). A role for electric fields in the regulation of mammalian corneal epithelial wound healing. *PLOS ONE* 6, e17411.
- Zhao, M. et al. (2006). Electrical signals control wound healing through phosphatidylinositol-3-OH kinase-γ and PTEN. *Nature* 442, 457–460.

---

## 6. Reproducibility & Frozen Artifact Manifest

All tables and figures regenerate deterministically from committed JSON archives (zero hardcoded outputs):

| Archive | Command | Scope |
| --- | --- | --- |
| `packages/epithelium-solver/runs/cornea/result.json` | `episolver cornea` | Ohmic H2 (`7/8`) |
| `packages/epithelium-solver/runs/cornea-electrodiffusive/result.json` | `episolver cornea --electrodiffusive` | GHK shunts H2b (`5/6` + Vieira fluxes) |
| `packages/epithelium-solver/runs/cornea-probe-forward/result.json` | `episolver cornea --vibrating-probe` | 3D Laplace probe `VP1`–`VP3` (`3/3`) |
| `packages/epithelium-solver/runs/scaling-benchmark/result.json` | `episolver benchmark` | `100 → 10,000` cells + skin (`2/2`) |
| `packages/epithelium-solver/runs/skin-rivals-c/result.json` | `episolver skin-rivals --rival-c` | Skin Rival A vs. C (`R3c` PASS; `R1c` honest FAIL) |
| `packages/bio-compiler/runs/phase3-cornea/result.json` & `phase3-cornea-d5/` | `biocompiler phase3-cornea [--d5-followup]` | Fisher CRLB `D1`–`D5` + `C1` vs. `C2` |
| `packages/bio-compiler/runs/phase3-cornea-c3c4/result.json` | `biocompiler phase3-cornea-rivals` | 3-way `C1` vs. `C3` vs. `C4` (`1.576 bits`) |
| `packages/bio-compiler/runs/phase3-metrology/result.json` | `biocompiler phase3-metrology` | Degenerate `30 mV` sensor ranking |
| `packages/bio-compiler/runs/empirical-chen2024/result.json` | `biocompiler replay-chen2024 --source fig4.xlsx` | Public Chen 2024 Fig. 4 audit (`158` pairs) |
| `packages/bio-compiler/runs/empirical-chen2024-fig3/result.json` | `biocompiler replay-chen2024-fig3 --source fig3.xlsx` | Public Chen 2024 Fig. 3b/3f audit (`60` patched, `110` Fura-2) |
| `packages/bio-compiler/runs/empirical-cole2019-cv/result.json` | `biocompiler replay-cole2019-cv` | Cole 2019 Table S1 multi-day CFPS CV contract |
| `docs/figures/paper/fig1`–`fig6` + `manifest.json` | `python3 scripts/build_paper_figures.py` | Publication vector SVGs + SHA-256 manifest |
| Full 6-package verification (`166` automated tests) | `python3 scripts/verify_all.py` | Clean-checkout lint, test, SVG & dashboard check |
