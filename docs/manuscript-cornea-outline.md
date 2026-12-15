# Manuscript Outline: Falsifiable 3D Bioelectric Modeling of Rat Corneal Wound Currents

> **Superseded by Full Preprint:** This working outline has been expanded into the complete benchmark manuscript in [docs/manuscript-cornea.md](manuscript-cornea.md) (print-ready vector PDF: `docs/preprint-cornea.pdf`), including Figure 6 (`VP1`–`VP3` 3D finite-depth Laplace vibrating-probe study) and the blinded `biocompiler prospective-freeze` / `prospective-score` CLI workflow. Retain this file only as a compact structural index.

**Working Title:** *Falsifiable 3D Electrodiffusive Bioelectric Modeling Separates Passive Liquid-Junction Physics from Active Chloride-Regulated Transport in Corneal Wound Currents*  
**Target Venues:** *PLOS Computational Biology*, *eLife* (Tools and Resources / Research Article), or *Biophysical Journal*  
**Status:** Draft structure keyed directly to frozen run records and vector figures (`docs/figures/paper/fig1`–`fig4`) · **Prospective blinded validation:** `0` completed (companion protocol in [docs/cornea-prospective-protocol.md](cornea-prospective-protocol.md))

---

## Abstract (~250 words)

- **Context:** Endogenous corneal wound electric currents drive directional epithelial migration, yet computational bioelectric models are rarely evaluated against held-out multi-drug pharmacological interventions or benchmarked against simpler zero-dimensional (0D) voltage rules.
- **Approach:** We built `episolver`—a conservative 3D polarized prism epithelial solver coupling Goldman–Hodgkin–Katz (GHK) membrane electrodiffusion, Na⁺/K⁺-ATPase energetics, NKCC1 cotransport, voltage-gated gap junctions, and ion-resolved electrodiffusive tight junctions and wound shunts—and calibrated it strictly to intact normal rat corneal physiology (`TEP = 30.0 mV`, `[Cl⁻]i = 35.0 mM`, `50/50 Na⁺/Cl⁻` share) with zero fitting to wound or drug measurements.
- **Results:**
  1. Against six published pharmacological and bath-substitution interventions (Reid et al. 2005; Vieira et al. 2011), the fixed-conductance 3D solver (`C1`) cleared **5 / 6** pre-registered criteria (`Na⁺-free -44.6%`, `furosemide -38.7%`, `DIDS -58.3%`, `apical ouabain 0.0%`, `aminophylline +54.7%`) and **2 / 2** untouched ion-specific flux tests (`Cl⁻` carrying `52.6%` of wound current; `K⁺` reversing from `+0.069` to `-57.35 nmol/cm²/s` in `20 mM K⁺`). A post-hoc 0D proportional-TEP comparator cleared 4 / 6 on Ohmic H2, with **aminophylline (`+56.2%` 3D vs. `+7.6%` 0D vs. `+48%` measured)** isolating the value of 3D series-resistance modeling.
  2. Crucially, passive electrodiffusion (`C1`) **failed** `Cl⁻-free` apical tear substitution (`-10.7%` vs. `+137%` measured, bounded `-27.1%` to `+5.9%` across `10:1` tight-junction selectivity), quantitatively falsifying liquid-junction and driving-force explanations.
  3. Testing active regulatory rivals eliminated global intracellular low-`[Cl⁻]i` WNK/SPAK (`C2`, which breaks `Na⁺-free` and flips `furosemide`), leaving two mechanisms that jointly pass **6 / 6** benchmarks with `0.0%` collateral shift: external-`[Cl⁻]_ap`-gated `Cl⁻`/NKCC1 recruitment (`C3`, `3.25×`) and ENaC `Cl⁻` self-inhibition relief (`C4`, `7.08×`, Collier & Snyder 2009).
  4. Fisher-information identifiability analysis (`D1`–`D5`) proved that wound pharmacology and bioenergetics alone leave Na⁺/K⁺-ATPase rate unidentifiable (`CRLB 86%`) until intracellular `[Na⁺]i` is added (`D5`: `κ = 6.65`, max `CRLB 16.1%`, noisy synthetic recovery max error `7.78%`). Experimental design optimization identified intact-sheet `O₂`/ATP respirometry (`I4`: `1.576 / 1.585 bits`, `-6.8%` vs. `+20.2%` vs. `+59.8%`) and paired `Cl⁻-free + DIDS`/`furosemide` vs. `amiloride` vibrating-probe assays (`>150%` opposite-sign splits) as decisive prospective tests.
- **Significance:** Preserving model failures alongside successes, quantifying 0D comparators, and auditing experimental identifiability and sensor metrology (`1.581 bits` for ATP respirometry vs. `0.025 bits` for `19 mV` single-trial voltage FLIM) turns bioelectric simulation into an auditable experimental-design engine.

---

## 1. Introduction

1. **The biological problem:** Corneal epithelial wound currents (`~20–50 µA/cm²` outward at the wound margin, Reid et al. 2005 *FASEB J*; Vieira et al. 2011 *PLOS ONE*) are among the best-characterized multi-drug bioelectric datasets in mammalian tissue, with quantitative responses to ion substitution (`Na⁺-free`, `Cl⁻-free`, high `K⁺`), cotransporter block (`furosemide`), apical `Cl⁻` block (`DIDS`), pump inhibition (`ouabain`), and cAMP activation (`aminophylline`).
2. **The modeling gap:** Existing bioelectric simulators (e.g., 2D single-compartment BETSE) lack opposing apical/basolateral fluid baths separated by tight junctions and cannot represent transepithelial short-circuit wound currents. Meanwhile, most computational biology papers publish only post-hoc fits without pre-registered tolerances, 0D baselines, or formal parameter identifiability checks.
3. **Our contribution:**
   - Conservative 3D polarized prism solver (`episolver`) with exact KCL (`<= 1e-11`), exact charge-consistent concentration updates (`<= 1e-12`), thermodynamic Layer 0 ATP/dissipation accounting (`episolver.energetics`), and ion-resolved GHK paracellular/wound shunts.
   - Pre-registered retrospective benchmark (`H2`, `H2b`) explicitly compared against a 0D proportional-TEP comparator (responding directly to [docs/project-critique.md](project-critique.md)).
   - Structured falsification loop (`C1` → `C2` eliminated → `C3` vs. `C4` separated), Fisher CRLB identifiability (`D1`–`D5`), realistic sensor metrology analysis (`FLIM` vs. `patch` vs. `ATP` respirometry), and laptop-class `100 → 10,000`-cell scaling.

---

## 2. Methods

### 2.1 3D Polarized Epithelial Solver & Conservation Laws
- Hexagonal prism monolayer (`30 × 30` cells, `50 µm` height, `200 µm` circular central wound, `200 µm` apical tear and basolateral stromal bath sheets) coupled by backward-Euler sparse Kirchhoff solves (`spsolve`) and chord-linearized GHK membrane fluxes.
- Verbatim BETSE-ported `electroflux`, `pump_nak`, voltage-gated `GapJunctionGate`, plus thermodynamic `nkcc_flux` (`Na⁺–K⁺–2Cl⁻`).
- Upgrade from Ohmic tight junctions/wound shunts (`H2`) to ion-resolved GHK electrodiffusive shunts (`H2b`) with zero new free parameters and exact Ohmic invariance on symmetric baths (`< 1.4e-12%`, reference SHA-256 verified against frozen Ohmic archive).
- **Thermodynamic Layer 0 accounting (`episolver.energetics`):** Exact instantaneous passive membrane dissipation, pump hydrolysis (`ΔG_ATP`), NKCC1 dissipation, gap-junction dissipation, tight-junction/shunt/bath Joule heating; verified First Law balance and Second Law non-negativity.

### 2.2 Intact-Only Baseline Calibration (Zero Fitting to Wound or Drug Data)
- Five physiological targets from intact rat cornea in normal Artificial Tear Solution (ATS): `TEP = 30.0 mV`, `[Cl⁻]i = 35.0 mM`, `50/50` Na⁺/Cl⁻ transcellular current split, `R_t = 2,000 Ω·cm²`, `α_NaK = 3 × 10⁻⁷ mol/(m²·s)`.
- Yields unique intact baseline (`V_ap = -51.5 mV`, `V_bl = -81.5 mV`, `[Na⁺]i = 12.38 mM`, `I_intact = 15.0 µA/cm²`, `ATP = 4.31 µW/cm²`).

### 2.3 Pre-Registered Benchmarking, 0D Comparator & Rival Formulations
- Fixed tolerances documented in `docs/plan.md` and `docs/cornea.md` prior to running; frozen records (`runs/cornea/result.json`, `runs/cornea-electrodiffusive/result.json`) never overwritten (`--overwrite` guard).
- **0D Proportional-TEP Comparator:** `ΔI_0D% = 100 × (TEP_intact,treated / TEP_intact,control - 1)` computed from the identical frozen simulations.
- **Active Low-`[Cl⁻]` Rivals:**
  - `C2`: intracellular `[Cl⁻]i`-gated WNK/SPAK Hill upregulation (`K_half = 25 mM`, `n = 2`).
  - `C3`: apical extracellular `[Cl⁻]_ap`-gated `Cl⁻` channel + `NKCC1` upregulation (`F_max = 3.25×`).
  - `C4`: apical extracellular `[Cl⁻]_ap` relief of ENaC `Cl⁻` self-inhibition (`F_max = 7.08×`, Collier & Snyder 2009 *JBC*).

### 2.4 Fisher Information Identifiability, Mutual Information Planner & Metrology Contracts
- Log-parameter Fisher Information Matrix `F = J^T Σ⁻¹ J` and Cramér–Rao Lower Bounds (`CRLB = sqrt(diag(F⁻¹))`) across experimental designs `D1`–`D5` (`biocompiler.identifiability`), plus noisy nonlinear least-squares recovery from `±30%` perturbed initial guesses.
- Exact Gaussian mixture mutual information `I(H; Y)` [bits] (`biocompiler.planner`) and three-valued (`PASS` / `FAIL` / `UNKNOWN`) observation-contract auditing (`biocompiler.contracts`) with explicit handling of unanchored/offset ratios (hardened per `docs/project-critique.md`).

### 2.5 Empirical Data-Audit Companion (Chen et al. 2024 Replay) & Scaling Benchmark
- Byte-for-byte reproducible verification of published Nature Figure 4 paired migration workbook (`n = 158` paired rows, SHA-256 verified, `docs/reproduce-chen2024.md`).
- Isolated-process `100 → 10,000`-cell `Epithelium` and 3D polyhedral `SkinModel` benchmarks (`runs/scaling-benchmark/result.json`).

---

## 3. Results

### 3.1 Held-Out Multi-Drug Performance & Where 3D Physics Beats 0D Voltage Scaling (**Figure 1**)
- **Figure 1** (`docs/figures/paper/fig1_cornea_h2_vs_tep0d.svg`): Side-by-side comparison of Published, 0D Intact-TEP Comparator, 3D Passive `C1`, and 3D Active `C3` across all 6 Reid/Vieira drugs.
- **Exact conservation:** `KCL <= 1.94e-11`, `charge <= 1.63e-12` across all `H2` (31 runs), `H2b` (14 runs), and `C3/C4` (17 runs) simulations.
- **5 / 6 retrospective passes + 2 / 2 Vieira ion-flux passes:** Highlight `H2_aminophylline` (`+56.2%` Ohmic / `+54.7%` GHK vs. `+48%` measured; 0D comparator gives only `+7.6%` because cAMP-activated `Cl⁻` channels cut transcellular series resistance at nearly fixed open-circuit EMF).
- **Sensitivity & spatial diagnostics:** All 5 passes remain inside bounds across `1,000 µm` tear bath, `R_t ∈ [1000, 4000] Ω·cm²`, and edge-shunt vs. total-wound current summaries (`-10.84%` edge vs. `-10.90%` whole-wound on `H2b_cl_free`).

### 3.2 Quantitative Falsification of Passive `Cl⁻-Free` Explanations (**Figure 1**)
- Passive GHK `C1` fails `H2_cl_free` at `-10.7%` (`H2b`: `-10.9%`), staying within `[-27.1%, +5.9%]` across `10:1` anion/cation tight-junction selectivity and `0 s` acute bath switches—even though intact TEP climbs to `46–56 mV`.
- Physical mechanism of failure: `0 mM` apical `Cl⁻` lowers apical tear conductivity (`-25%`) and GHK apical `Cl⁻` conductance faster than the open-circuit EMF rises, proving passive electrodiffusion cannot account for Reid's `+137%` surge.

### 3.3 Parameter Identifiability Across Five Experimental Designs (**Figure 2**)
- **Figure 2** (`docs/figures/paper/fig2_cornea_identifiability_d1_d5.svg`): CRLB heatmap (`D1`–`D5`) and `D5` noisy synthetic recovery.
- Key biophysical finding: `D1` (intact TEP: rank `1/5`), `D2` (+ 4 drugs: `κ = 189.6`, max CRLB `631%`), `D3` (+ `V_ap`, `[Cl⁻]i`: `κ = 27.9`, max CRLB `89.5%`), and `D4` (+ ATP respirometry & furosemide TEP: `κ = 32.1`, max CRLB `86.1%`) all leave `α_NaK` unidentifiable because pump rate and cytoplasmic `[Na⁺]i` trade off. Adding `[Na⁺]i` (`D5`) collapses `κ` to `6.65`, max CRLB to `16.1%`, and achieves `0.44%–7.78%` recovery error across all five transport parameters under synthetic noise.

### 3.4 Eliminating `C2` and Separating Surviving Rivals `C3` vs. `C4` (**Figure 3**)
- **Figure 3** (`docs/figures/paper/fig3_cornea_rivals_c1_c3_c4.svg`): 3-way rival discrimination across untouched perturbations.
- Global intracellular low-`[Cl⁻]i` WNK/SPAK (`C2`) reaches only `+80.5%` on `Cl⁻-free` while destroying `Na⁺-free` (`-0.8%`) and inverting `furosemide` (`+16.8%`).
- External-`[Cl⁻]_ap`-gated `C3` (`3.25×` `Cl⁻`/NKCC1) and `C4` (`7.08×` ENaC disinhibition) both hit `+133.6%` / `+133.9%` with **`0.0%` collateral shift** (`6 / 6` H2 pass).
- **Decisive untouched assays:**
  - Single-assay winner: **`I4` intact-sheet `O₂`/ATP respirometry** (`1.576 / 1.585 bits`: `-6.8%` `C1` vs. `+20.2%` `C3` vs. `+59.8%` `C4`).
  - Zero-new-hardware vibrating-probe pair: `Cl⁻-free + DIDS`/`furosemide` (`-60%` `C3` vs. `+93–100%` `C4`) paired with `Cl⁻-free + amiloride` (`+109%` `C3` vs. `-43%` `C4`).

### 3.5 Experimental Metrology Value & `100 → 10,000`-Cell 3D Scaling (**Figure 4**)
- **Figure 4** (`docs/figures/paper/fig4_metrology_and_scaling.svg`):
  - **Panel A (Metrology):** Across three biophysically distinct corneas sharing exact `30.0 mV` intact TEP (`R_t = 1000, 2000, 4000 Ω·cm²`), `I(H; Y)` spans `1.581 bits` (ATP respirometry), `1.574 bits` (`0.5 mV` patch clamp), `1.570 bits` (absolute vibrating probe), `0.495 bits` (`3.5 mV` calibrated within-cell FLIM), `0.025 bits` (`19 mV` single-trial between-cell FLIM, Lazzari-Dean et al. 2019), and `0.000 bits` (TEP alone).
  - **Panel B (Scaling):** Wall-clock step time, empirical power-law exponent `β`, and isolated peak RSS from `100` to `10,000` 3D epithelial cells plus 3D polyhedral skin reference benchmarks (`runs/scaling-benchmark/result.json`).

### 3.6 Cross-Tissue Generalization: Skin Wound Failure & Rival A vs. Rival C (**Supplementary Figure S1 / Figure 5**)
- Brief comparative box referencing `docs/figures/paper/fig5_skin_rivals_a_vs_c.svg` and `docs/discriminating-experiment.md`: demonstrates the same failure-driven workflow on mouse skin (`H1` `97%` vs. `64%`, `320 × 700 µm` Kelvin probe width sweep, elimination of `Rival B/B2`, and `Rival A` vs. `Rival C` opposite-sign far-band split).

---

## 4. Discussion & Explicit Limitations

1. **Retrospective vs. prospective evidence:** All six Reid/Vieira drugs were published prior to simulation; hence `H2`/`H2b` are retrospective benchmarks, and the prospective blinded validation counter remains **`0`** until an independent lab executes [docs/cornea-prospective-protocol.md](cornea-prospective-protocol.md).
2. **Electrode forward-model gap:** Current corneal summaries evaluate wound-shunt current density (`edge` and `total`) rather than a 3D extracellular dipole-probe kernel at exact standoff distance; this will be locked per partner rig before prospective unblinding.
3. **Time-scale separation:** Simulations resolve acute electrodiffusive steady states (`2–20 s`), omitting minute-to-hour cell migration, wound edge retraction, and transcriptional remodeling.
4. **Broad historical acceptance windows & biological variance:** Idealized normal-approximation power calculations (`n ~ 1`) understate real inter-cornea biological variance; partner protocols therefore specify `n = 5–6` independent corneas/arm.
5. **Reproducibility & audit hardening:** Explicit separation of software audits, retrospective benchmarks, in-silico rehearsals, and prospective blinded tests; non-overwriting run archives; offline-verifiable Chen 2024 replay (`docs/reproduce-chen2024.md`).

---

## 5. Data, Software & Reproducibility Availability

- Full monorepo with pinned `uv.lock` environments, CI workflow (`.github/workflows/ci.yml`), declarative mechanism/contract compiler (`biocompiler compile`), and one-command figure regeneration (`python3 scripts/build_paper_figures.py` → `docs/figures/paper/manifest.json`).
- Frozen run archives with SHA-256 digests:
  - `packages/epithelium-solver/runs/cornea/result.json` (`H2`)
  - `packages/epithelium-solver/runs/cornea-electrodiffusive/result.json` (`H2b`)
  - `packages/epithelium-solver/runs/scaling-benchmark/result.json` (`SC1`–`SC2`)
  - `packages/bio-compiler/runs/phase3-cornea/result.json` (`D1`–`D4`, `C1` vs. `C2`)
  - `packages/bio-compiler/runs/phase3-cornea-d5/result.json` (`D5`)
  - `packages/bio-compiler/runs/phase3-cornea-c3c4/result.json` (`C1` vs. `C3` vs. `C4`)
  - `packages/bio-compiler/runs/phase3-metrology/result.json` (sensor metrology)
  - `packages/bio-compiler/runs/empirical-chen2024/result.json` (Chen et al. 2024 Fig. 4 replay)
