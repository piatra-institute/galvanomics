# galvanomics: rat corneal epithelium wound model (held-out study H2)

Written 2026-12-02, **before** running any corneal simulation. Every baseline parameter carries a source verdict (`V` read at primary source, `P` secondary, `U` modelling choice/assumed), and every held-out prediction rule is fixed here before execution.

## Why rat cornea

Skin (`H1`, `docs/discriminating-experiment.md`) stacks three confounders on top of each other: unknown drug penetration across the stratum corneum, unknown scalpel wound width, and a `320 × 700 µm` Kelvin probe broader than the model's `106 µm` space constant.

Rat corneal epithelium removes all three:
1. **No stratum corneum** — tear fluid directly bathes the apical membrane.
2. **Point-resolution vibrating probe** (platinum-black tip ~50 µm above the surface) measuring outward electrical current density ($\mu\text{A/cm}^2$) directly at the wound edge.
3. **Zero-parameter bath-substitution & blocker tests** (`Na⁺-free` and `Cl⁻-free` apical tear solutions, `furosemide` NKCC1 block, `DIDS` Cl⁻ channel block, `apical ouabain`, `aminophylline`) all measured on the same Sprague-Dawley rat preparation in Reid et al. 2005 (`PMC1459277`) and Vieira et al. 2011 (`PMC3045448`).

## Primary-source baseline anatomy, baths, and physiology

| Parameter | Value in model | Basis | Verdict |
| --- | --- | --- | --- |
| Epithelial thickness `h` | 50 µm | Mammalian/rat corneal epithelium ~50 µm (Reid 2005 `PMC1459277`, citing Chiang 1992 / Klyce 1972) | V |
| Intact transepithelial potential (TEP) | 30.0 mV (basal/stroma positive) | 25–35 mV across ~50 µm, inside positive (Reid 2005 `PMC1459277`); 25–45 mV (Vieira 2011 `PMC3045448`) | V |
| Intact mammalian Na⁺ / Cl⁻ current split | 50% Na⁺ absorption / 50% Cl⁻ secretion | "approximately equal contributions of inwardly directed sodium transport towards the stroma and outwardly directed chloride transport into the tears" (Vieira 2011 `PMC3045448`, citing Klyce 1975) | V |
| Intact intracellular `[Cl⁻]i` | 35.0 mM | Maintained above electrochemical equilibrium (~25–40 mM) by basolateral NKCC1 (Klyce 1975; Bonanno) | P |
| Paracellular tight-junction resistance `R_t` | 2,000 Ω·cm² (sensitivity: 1,000 and 4,000) | High-resistance superficial tight-junction barrier (Klyce 1972 `J Physiol` 226:407; ~kΩ·cm² range) | P / U |
| Normal Artificial Tear Solution (ATS / BSS) | `Na+ 153.1`, `K+ 5.1`, `Cl- 131.34`, impermeant anion `m 26.86` mM | Reid 2005 `PMC1459277` Methods: 122.18 NaCl, 5.1 KCl, 1.05 CaCl₂, 0.98 MgCl₂, 2.96 Na₂HPO₄, 25 NaHCO₃ (exact monovalent charge balance = 158.2 mM) | V |
| Na⁺-free apical ATS | `Na+ 0.0`, `choline+ 153.1` (impermeant, `d_free 1.1e-9`), `K+ 5.1`, `Cl- 131.34`, `m 26.86` mM | Reid 2005 `PMC1459277` Methods: Na⁺ replaced by choline chloride + choline bicarbonate; basal/stromal bath unchanged | V |
| Cl⁻-free apical ATS | `Na+ 153.1`, `K+ 5.1`, `Cl- 0.0`, `m 158.2` mM (methanesulfonate) | Reid 2005 `PMC1459277` Methods: 131.34 mM Cl⁻ replaced by 131.34 mM methanesulfonic acid; basal/stromal bath unchanged | V |
| Basolateral `Na/K-ATPase` & `KLeak` | `pump_alpha = 3.0e-7 mol/m²/s`, `KLeak = 5.0e-16 m²/s` | Set strictly from intact baseline feasibility at `R_t = 2,000 Ω·cm²` (zero wound/drug data): BETSE's `1e-7 / 5e-17` depolarizes `V_ap` to `-31 mV > E_Cl (-35.3 mV)` and saturates the pump (`[Na+]i > 50 mM`), making intact `30 mV` + `35 mM [Cl-]i` Cl⁻ secretion thermodynamically impossible; `3e-7 / 5e-16` restores physiological intact `V_ap ≈ -51 mV`, `V_bl ≈ -81 mV` (Klyce 1972: ~`-50 / -80 mV`) and `[Na+]i ≈ 12.4 mM` | U / intact physics |
| Impermeant species (`m`, `p`, `ch`) | `base_d = 0.0` | Closed active+passive steady state for `Na+`, `K+`, `Cl-` with zero drift | U |
| Tissue footprint & circular wound | 1.6 mm hex sheet (30×30 prisms, radius 27 µm), circular wound radius 200 µm; bath thicknesses 200 µm apical / 200 µm basal (stroma) | Sized so sheet exceeds wound footprint and runs cleanly with direct sparse solve; sensitivity to bath thickness reported | U |

## Baseline-only calibration (strictly intact normal cornea)

Three transport parameters are uniquely solved from the **intact single-column zero-current, zero-flux steady state** under normal ATS—with **zero** reference to any wounded cornea or pharmacological measurement:
1. **Apical `NaLeak` (`max_d`)** — set so apical Na⁺ absorption supplies 50% of the intact transcellular current at `TEP = 30.0 mV` (`phi_apical - phi_basal = -30.0 mV`).
2. **Apical `ClLeak` (`max_d`)** — set so apical Cl⁻ secretion supplies the other 50% of the intact transcellular current at `TEP = 30.0 mV`.
3. **Basolateral `nkcc_alpha` (`mol/m²/s`)** — set so basolateral NKCC1 Cl⁻ loading exactly balances apical Cl⁻ efflux at steady-state intracellular `[Cl⁻]i = 35.0 mM`.

### Pre-incubation equilibration (modelling Reid 2005 / Vieira 2011)
In Reid 2005 (eye drops 4 h before enucleation, maintained in treated ATS) and Vieira 2011 (20 min drug immersion before wounding), intracellular ion concentrations relax to their post-treatment steady state *before* the wound is made. Each intervention therefore solves the intact column to steady-state concentrations (equivalent to 20–30 min pre-incubation, capped at 1,800 s of intact relaxation), initializes the 3D tissue at that equilibrated state, applies the circular wound, and measures the **outward wound-edge electrical current density** (`J_wound`, $\mu\text{A/cm}^2$, total outward shunt current divided by wound area, alongside radial edge-ring bath current density as a secondary diagnostic).

## Pre-registered checks (`C1`–`C2` and held-out `H2_*`), fixed 2026-12-02 before running

| Id | Check | Intervention (zero tuning to held-out data) | Measured (primary source) | Pass rule (fixed before running) |
| --- | --- | --- | --- | --- |
| **COR1** | Conservation | All corneal runs: Kirchhoff residual and charge conservation | exact physics | KCL $\le 10^{-9}$, charge $\le 10^{-6}$ |
| **COR2** | Baseline calibration accuracy | Intact normal ATS steady state | Target `TEP = 30 mV`, `[Cl⁻]i = 35 mM`, `50/50 Na⁺/Cl⁻` | TEP within `± 0.5 mV`, `[Cl⁻]i` within `± 0.5 mM`, Na⁺ fraction within `50 ± 2%` |
| **H2_na_free** | Na⁺-free apical ATS | `[Na+]_ap = 0`, `[choline+]_ap = 153.1 mM` | **`-60.5%`** (`39.5%` of normal, `n = 8, P < 0.03`, Reid 2005 `PMC1459277`) | Predicted reduction between `-35%` and `-85%` (correct sign + magnitude within ±25 percentage points) |
| **H2_cl_free** | Cl⁻-free apical ATS | `[Cl-]_ap = 0`, `[m]_ap = 158.2 mM` | **`+137%`** (`237%` of normal, `n = 12, P < 0.001`, Reid 2005 `PMC1459277`) | Predicted increase `>= +40%` (correct large positive direction; exact magnitude reported) |
| **H2_furosemide** | Furosemide (20 µM) | `basolateral.nkcc_alpha = 0` (NKCC1 blocked, pre-equilibrated) | **`-36%`** (`n = 10, P < 0.01`, Reid 2005 `PMC1459277`; intact TCPD `-72%`) | Predicted reduction between `-15%` and `-65%` (correct sign + magnitude within ±25–30 percentage points) |
| **H2_dids** | DIDS (200 µM) | `apical ClLeak = 0` (Cl⁻ channel blocked) | **"almost halved"** (`~-50%`, `P < 0.03`, Vieira 2011 `PMC3045448`) | Predicted reduction between `-25%` and `-75%` |
| **H2_ouabain_apical** | Topical apical ouabain (2 mM) | Block apical `pump_alpha` only (basolateral pump shielded by intact tight junctions) | **No significant effect** (`P > 0.09, n = 7`, Reid 2005 `PMC1459277`) | `|change| <= 5%` (basolateral ouabain also reported as negative control) |
| **H2_aminophylline** | Aminophylline (10 mM) | cAMP apical Cl⁻ activation (`3×` `ClLeak` primary; `2×` and `5×` reported) | **`+48%`** (`n = 6, P < 0.04`, Reid 2005 `PMC1459277`; intact TCPD `+188%`) | Predicted increase `>= +15%` (directional + substantial rise; fold sensitivity reported) |

Every resolved configuration is hashed with SHA-256 and saved to `packages/epithelium-solver/runs/cornea/result.json` **before** simulation runs. Failed checks remain recorded as failed with their physical cause diagnosed post hoc.

## Results (2026-12-02, frozen first run, zero tuning)

Record: `packages/epithelium-solver/runs/cornea/result.json` (`episolver cornea --workers 6`). Baseline bundle exported and validated (`tissuebundle validate` 0 errors) at `packages/epithelium-solver/data/work/cornea-rat/cornea-rat.tbundle`; standalone YAML at `packages/epithelium-solver/configs/cornea-rat.yaml`; 3D render at `docs/figures/cornea-3d.png`. Machine-checked, not human-confirmed.

**Intact baseline calibration (strictly intact normal ATS, zero wound/drug fit):**
- `d_na_apical = 1.513e-17 m²/s`, `d_cl_apical = 1.621e-16 m²/s`, `nkcc_alpha = 1.071e-7 mol/m²/s`.
- Intact 3D sheet: `TEP = 30.00 mV` (basal positive), `[Cl⁻]i = 34.96 mM`, `[Na⁺]i = 12.39 mM`, `[K⁺]i = 138.57 mM`, `V_ap = -51.49 mV`, `V_bl = -81.49 mV` (matching Klyce 1972 microelectrode voltages ~`-50 / -80 mV`), `50.0% Na⁺ / 50.0% Cl⁻` transcellular current split (`15.0 µA/cm²`).
- Untreated 3D wound outward shunt current density: `336.2 µA/cm²` (`407.4 nA` total across `0.121 mm²` wound; radial apical bath ring current `321.4 µA/cm²`, radial edge E-field `0.69 mV/mm`). Note on absolute scale: this is the 2D-sheet wound-shunt density across the 68-cell cut (`13.2×` smaller than the feeding sheet), whereas a vibrating probe `50 µm` above a wound in a 3D hemispherical immersion bath samples the diluted 3D current (`I / 2πr² ~ 15–40 µA/cm²`). All held-out comparisons therefore use the preregistered relative percentage change vs. untreated control.

**Pre-registered verdict table (7 / 8 PASS; 5 / 6 held-out interventions PASS):**

| Id | Verdict | Frozen prediction | Measured (primary source) | Intact TEP |
| --- | --- | --- | --- | --- |
| **COR1** | **PASS** | KCL `1.43e-11`, charge `1.47e-12` (31 runs) | exact physics (`<= 1e-9`, `<= 1e-6`) | — |
| **COR2** | **PASS** | `30.00 mV`, `34.96 mM [Cl⁻]i`, `50.0% Na⁺` | `30 ± 0.5 mV`, `35 ± 0.5 mM`, `50 ± 2%` | `30.0 mV` |
| **H2_na_free** | **PASS** | **`-45.7%`** | **`-60.5%`** (Reid 2005 `PMC1459277`, `n=8`) | `18.8 mV` (`-37.4%`) |
| **H2_cl_free** | **FAIL** | **`-9.1%`** (E-field `+24.0%`, TEP `+14.3%`) | **`+137.0%`** (Reid 2005 `PMC1459277`, `n=12`) | `34.3 mV` (`+14.3%`) |
| **H2_furosemide** | **PASS** | **`-38.8%`** | **`-36.0%`** (Reid 2005 `PMC1459277`, `n=10`) | `20.4 mV` (`-31.9%`) |
| **H2_dids** | **PASS** | **`-58.5%`** | **`~-50%`** ("almost halved", Vieira 2011 `PMC3045448`) | `18.8 mV` (`-37.3%`) |
| **H2_ouabain_apical** | **PASS** | **`0.0%`** | **No effect** (`P>0.09, n=7`, Reid 2005) | `30.0 mV` (`0.0%`) |
| **H2_aminophylline** | **PASS** | **`+56.2%`** (`2×: +31.6%`, `5×: +94.0%`) | **`+48.0%`** (Reid 2005 `PMC1459277`, `n=6`) | `32.3 mV` (`+7.6%`) |

**Internal controls & sensitivity (reported, not judged):**
- **Basolateral ouabain** (negative control, basolateral `pump_alpha = 0`, 30 min rundown): wound current **`-32.8%`**, intact TEP **`-33.0%`** (`20.1 mV`), `[Na⁺]i` climbs from `12.4 → 71.0 mM`.
- **Sensitivity across bath depth and tight-junction resistance:** Every one of the 5 passing held-out checks remains inside its preregistered bounds across `deep_tear_bath (1,000 µm)` (`-45.8%, -38.9%, -58.6%, 0.0%, +56.5%`), `R_t = 1,000 Ω·cm²` (`-39.1%, -46.5%, -60.0%, 0.0%, +43.6%`), and `R_t = 4,000 Ω·cm²` (`-44.6%, -27.3%, -58.4%, 0.0%, +71.2%`), while `H2_cl_free` fails consistently (`-9.1%, -13.4%, -2.3%`).

### Why `H2_cl_free` fails (post-hoc physical diagnosis)
In `H2_cl_free`, intact TEP rises `+14.3%` (`30.0 → 34.3 mV`) and the apical wound-edge electric field rises `+24.0%` (`0.691 → 0.856 mV/mm`), yet the outward wound current **drops** `-9.1%` (`336.2 → 305.6 µA/cm²`) instead of rising `+137%` as measured in Reid 2005. Three concrete physical mechanisms are exposed by this clean falsification:
1. **GHK conductance collapse + lower methanesulfonate bath conductivity:** At `[Cl⁻]_ap = 0` and depleted `[Cl⁻]i = 24.2 mM`, GHK apical Cl⁻ chord conductance drops and methanesulfonate (`d_free = 1.0e-9`) reduces apical bath conductivity by ~25%, so `I = σE` falls slightly even though `E` rises `+24%`.
2. **Missing Nernst-Planck electrodiffusion across the wound & paracellular shunt:** `solver.py` treats both the tight junctions and the wound shunt as purely **Ohmic** resistors (`G (phi_bl - phi_ap)`), completely omitting the liquid-junction and paracellular Cl⁻ diffusion EMF generated across the `131.34 mM → 0 mM` stroma-to-tear Cl⁻ concentration step (since `D_Cl = 2.03e-9 > D_methanesulfonate = 1.0e-9`, Cl⁻ diffusing stroma → tear makes the stroma more positive, adding in series with the battery).
3. **Missing physiological regulatory feedback:** Fixed `nkcc_alpha` and `d_cl_ap` omit WNK/SPAK low-`[Cl⁻]i` upregulation of NKCC1/CFTR and the wound-edge Cl⁻ flux redistribution observed directly by Vieira 2011.

Next physical step suggested by this falsification: replace the Ohmic paracellular/wound shunt in `solver.py` with full Goldman-Hodgkin-Katz electrodiffusive ion fluxes across tight junctions and wound beds so asymmetric-bath liquid-junction potentials emerge from first principles.

---

## Follow-up study H2b: ion-resolved GHK electrodiffusive shunts (fixed 2026-12-02 before running)

Written **before** implementing or running `H2b` (`runs/cornea-electrodiffusive/result.json`; the original Ohmic-shunt record `runs/cornea/result.json` remains frozen and unchanged).

### Physics upgrade (zero new free parameters)
Replace the concentration-blind Ohmic branches in `episolver/solver.py` (tight junctions and wound shunt, gated by `TightJunctions.electrodiffusive: bool = False`) with exact ion-resolved Goldman-Hodgkin-Katz electrodiffusion (`electroflux` summed over all bath ions using each ion's `d_free`):
- **Symmetric baths** ($c^{\text{ap}}_i = c^{\text{bl}}_i$): analytically reduces to the exact Ohmic conductance $G (\phi_{\text{ap}} - \phi_{\text{bl}})$, so intact baseline calibration (`COR2`) and all symmetric-bath drug runs (`furosemide`, `dids`, `ouabain_apical`, `aminophylline`) remain invariant.
- **Asymmetric baths** (`na_free`, `cl_free`, `high_k_20mM`): liquid-junction potentials ($V_{\text{LJ}}$) and ion-resolved wound fluxes ($\text{nmol/cm}^2/\text{s}$ per ion, negative = influx tear → stroma) emerge directly from Nernst–Planck physics with zero free parameters.
- **Pre-registered thermodynamic analysis:** For free-solution mobilities (`d_free`), the open-circuit liquid-junction EMF across the `131.34 → 0 mM` Cl⁻ step is $V_{\text{LJ}} = +8.29\text{ mV}$ (basal/stroma positive, because $D_{\text{Cl}} = 2.03 > D_{\text{Ms}} = 1.00\times 10^{-9}\text{ m}^2/\text{s}$), whereas for `Na⁺-free` ($D_{\text{Na}} = 1.33 > D_{\text{choline}} = 1.10$) it is $V_{\text{LJ}} = -1.92\text{ mV}$. Because $V_{\text{LJ}} = +8.29\text{ mV}$ opposes outward wound current when tight junctions and wound share identical free-solution selectivity, `H2b` explicitly tests **both** whether free-solution electrodiffusion rescues `H2_cl_free` **and** (as reported mechanistic diagnostics, not tuned to H2) how much change can come from (a) paracellular claudin ion selectivity (`P_Cl:P_Na = 10:1` vs `1:10`) and (b) acute bath switching (`preincubate_s = 0` before `[Cl⁻]i` depletes from `35 → 24 mM`).

### Pre-registered checks for H2b (fixed before running)

| Id | Check | Intervention / Observable | Primary-source benchmark | Pass rule (fixed before running) |
| --- | --- | --- | --- | --- |
| **H2b_conservation** | Conservation | All H2b runs (GHK electrodiffusive shunts) | exact physics | KCL $\le 10^{-9}$, charge $\le 10^{-6}$ |
| **H2b_symmetric_invariance** | Exact Ohmic limit | Symmetric-bath runs (`normal`, `furosemide`, `dids`, `ouabain_apical`, `aminophylline`) vs Ohmic H2 | analytical identity | every symmetric-bath wound current within `± 0.1%` of Ohmic H2 |
| **H2b_na_free** | Na⁺-free apical ATS (GHK shunts) | `[Na+]_ap = 0, [choline+]_ap = 153.1 mM` | **`-60.5%`** (Reid 2005 `PMC1459277`) | `-85%` to `-35%` |
| **H2b_cl_free** | Cl⁻-free apical ATS (GHK shunts, zero free params) | `[Cl-]_ap = 0, [m-]_ap = 158.2 mM` | **`+137%`** (Reid 2005 `PMC1459277`) | `>= +40%` (same rule as H2; failure proves passive free-solution electrodiffusion alone cannot explain `+137%`) |
| **H2b_cl_influx** | Untouched ion-specific flux (normal ATS) | Ion-resolved `Cl⁻` flux at wound shunt | Large sustained **inward `Cl⁻` flux** carrying the largest share of wound current (Vieira 2011 `PMC3045448` Fig 6, 7B) | Net `Cl⁻` flux is **inward** (`< 0` outward) AND `|I_Cl| > |I_Na|` (`> 50%` of outward electrical wound current) |
| **H2b_high_k_reversal** | Untouched ion-specific flux (`20 mM K⁺` ATS) | Apical `[K+] = 20.0 mM, [Na+] = 138.2 mM` (basal `5.1 mM K⁺`) | Wound `K⁺` flux reverses from efflux in normal ATS (`5.1 mM`) to sustained **inward `K⁺` influx** in `20 mM K⁺` ATS (Vieira 2011 `PMC3045448` Fig 4C) | Normal ATS wound `K⁺` flux is outward (`> 0`) AND `20 mM K⁺` ATS wound `K⁺` flux reverses to **inward** (`< 0`) |

Reported diagnostics (not judged): anion-selective (`10:1`) and cation-selective (`1:10`) tight junctions on `na_free` and `cl_free`, acute (`0 s` pre-incubation) vs. 30-min pre-equilibrated `cl_free` and `na_free`, and wound-center vs. wound-edge shunt current density profiles.

### H2b Results (2026-12-02, frozen first run, zero tuning)

Record: `packages/epithelium-solver/runs/cornea-electrodiffusive/result.json` (`episolver cornea --electrodiffusive --workers 6`). Original H2 record (`runs/cornea/result.json`) unchanged. Machine-checked, not human-confirmed.

**Pre-registered H2b verdict table (5 / 6 PASS; both untouched Vieira 2011 ion-flux tests PASS):**

| Id | Verdict | Frozen prediction | Benchmark (primary source) |
| --- | --- | --- | --- |
| **H2b_conservation** | **PASS** | KCL `1.94e-11`, charge `1.30e-12` (14 runs) | `<= 1e-9`, `<= 1e-6` |
| **H2b_symmetric_invariance** | **PASS** | max diff `1.4e-12%` across all 5 symmetric-bath runs | `<= 0.1%` |
| **H2b_na_free** | **PASS** | **`-44.8%`** (intact TEP `17.7 mV`) | **`-60.5%`** (Reid 2005) |
| **H2b_cl_free** | **FAIL** | **`-10.9%`** (intact TEP **`46.2 mV`**, `+54%`; E-field `+21.5%`) | **`+137.0%`** (Reid 2005) |
| **H2b_cl_influx** | **PASS** | `Cl⁻` outward flux **`-1.832 nmol/cm²/s`** (**inward**), carrying **`52.6%`** of outward wound current (`Na⁺: 40.2%`, `m⁻: 5.3%`, `K⁺: 2.0%`) | Inward `Cl⁻` flux carrying largest share (Vieira 2011 Fig 6, 7B) |
| **H2b_high_k_reversal** | **PASS** | `K⁺` outward flux reverses from **`+0.069`** (`5.1 mM`) to **`-57.35 nmol/cm²/s`** (`20 mM`, inward); total wound current `-4.4%` | `K⁺` efflux reverses to sustained influx (Vieira 2011 Fig 4C) |

Additionally, across every H2b run the outer wound edge (`r >= 0.5 R`) carries `2.13×` higher outward current density than the inner wound center (`389.1` vs `183.0 µA/cm²` in normal ATS), matching Reid 2005 Fig 3E's edge peak purely from 3D geometry.

**Mechanistic proof table for `H2_cl_free` (reported diagnostics, not judged):**

| Passive mechanism tested on `Cl⁻-free` ATS | Intact TEP (mV) | `[Cl⁻]i` (mM) | Wound current Δ% |
| --- | --- | --- | --- |
| H2 Ohmic shunt | `34.3` | `24.2` | **`-9.1%`** |
| H2b GHK free-solution (`0` free params) | `46.2` | `26.8` | **`-10.9%`** |
| H2b + 10:1 anion-selective tight junctions | `56.0` | `29.2` | **`+2.9%`** |
| H2b + 10:1 cation-selective tight junctions | `36.4` | `24.6` | **`-27.1%`** |
| H2b + acute `0 s` switch (no `[Cl⁻]i` depletion) | `51.0` | `35.0` | **`+5.9%`** |

**Conclusion from H2 + H2b:** Fixed-conductance GHK + NKCC1 electrophysiology quantitatively predicts **7 independent held-out corneal observables** (`Na⁺-free`, `furosemide`, `DIDS`, `apical ouabain`, `aminophylline`, normal `Cl⁻` wound influx dominance, and `20 mM K⁺` flux reversal) with zero fit to wound or drug data. At the same time, H2b **rules out passive liquid-junction / driving-force explanations of `Cl⁻-free` (`+137%`)**: at a short-circuited wound (`V_ap ≈ -80 mV ≈ -3 RT/F`), `exp(-3) = 0.05` limits passive relief from removing external `[Cl⁻]_ap` to `~19%`, which is offset by the `+8.29 mV` stroma-positive Cl⁻/methanesulfonate liquid-junction EMF and lower bath conductivity. Reproducing Reid 2005's `+137%` surge therefore requires active low-`[Cl⁻]` upregulation of Cl⁻ transport (e.g. WNK/SPAK → NKCC1/CFTR or wound-edge channel recruitment as observed in Vieira 2011).
