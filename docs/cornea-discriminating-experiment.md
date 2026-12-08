# galvanomics: Corneal Cl⁻-Free Surge (+137%) — What Would Decide Between Rival Mechanisms

Written 2026-12-08 from frozen `30 × 30` 3D electrodiffusive corneal simulations (`packages/epithelium-solver/runs/cornea/result.json`, `runs/cornea-electrodiffusive/result.json`, `packages/bio-compiler/runs/phase3-cornea/result.json`, `runs/phase3-cornea-c3c4/result.json`). Machine-checked, not yet tested on a new wet-lab experiment. Sibling partner memo to `docs/discriminating-experiment.md` (skin).

## The Puzzle

Calibrated strictly to intact normal rat corneal physiology (`TEP = 30.0 mV`, `[Cl⁻]i = 35.0 mM`, `50/50 Na⁺/Cl⁻`, Reid et al. 2005 *FASEB J* `PMC1459277`), the fixed-conductance 3D GHK solver (`Rival C1`) reproduces:
- `5 / 6` held-out pharmacological & bath-substitution interventions (`Na⁺-free -44.6%`, `furosemide -38.7%`, `DIDS -58.3%`, `apical ouabain 0.0%`, `aminophylline +54.7%`), where `aminophylline` cleanly separates the 3D wound model (`+54.7%`) from a trivial 0D intact-TEP proportional baseline (`+7.6%`, noted in `docs/project-critique.md`);
- **both** untouched Vieira et al. 2011 (`PMC3045448`) ion-specific wound-flux signatures (inward `Cl⁻` carrying `52.6%` of wound current; `K⁺` reversing from outward to inward in `20 mM K⁺`).

Yet in `Cl⁻-free` apical Artificial Tear Solution (ATS), Reid et al. measured a **`+137%` surge** (`237%` of normal, `n = 12` wounds), whereas fixed-conductance `C1` predicts **`-10.7%`** (bounded between `-27.1%` and `+5.9%` across `10:1` anion/cation tight-junction selectivity and `0 s` acute bath switches).

## Mechanisms Tested & Eliminated

| Rival | Mechanism | `Cl⁻-free` Δ% | Other 5 H2 drugs | Status |
| --- | --- | ---: | --- | --- |
| **C1** | Fixed-conductance GHK + NKCC1 (passive liquid-junction physics) | `-10.7%` | `5/5` pass | **Eliminated for `Cl⁻-free`** (`runs/cornea-electrodiffusive/`) |
| **C2** | Global intracellular low-`[Cl⁻]i` WNK/SPAK (`F_max = 10×`) | `+80.5%` | Breaks `Na⁺-free` (`-0.8%`) & flips `furosemide` (`+16.8%`) | **Falsified by collateral damage** (`runs/phase3-cornea/`) |
| **C3** | External `[Cl⁻]_ap`-gated apical `Cl⁻` + `NKCC1` upregulation (`3.25×`) | **`+133.6%`** | `5/5` pass (`0.0%` collateral shift) | **Survives (`6/6` joint H2 pass)** |
| **C4** | External `[Cl⁻]_ap` relief of ENaC Cl⁻ self-inhibition (`7.08×`, Collier & Snyder 2009 *JBC*) | **`+133.9%`** | `5/5` pass (`0.0%` collateral shift) | **Survives (`6/6` joint H2 pass)** |

## Untouched Discriminating Experiments (`C1` vs. `C3` vs. `C4`)

Both `C3` and `C4` fit all 6 published Reid/Vieira drugs equally well (`6/6`). Across 6 untouched interventions evaluated on the frozen `30 × 30` 3D GHK solver (`runs/phase3-cornea-c3c4/result.json`, ceiling `log₂3 = 1.585 bits`):

| Rank | Experiment (in `Cl⁻-free` apical ATS) | C1 (Passive) | C3 (`Cl⁻`/NKCC1) | C4 (ENaC Disinhib.) | 3-Way Info (bits) | Practical Arm Size |
| ---: | --- | ---: | ---: | ---: | ---: | --- |
| **1** | **`I4_cl_free_atp_power` (Sheet O₂/ATP respirometry %)** | **`-6.8%`** | **`+20.2%`** | **`+59.8%`** | **`1.576`** | `n = 4–6` corneas/arm |
| **2** | **`I6_cl_free_na_i` (Intracellular `[Na⁺]i` microelectrode)** | `11.8 mM` | `14.3 mM` | `20.7 mM` | `1.343` | `n = 5–8` impalements/arm |
| **3** | **`I2_cl_free_plus_furosemide` (`20 µM` furosemide, vibrating probe)** | `-50.5%` | **`-63.2%`** | **`+99.7%`** | `1.149` | `n = 4–6` wounds/arm |
| **4** | **`I5_cl_free_cl_i` (Intracellular `[Cl⁻]i` microelectrode)** | `26.8 mM` | `35.4 mM` | `32.8 mM` | `0.922` | `n = 5–8` impalements/arm |
| **5** | **`I1_cl_free_plus_dids` (`200 µM` DIDS, vibrating probe)** | `-61.6%` | **`-60.4%`** | **`+92.8%`** | `0.921` | `n = 4–6` wounds/arm |
| **6** | **`I3_cl_free_plus_amiloride` (Apical ENaC/Na⁺ block, vibrating probe)** | `-43.0%` | **`+108.9%`** | **`-43.0%`** | `0.918` | `n = 4–6` wounds/arm |

*(Note: Practical arm sizes reflect real inter-cornea biological variance and Reid 2005's `n = 6–12` convention rather than the idealized normal-approximation lower bound.)*

## Recommended Minimal Wet-Lab Protocol (Partner Handoff)

1. **Fastest single-protocol test on existing vibrating-probe rigs (zero new hardware):** Pair **`Cl⁻-free ATS + 200 µM DIDS`** (or **`20 µM` furosemide**) with **`Cl⁻-free ATS + apical amiloride`** (`n = 5–6` independent rat corneas per arm, paired pre/post wound edge current at a fixed probe standoff and observation time):
   - **`C3` predicts:** DIDS & furosemide **collapse** the surge (`-60%`), while amiloride leaves a massive **`+109%`** surge intact.
   - **`C4` (Collier & Snyder 2009) predicts the exact mirror opposite:** DIDS & furosemide leave a **`+93%` to `+100%`** surge intact, while amiloride **collapses** it to **`-43%`**.
2. **Highest-information single readout (`1.576 / 1.585 bits`):** Intact corneal O₂ consumption / ATP respirometry upon switching to `Cl⁻-free` ATS separates all three models at once (`-6.8%` vs. `+20.2%` vs. `+59.8%`) without wounding.
3. **Blinded prospective scoring rule (per `docs/project-critique.md`):** Before unblinding any new laboratory dataset, freeze the exact probe standoff, edge orientation, observation time, biological unit (`cornea`), and both the full 3D model and 0D intact-TEP comparator predictions into a dated SHA-256-hashed record.

Frozen configuration hashes and full sweep data: `packages/bio-compiler/runs/phase3-cornea-c3c4/result.json`.
