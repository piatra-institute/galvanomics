# Wet-Lab Partner Handoff Protocols (Three Standalone Briefs)

**Date:** 2026-12-08 · **Status:** Frozen simulation predictions ready for independent experimental testing (`Prospective blinded validations completed: 0`)  
**Principle:** Every arm size below uses practical biological replicate counts (`n = 5–10` independent specimens/arm) rather than idealized normal-approximation lower bounds (`docs/project-critique.md`). Every readout includes an explicit falsification condition where *all* current models fail.

---

## Brief 1 — Cornea Partner: Deciding `C1` vs. `C3` vs. `C4` & Testing 3D vs. 0D Physics

**Target Lab:** Corneal electrophysiology / vibrating-probe or Ussing-chamber respirometry lab (rat or mammalian cornea)  
**Full Blinded Contract:** [docs/cornea-prospective-protocol.md](cornea-prospective-protocol.md) · **Frozen Record:** `packages/bio-compiler/runs/phase3-cornea-c3c4/result.json`

### Question
Why does `Cl⁻-free` apical Artificial Tear Solution (ATS) increase rat corneal wound current by `+137%` (Reid et al. 2005 *FASEB J*) when fixed-conductance GHK electrodiffusion (`C1`) predicts `-10.7%`? Two external-`[Cl⁻]_ap`-gated rivals both match all 6 published Reid/Vieira drugs (`6/6`):
- **`C3`:** Low apical `[Cl⁻]` upregulates apical `Cl⁻` channels + basolateral `NKCC1` (`3.25×`).
- **`C4`:** Low apical `[Cl⁻]` relieves extracellular `Cl⁻` self-inhibition of apical ENaC (`7.08×`, Collier & Snyder 2009 *JBC*).

### Minimal Experiment (Choose Track A, Track B, or Both)
- **Track A — Existing Vibrating Probe (Zero New Hardware; `n = 5–6` independent corneas/arm, paired pre/post at fixed standoff `50 µm` outside wound edge):**
  - **Arm 1:** `Cl⁻-free ATS + 200 µM DIDS` (or `20 µM furosemide`)
  - **Arm 2:** `Cl⁻-free ATS + apical amiloride/benzamil`
  - **Arm 3 (3D vs. 0D baseline control):** `Normal ATS + 10 mM aminophylline` (with measured wound width)
- **Track B — Unwounded Sheet Respirometry (`I4`, Highest Single-Assay Information; `n = 5–6` corneas):**
  - Paired ouabain-sensitive `O₂` consumption / ATP turnover switching from normal ATS to `Cl⁻-free` ATS.

### Pre-Registered Decision Matrix

| Assay | C1 (Passive) | C3 (`Cl⁻`/NKCC1) | C4 (ENaC Disinhib.) | 0D TEP Baseline | Info / Decision |
| --- | ---: | ---: | ---: | ---: | --- |
| **`I4` Intact ATP/O₂ (`Δ%`)** | **`-6.8%`** | **`+20.2%`** | **`+59.8%`** | N/A | **`1.576 / 1.585 bits`** (3-way separation in 1 assay) |
| **`I1` `Cl⁻-free + DIDS`** | `-61.6%` | **`-60.4%`** | **`+92.8%`** | N/A | **`153%` opposite-sign split (`C3` vs. `C4`)** |
| **`I2` `Cl⁻-free + furosemide`** | `-50.5%` | **`-63.2%`** | **`+99.7%`** | N/A | **`163%` opposite-sign split (`C3` vs. `C4`)** |
| **`I3` `Cl⁻-free + amiloride`** | `-43.0%` | **`+108.9%`** | **`-43.0%`** | N/A | **`152%` mirror-opposite split (`C3` vs. `C4`)** |
| **`Normal + aminophylline`** | `+54.7%` | `+54.7%` | `+54.7%` | **`+7.6%`** | **Separates 3D wound solver from 0D TEP scaling** |

- **Joint Falsification Trigger:** If `Cl⁻-free + DIDS` AND `Cl⁻-free + amiloride` both fail to collapse the surge (both stay `> +50%`), or if `I4` ATP drops `< -20%` while current surges, all three models (`C1`, `C3`, `C4`) are falsified.

---

## Brief 2 — Skin Partner: Deciding Limited Drug Access (`Rival A`) vs. Amiloride-Insensitive Battery (`Rival C`)

**Target Lab:** Mammalian skin wound electrophysiology / Bioelectric Field Imager (BFI) or vibrating-probe lab  
**Companion Memo:** [docs/discriminating-experiment.md](discriminating-experiment.md) · **Frozen Records:** `packages/epithelium-solver/runs/skin-rivals/result.json`, `runs/skin-rivals-c/result.json`

### Question
Topical `1 mM` amiloride cuts mouse skin wound fields by `64 ± 7%` (Nuccitelli et al. 2008), whereas full ENaC block in a Na⁺-only skin model predicts `97%` across every wound width (`40–800 µm`). Wound-edge Cl⁻ channels (`Rival B`/`B2`) failed to fit `64%` at both `-73 mV` and `-32 mV`. Only two mechanisms survive:
- **`Rival A`:** Pure ENaC battery, but topical amiloride penetrates only `~177 µm` from the wound margin.
- **`Rival C`:** Uniform topical drug access, with a **`7.4%` amiloride-insensitive apical cation pathway** above SG2 tight junctions (e.g., TRPV3 / non-selective cation leak; nonlinear GHK saturation lets just `7.4%` conductance hold `36%` of the wound field!).

### Minimal Experiment (`n = 6–10` independent mouse skin wounds or intact sites per arm + vehicle PBS arm)
1. **Option A (No Wounding Required — Existing `320 × 700 µm` BFI or Transepidermal Electrode):** Measure intact skin battery far from any wound (`> 300 µm` or unwounded flank, `I5`) before and `15–20 min` after topical `1 mM` amiloride (with tape-stripping or vehicle matched to the wound protocol).
2. **Option B (Wound Scan — Point Probe OR Existing `320 × 700 µm` BFI):** Record wound width with a calibrated scale bar; scan lateral field at `20–100 µm` (near edge) and **`200–400 µm` (far band, `I3`)** before and after topical `1 mM` amiloride.
3. **Optional Direct Drug-Access Check:** Image fluorescent benzamil / amiloride analogue cryosections at `t = 15 min` to measure actual lateral penetration distance vs. `~177 µm`.

### Pre-Registered Decision Matrix

| Readout under Topical `1 mM` Amiloride | Rival A (Limited Access, `177 µm`) | Rival C (Insensitive Battery, `7.4%`) | Separation & Info (`σ = 23%`) |
| --- | ---: | ---: | --- |
| **Near wound (`20–100 µm`, point)** | `-65.2%` | `-64.0%` | Calibration matched (`~-64%`) |
| **`I3` Far band (`200–400 µm`, point)** | **`+164.8%` (RISE)** | **`-59.6%` (DROP)** | **`9.66 SD` · `1.000 bit`** (opposite sign!) |
| **`I3` Far band (`320 × 700 µm` BFI probe)** | **`+87.2%` (RISE)** | **`-60.8%` (DROP)** | **`148%` opposite-sign split on existing BFI!** |
| **`I5` Intact battery (`> 300 µm`, unwounded)** | **`-1.8%` (flat)** | **`-62.7%` (DROP)** | **`2.62 SD` · `0.670 bits`** (no wound needed) |
| **`I6` Whole-skin ATP power (Layer 0)** | `-0.7%` | `-2.9%` | Weak (`0.44 SD` — do **not** use respirometry here) |

- **Joint Falsification Trigger:** If fluorescent drug imaging confirms penetration `> 500 µm` AND intact skin battery stays unchanged (`|Δ| < 15%`) while near-wound field drops `~64%`, both `Rival A` and `Rival C` are falsified (pointing to wound-induced transport absent in intact skin and absent from `Rival B/B2`).

---

## Brief 3 — Assembloid / Synthetic-Cell Partner: Dual-Metrology Bioelectric Boundary & `KCC2` Switch

**Target Lab:** Human forebrain assembloid (Pașca-style cortical-subpallial) and/or synthetic-cell liposome delivery (Adamala-style) lab  
**Frozen Rehearsals:** `packages/bio-compiler/runs/assembloid-rehearsal/result.json` (`AS1`–`AS6`), `runs/bioelectric-memory/result.json` (`MEM1`–`CL2`), `runs/empirical-chen2024/result.json` (`Chen et al. 2024` Fig. 4 replay)

### Purpose
Before attempting closed-loop bioelectric programming of migrating interneurons, our in-silico rehearsals identified **two quantitative metrology traps** that a wet-lab pilot should calibrate first:
1. **Optical Voltage-Imaging False Confidence (`AS4`, `P3_metrology`):** Single-trial between-cell VoltageFluor FLIM carries `±19 mV` absolute RMSD (Lazzari-Dean et al. 2019 *eLife*), which compresses sensor information on `30 mV` bioelectric degeneracies to **`0.025 bits`** and masks `~2–10 mV` electrotonic flank breaches as `UNKNOWN` (`AS4`). Within-cell paired calibration (`±3.5 mV`) or whole-cell patch-clamp spot checks (`±0.5 mV`) are required to verify absolute boundary voltages.
2. **Paired Specimen Accounting (`Chen et al. 2024` Replay):** Replaying published Figure 4 (`158` paired rows across `6` conditions) revealed that pooled cell-level tables omit donor/assembloid random effects and stationary cell fractions—and flagged a `35 vs. 37` row/caption discrepancy. New pilots should log per-cell tracks with explicit `donor_id`, `assembloid_id`, and `stationary_flag` from Day 1.

### Minimal Pilot Protocol (`n = 6–10` assembloids/arm across `>= 2` independent hiPSC donor lines)
1. **Step 1 — Metrology Anchor:** On each experimental day, pair VoltageFluor FLIM imaging with `n = 5–8` whole-cell patch-clamp anchor recordings (`K⁺` / `Na⁺` channel perturbation) to measure the rig's exact within-cell (`σ_local`) and between-cell (`σ_offset`) error, then audit target contracts via `biocompiler compile <contract.yaml>` (`PASS` / `FAIL` / `UNKNOWN`).
2. **Step 2 — Developmental `KCC2` Directionality Control (`AS5`):** Verify that GABA / `Cl⁻` channel opening **depolarizes** immature migrating interneurons (`[Cl⁻]i > 25 mM`, low `KCC2`) and **hyperpolarizes** mature neurons (`[Cl⁻]i < 10 mM`, high `KCC2`), confirming baseline chloride polarity before interpreting `CaV1.2` (`Timothy syndrome G406R` vs. `WT`) migration shifts.
3. **Step 3 — Synthetic-Sender Boundary Lifetime & Washout (`AS1`–`AS3`, `MEM1`–`MEM4`):** Deliver localized channel-modulator cue (liposome or microfluidic line source) for `T_cue`, shut off/wash out, and measure spatial boundary half-life `τ_decay`:
   - **Passive tissue (`KLeak`-dominated):** collapses immediately after cue washout (`~0 mV` contrast within seconds).
   - **Bistable tissue (`Kir2.1 + Nav` or equivalent inward-rectifier/persistent-inward pair):** sustains a domain wall (`ΔV > 20 mV`) after cue shutoff and erases back to uniform baseline upon transient inward-current block.
4. **Data Schema for Automated `biocompiler` Ingestion:** Export paired CSV/XLSX with columns `donor_id, assembloid_id, cell_id, arm, genotype, pre_speed_um_hr, post_speed_um_hr, saltation_length_um, jump_freq_per_hr, stationary_flag, vmem_flim_mv, vmem_patch_mv`.
