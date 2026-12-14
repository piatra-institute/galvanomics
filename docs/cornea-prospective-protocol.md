# Blinded Prospective Corneal Validation Protocol

**Status:** Ready for wet-lab partner sign-off · **Prospective blinded predictions completed:** `0`  
**Origin:** Directly implements Milestone #3 of [docs/project-critique.md](project-critique.md) ("Freeze one corneal comparison before seeing its outcome") and operationalizes the frozen 3-way rival predictions of `packages/bio-compiler/runs/phase3-cornea-c3c4/result.json`.

---

## 1. Purpose & Decision Criterion

Retrospective corneal benchmarks (`H2`, `H2b`) established two distinct facts:
1. Calibrated solely on intact rat corneal physiology (`TEP = 30.0 mV`, `[Cl⁻]i = 35.0 mM`, `50/50 Na⁺/Cl⁻`), the full 3D GHK solver (`C1`) cleared **5 / 6** held-out published interventions (`Na⁺-free`, `furosemide`, `DIDS`, `apical ouabain`, `aminophylline`) and **2 / 2** untouched Vieira 2011 ion-specific flux tests, whereas a trivial **0D proportional-TEP comparator** (`ΔI% = ΔTEP_intact%`) cleared 4 / 6 on Ohmic H2 (missing `aminophylline`: `+7.6%` vs. measured `+48%` and 3D model `+56.2%`).
2. Passive electrodiffusion (`C1`) **failed** Reid 2005's `Cl⁻-free` surge (`-10.7%` vs. `+137%`), while two active external-`[Cl⁻]_ap` mechanisms—**`C3`** (apical `Cl⁻`/NKCC1 recruitment, `3.25×`) and **`C4`** (Collier & Snyder 2009 ENaC `Cl⁻` self-inhibition relief, `7.08×`)—both pass **6 / 6** published criteria with `0.0%` collateral shift.

Because all six Reid/Vieira targets were published before our code ran, they constitute a **retrospective benchmark**, not a prospective validation. This protocol defines **one independently held, blinded prospective test** that answers two questions simultaneously:
- **Question A (Model Utility vs. 0D Baseline):** Does the 3D spatial GHK wound solver earn a practically meaningful predictive error reduction over the 0D proportional-TEP comparator on an untouched pharmacological perturbation?
- **Question B (Mechanistic Separation):** Does the blinded dataset cleanly separate **`C1`** (passive), **`C3`** (apical `Cl⁻`/NKCC1 recruitment), and **`C4`** (ENaC disinhibition)—or falsify all three?

---

## 2. Pre-Agreed Experimental Acquisition Contract

Before any prediction manifest is hashed, the data-holding lab and Galvanomics sign off on these six fixed measurement parameters (eliminating the probe/geometry ambiguities identified in `docs/project-critique.md` and `docs/wound-width.md`):

| Field | Required Pre-Unblinding Specification | Default Recommended Value |
| --- | --- | --- |
| **Preparation & Species** | Ex vivo whole-eyeball or Ussing-mounted cornea; species & strain | Adult Sprague-Dawley rat cornea (matching Reid 2005 / Vieira 2011) |
| **Independent Biological Unit** | One cornea (one eye per arm, or explicitly paired left/right contralateral control) | `n = 6` independent corneas per arm (paired pre/post perturbation per cornea) |
| **Primary Observable** | Exact physical quantity & sign convention | Outward wound-edge electrical current density $J_{\text{edge}}$ (`µA/cm²`, positive = outward at wound margin) via vibrating probe, **or** intact corneal $\text{O}_2$ consumption rate (`pmol O₂ / min / cornea`) via respirometry |
| **Probe Geometry & Position** | Tip diameter, oscillation amplitude, radial standoff from wound edge, height above apical surface, axis orientation | Tip `20–30 µm`, excursion `30 µm`, positioned `50 µm` outside wound edge normal to margin, `50 µm` above epithelium |
| **Wound Geometry** | Exact cut shape, diameter/width, and depth (epithelium-only vs. stromal) | Linear or circular epithelial scrape of measured width (`200–400 µm`), photographed with calibrated scale bar per cornea |
| **Observation Time & Wash-In** | Time post-wounding for baseline and post-drug stabilization window | Baseline at `t = 15 min` post-wound; drug/bath readout at `t = 15–30 min` post-exchange (paired ratio `treated / baseline - 1`) |

---

## 3. Permitted Baseline Information (Equal Access Rule)

Both the **Full 3D GHK Model** (`episolver`) and the **0D Proportional-TEP Comparator** receive **identical** baseline information from the partner before predictions are frozen—and **zero** access to treated-arm outcomes:
1. Exact bath ionic composition (`Na⁺`, `K⁺`, `Cl⁻`, impermeant substitute, osmolality, pH, temperature).
2. Mean and SD of control intact corneal `TEP` (mV), epithelial resistance $R_t$ (`Ω·cm²`), and baseline control wound-edge current density $J_0$ (`µA/cm²`) from the partner's untreated control arm (or published baseline if no intact control arm is run).
3. Exact wound width/diameter and probe standoff recorded in Section 2.

Neither model may adjust channel conductances, tight-junction selectivity, or regulatory fold factors after seeing treated-arm data.

---

## 4. Candidate Blinded Perturbation Arms (Frozen Pre-Registered Predictions)

The partner selects **one or both** tracks below prior to unblinding. All numerical predictions below are frozen in `packages/bio-compiler/runs/phase3-cornea-c3c4/result.json` (`30 × 30` 3D electrodiffusive GHK cornea):

### Option 1 — Vibrating-Probe Double-Drug Panel in `Cl⁻-free` ATS (Zero New Hardware)

Measure paired percent change $\Delta J\% = 100 \times (J_{\text{treated}} / J_{\text{normal ATS}} - 1)$ at the fixed wound-edge probe position across `n = 6` corneas/arm:

| Perturbation Arm (in `Cl⁻-free` apical ATS) | C1 (3D Passive) | C3 (3D `Cl⁻`/NKCC1) | C4 (3D ENaC Disinhib.) | Decision Signature |
| --- | ---: | ---: | ---: | --- |
| **Arm A:** `Cl⁻-free` + `200 µM` DIDS (`I1`) | `-61.6%` | **`-60.4%`** | **`+92.8%`** | `153%` opposite-sign split (`C3` vs. `C4`) |
| **Arm B:** `Cl⁻-free` + `20 µM` furosemide (`I2`) | `-50.5%` | **`-63.2%`** | **`+99.7%`** | `163%` opposite-sign split (`C3` vs. `C4`) |
| **Arm C:** `Cl⁻-free` + apical amiloride/benzamil (`I3`) | `-43.0%` | **`+108.9%`** | **`-43.0%`** | `152%` opposite-sign split (`C3` vs. `C4`) |
| **Arm D (3D vs. 0D test):** Normal ATS + `10 mM` aminophylline or forskolin (`3×` apical `Cl⁻`) | **`+54.7%`** | **`+54.7%`** | **`+54.7%`** | **0D intact-TEP comparator predicts only `+7.6%`** (`47%` gap separating 3D vs. 0D!) |

### Option 2 — Intact-Sheet Metabolic Respirometry (`I4`, Highest Single-Assay Information)

Switch **unwounded** corneas from normal ATS to `Cl⁻-free` ATS and record paired percent change in ouabain-sensitive $\text{O}_2$ consumption / ATP turnover (`n = 5–6` corneas):

| Assay | C1 (Passive) | C3 (`Cl⁻`/NKCC1) | C4 (ENaC Disinhib.) | 3-Way Info |
| --- | ---: | ---: | ---: | ---: |
| **`I4_cl_free_atp_power`** (`ΔATP/O₂ %`) | **`-6.8%`** | **`+20.2%`** | **`+59.8%`** | **`1.576 / 1.585 bits`** |

---

## 5. Cryptographic Pre-Deposit & Unblinding Workflow

To establish auditable temporal ordering (fixing the Git-commit co-deposit limitation noted in `docs/project-critique.md`):

1. **Step 1 — Baseline Lock:** Partner supplies only Section 2–3 baseline parameters. Galvanomics runs the matched geometry/bath configuration (`biocompiler` / `episolver`) and generates `runs/prospective-cornea-<date>/prediction_manifest.json` containing:
   - Point prediction and `95%` prediction interval for **each** model (`3D-C1`, `3D-C3`, `3D-C4`, and `0D-TEP-comparator`);
   - Exact solver git commit SHA, config YAML, and `SHA-256` digest of the manifest.
2. **Step 2 — Independent Timestamped Deposit:** Deposit `prediction_manifest.json` (and its `SHA-256`) in an independently timestamped channel **before** the partner sends treated-arm data (e.g., partner email receipt, OSF preregistration, or signed Git tag pushed to a public remote).
3. **Step 3 — Data Transfer & Automated Scoring:** Partner sends raw per-cornea CSV/XLSX measurements (`cornea_id`, `arm`, `baseline_value`, `treated_value`, `wound_width_um`, `excluded_reason`). Galvanomics runs a single deterministic scoring script that writes `runs/prospective-cornea-<date>/scorecard.json` without overwriting the manifest.
4. **Step 4 — Public Preservation Regardless of Outcome:** Both `prediction_manifest.json` and `scorecard.json` are committed permanently and reported in the `Prospective Blinded` bucket of `docs/dashboard.html` (moving the counter from `0` to `1`), whether the full model wins, ties, or fails.

---

## 6. Pre-Registered Scoring Rules & Go/No-Go Decisions

Let $\hat{y}_{\text{obs}} \pm \text{SE}_{\text{obs}}$ be the partner's measured arm mean and standard error across independent corneas ($n \ge 5$).

1. **Primary Accuracy Metric (3D vs. 0D Comparator):**
   - Compute absolute percentage-point error $|y_{\text{pred}} - \hat{y}_{\text{obs}}|$ and standardized error $z = |y_{\text{pred}} - \hat{y}_{\text{obs}}| / \sqrt{\text{SE}_{\text{obs}}^2 + \sigma_{\text{model}}^2}$ for both the Full 3D model and the 0D proportional-TEP comparator.
   - **3D Model Earns Predictive Advantage:** 3D absolute error is lower than 0D comparator error by at least `15 percentage points` AND within `2 × SE_obs` (or within `±20` percentage points) of $\hat{y}_{\text{obs}}$.
   - **0D Comparator Ties or Wins:** Retain the 0D intact-TEP analysis for that perturbation class and diagnose which spatial assumption (wound-edge probe averaging, stromal resistance, time-dependent conductance drift) broke in the 3D model.
2. **Mechanistic Discrimination Metric (`C1` vs. `C3` vs. `C4`):**
   - Compute exact Gaussian log-likelihood / Bayes factor for each rival given $(\hat{y}_{\text{obs}}, \text{SE}_{\text{obs}})$.
   - **Decisive Winner:** Posterior probability $\ge 0.95$ (Bayes factor $\ge 19$) AND the winning model lies within `2.5 × SE_obs` of $\hat{y}_{\text{obs}}$.
   - **Joint Falsification (Actionable Failure):** If **every** rival (`C1`, `C3`, `C4`) misses $\hat{y}_{\text{obs}}$ by $> 3 \times \text{SE}_{\text{obs}}$ (or fails sign), record all three as falsified, preserve the discrepancy, and open a new mechanistic hypothesis (e.g., volume-regulated anion channels / cell-swelling signaling or apical proton/bicarbonate transport) before any further fitting.
3. **Kill Criterion for Scope Expansion (per `docs/project-critique.md` #4):**
   - Do not expand visualization, transcriptional priors, or synthetic-memory claims on cornea until either (a) this blinded comparison completes and shows where the 3D solver adds real value, or (b) the project explicitly pivots to publishing the reproducible BETSE + epithelial benchmark suite with its documented failures.

---

## 7. Automated Cryptographic CLI (`biocompiler prospective-freeze` / `prospective-score`)

Implemented in `packages/bio-compiler/src/biocompiler/prospective.py` using the 3D finite-depth Laplace corneal vibrating-probe operator (`episolver.instrument.cornea_vibrating_probe`). Example partner template: `packages/bio-compiler/examples/cornea_prospective_baseline.yaml`.

```bash
# 1. Pre-unblinding: freeze & SHA-256-seal 3D (C1/C3/C4) + 0D intact-TEP predictions
uv run --directory packages/bio-compiler biocompiler prospective-freeze \
  examples/cornea_prospective_baseline.yaml \
  --out runs/prospective-cornea-<date>/prediction_manifest.json

# 2. Post-unblinding: verify manifest SHA-256 (aborts on tamper) & score partner CSV
uv run --directory packages/bio-compiler biocompiler prospective-score \
  runs/prospective-cornea-<date>/prediction_manifest.json \
  /path/to/partner_per_cornea.csv \
  --out runs/prospective-cornea-<date>/scorecard.json
```

`prospective-freeze` refuses to overwrite any existing manifest; `prospective-score` enforces exact biological-unit uniqueness (`cornea_id` per arm), preserves all `excluded_reason` rows verbatim in `scorecard.json`, and outputs exact 3D-vs-0D errors alongside equal-prior Gaussian posterior probabilities and Bayes factors across `{C1, C3, C4}`.
