# galvanomics: amiloride and the skin wound field, what would decide between the explanations

Written 2026-10-08, from the model runs recorded in `docs/plan.md` (H1, R1–R4, R1b–R4b, the instrument finding). Machine-checked, not human-confirmed. This memo is for an experimental partner; nothing in it has been tested against a new measurement.

## The puzzle

Topical 1 mM amiloride reduced the electric field at mouse skin wounds by 64 ± 7% (mean ± SEM, 11 wounds; Nuccitelli et al. 2008, Wound Repair Regen, PMC3086402). The skin model was calibrated only on the intact skin battery, a Na-only battery from apical ENaC in the granular layer. It predicted 97% (H1). At 1 mM, 24,000 times amiloride's K_i on ENaC, the block is complete wherever the drug reaches. So something carries about a third of the field that amiloride does not remove, or the drug does not reach the whole field-generating region.

## Explanations examined

| Explanation | Status in the model | Basis |
| --- | --- | --- |
| **Limited drug access**: amiloride reaches only cells near the wound | **fits**: a block confined to about 170–180 µm from the wound centre reproduces 64%, with keratinocytes at the model's −73 mV or depolarized to the cultured −32 mV | R1, R1b |
| **Apical Cl⁻ secretion** (the original authors' "Cl⁻ efflux") | **not modelled**, against the sources | no basolateral Cl⁻ loader is documented in the granular layer (NKCC1 reported absent from epidermis), and keratinocyte [Cl⁻]i of 6.8 mM drives Cl⁻ inward (`docs/skin.md`) |
| **Wound-edge Cl⁻ influx** through Ca²⁺-activated channels (ANO1-like), as in cornea | **does not fit**: 97% at every density, at −73 or −32 mV | the granular cells that carry it are depolarized by ENaC itself, so amiloride removes the drive; basal and spinous currents close below the barrier (R1, R1b and diagnostic) |
| **An amiloride-insensitive part of the battery** (Rival C: non-selective cation / TRPV3-like apical Na⁺ entry above SG2 tight junctions, uniform drug access) | **fits**: just **`7.42%`** amiloride-insensitive apical Na⁺ share (`2.21×10⁻¹⁷ m²/s`) reproduces `63.99%` reduction while matching the exact `21.28 mV` mouse battery (nonlinear GHK apical saturation lets `7.4%` conductance hold `36%` of the wound field!) | R1c–R3c (`runs/skin-rivals-c/`) |

## Rival A vs. Rival C: decisive frozen predictions (`R1c`–`R3c`, 2026-12-08)

Both Rival A (limited penetration `d* ≈ 177 µm`) and Rival C (uniform drug access with `7.42%` amiloride-insensitive apical Na⁺ above SG2 tight junctions) reproduce the intact mouse battery (`21.28 mV`) and Nuccitelli 2008's `~64%` near-wound drop (`R1c` honestly records `FAIL` only because the imported unrefined `R1` Rival A value `65.16%` sits `0.16 pp` above the `±1 pp` gate, while Rival C itself hits `63.99%`; exact conservation `KCL <= 3.5e-12`, `charge <= 5.4e-10`, Second Law dissipation `>= 3.89 nW`). Yet their predictions for untouched measurements split with **opposite sign** (`R3c: PASS`, **`9.66 SD`**, **`1.000 bit`**):

| Readout under topical `1 mM` amiloride | Rival A (`d* = 177 µm`) | Rival C (`7.42%` insens., uniform) | Separation (`σ = 23.2%`) | Practical arm size |
| --- | ---: | ---: | ---: | --- |
| Near wound `20–100 µm` (point, cal.) | `-65.2%` | `-64.0%` | matched | — |
| **`I3` Far band `200–400 µm` (point)** | **`+164.8%` (RISE)** | **`-59.6%` (DROP)** | **`9.66 SD` (`1.000 bit`)** | `n = 6` wounds/arm |
| **`I3` Far band `200–400 µm` (`320 × 700 µm` BFI)** | **`+87.2%` (RISE)** | **`-60.8%` (DROP)** | **`148 pp` opposite sign!** | `n = 6` wounds/arm |
| **`I5` Intact battery (`> 300 µm`, unwounded)** | **`-1.8%` (flat)** | **`-62.7%` (DROP)** | **`2.62 SD` (`0.670 bits`)** | `n = 6` intact sites/arm |
| **`I6` Whole-skin ATP power (`SkinModel.energy_budget`)** | `-0.69%` | `-2.91%` | `0.44 SD` (at `5%` CV) | Not recommended (weak SNR) |

Notably, the ideal `320 × 700 µm` Kelvin-probe BFI forward model (`R2c-bfi-forward-model`) shows that **even Nuccitelli's existing BFI instrument cleanly separates Rival A (`+87.2%` rise at `200–400 µm`; `-1.8%` intact battery) from Rival C (`-60.8%` drop at `200–400 µm`; `-62.7%` intact battery)**! Meanwhile Layer 0 skin energetics (`baseline 2.97 µW/cm²`, `1.27 pW/cell`) shows whole-skin respirometry is insensitive to apical ENaC block because basal and spinous keratinocytes dominate steady-state ATP turnover.

## The prediction that would test limited access

If amiloride reaches only about 180 µm, the field does not disappear. Its peak moves from the wound edge to the edge of the drug.

![Rival A: field beneath the stratum corneum with and without amiloride](figures/rival-a-amiloride-profile.png)

| Distance from wound centre | No drug | Amiloride reaching 177 µm | Change |
| --- | --- | --- | --- |
| 20–100 µm | 144 mV/mm | 51 mV/mm | −65% |
| 200–400 µm | 14 mV/mm | 37 mV/mm | **+165%** |

Any explanation in which the drug reaches everything predicts that both bands fall. With the per-wound standard deviation of a percent change from Nuccitelli's amiloride arm (23%), the two predictions for the far band are about 11 standard deviations apart, so a handful of wounds would decide.

## The catch: what the instrument sees

The field imager used in 2008 reads the surface potential through a probe 320 × 700 µm wide, about 150 µm above the skin. Averaged over 320 µm, the model's predicted structure, a peak moving by 150 µm, is largely smoothed away. The original centre-referenced 20–100 µm surrogate with the model's narrow incision gave only about 16 mV/mm near the wound, against the measured 177. The experiments' wounds must have opened far wider than the model's 40 µm cut, and their width was not reported.

Two consequences:
- The comparison behind H1 was a point field against a probe-averaged one. `episolver.instrument` now provides the ideal 320 × 700 µm Kelvin-probe surface average and adds it to future H1/R1 records without changing their original verdicts. The current skin calculation assumes transverse uniformity over the 700 µm footprint; the 150 µm closest approach is recorded as an acquisition condition, not an invented smoothing kernel. `episolver skin-width-bfi` reports conditional predictions over five fixed wound widths without choosing one against the measurement. A measured gap width is still required before H1 can be restated and judged.
- The discriminating measurement should resolve about 50–100 µm.

The completed width-conditioned study now gives 24.90 mV/mm at a 40 µm top width and saturates near 60 mV/mm at 240–800 µm for the signed field 0–100 µm beyond the edge (magnitudes quoted here). The dose-derived full block still reduces that field by 96.94–97.14% at every width. **A wider gap alone explains neither 177 mV/mm nor the measured 64% reduction.** These remain conditional results, not a selected-width H1 verdict; see `docs/plan.md` and `runs/skin-width-bfi/result.json`.

A post-hoc scale-bar measurement of Figure 6C—the specific example linked to the amiloride scans in F–G—gives approximately 105 µm, plausibly 80–130 µm (`docs/wound-width.md`). The existing 120 µm conditional row therefore applies to that individual image and still predicts 97.04% reduction. This sharpens the diagnostic but is not the missing cohort-wide measurement or a prospective held-out test.

## Recommended experiments, in order

1. **Field profile at point resolution before and after amiloride.** Use a vibrating probe (tip tens of µm), or a field imager with a smaller probe. Scan the same wounds from the edge out to about 1 mm, at about 50 µm steps, before and 10–20 minutes after topical 1 mM amiloride. Include a vehicle arm, since PBS alone changed the field by +22 ± 20%, and record the wound gap width.
   - **Limited access predicts** a fall near the edge and a rise 200–400 µm out.
   - **Full access predicts** a fall everywhere.
2. **Where the drug goes.** Image a fluorescent amiloride analogue (for example a labelled benzamil) in sections at the time of the field measurement. Limited access needs a penetration of about 170–180 µm from the wound edge.
3. **If the drug reaches everything**, the next explanation is an amiloride-insensitive part of the battery itself. The field imager's own measurement of the intact battery under amiloride, far from any wound, would show it.

## What the model cannot yet say

- The battery is calibrated, the mouse anatomy is partly assumed, and the model's space constant (107 µm) is about a third of the 0.3–0.4 mm measured in guinea pig. So field magnitudes and distances are uncertain by factors, not percent. The signs and the ordering of the predictions are what this memo relies on.
- The predictions are for 2 s after the cut. The experiments measured minutes to hours after wounding; slower responses (channel regulation, Ca²⁺ waves, migration) are not in the model.
- The experiments' gap width was not reported. The study covers 40–800 µm V-shaped incisions conditionally, but cannot select the experimental condition.

Frozen predictions and configuration hashes: `packages/epithelium-solver/runs/skin-rivals/result.json`, `runs/skin-rivals-b2/result.json`, `runs/skin-rivals-c/result.json`. Standalone wet-lab handoff brief: `docs/partner-protocols.md`.
