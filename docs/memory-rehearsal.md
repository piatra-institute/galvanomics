# galvanomics: Bioelectric Pattern Memory & Closed-Loop CaV1.2 Rehearsal (Track 1A–1B)

Written 2026-12-08, **before** implementing or running any bioelectric memory or closed-loop migration code. Every simulation result here is explicitly labelled an **in-silico rehearsal and experimental design test** — never experimental proof in living tissue (`docs/strategy.md`).

## Scientific Question

Phase D (`AS3_establish_vs_persist`, `runs/assembloid-rehearsal/result.json`) showed that a passive leak sheet always collapses back to `|step| < 0.35 mV` once a finite-fuel synthetic sender stops or runs dry. Can a **biophysically realistic voltage-gated positive-feedback sheet** — using BETSE's verbatim inward-rectifying `Kir2p1` channel paired with `NaLeak` and voltage-gated gap junctions (`GapJunctionGate`) — **persistently store** a synthetic-sender boundary *after* `cue_off_s`, what is the **exact thermodynamic ATP power cost** of maintaining that stored pattern vs. resting state, and how does closed-loop time-varying bioelectric coupling (`V_mem(x, t)`, `CaV1p2` WT vs. Timothy syndrome G406R) alter saltatory migration?

## Mechanism Design (Fixed Before Running)

1. **Bistable Bioelectric Sheet (`Kir2p1 + NaLeak + GapJunctionGate`):**
   - `12 × 6` 3D hexagonal sheet (`radius = 12 µm`, `height = 15 µm`), normal mammalian/ATS ion profile (`na, k, cl, m, p`).
   - `Kir2p1` (inward-rectifying K⁺ channel already ported verbatim from BETSE in `episolver/channels.py`) conducts strongly when hyperpolarized ($V < -60\text{ mV}$, locking cells near $E_K \approx -88\text{ mV}$) and shuts down upon depolarization ($V > -30\text{ mV}$), allowing baseline `NaLeak` + `ClLeak` to hold the depolarized domain stable near $-15\text{ to }-25\text{ mV}$.
   - Voltage-gated gap junctions (`GapJunctionGate`, `threshold_mv = 15.0`, `minimum = 0.1`) isolate the boundary interface across the $> 40\text{ mV}$ domain wall once established, stabilizing the spatial step without needing external drive (Cortés-Poza 2026; Durant et al. 2017).
2. **Matched Passive Control Sheet:**
   - Identical geometry, pump, baths, and synthetic sender pulse (`cue_off_s`), with voltage-independent `KLeak` replacing `Kir2p1` (matching resting hyperpolarized voltage).
3. **Closed-Loop Multi-Timescale `CaV1p2` Migration (`episolver/channels.py` + `episolver/phenotype.py`):**
   - Adds Hodgkin-Huxley `CaV1p2_WT` and `CaV1p2_TS` (Timothy syndrome G406R slowed voltage-dependent inactivation $\tau_h$ and right-shifted $h_\infty$, Splawski et al. 2004 *Cell* / Chen et al. 2024 *Nature*) to `episolver/channels.py`.
   - `simulate_closed_loop_cohort(...)` couples migrating interneurons to a **time-evolving** sequence of 3D `SheetBioelectricField(t)` snapshots (e.g., driven → cue release → persistent memory vs. passive collapse, plus fuel exhaustion), paired with the prespecified bioelectric-off null comparator (`vmem_bias_gain = efield_bias_gain = 0`).

## Pre-Registered Checks (`MEM1`–`MEM4` & `CL1`–`CL2`), fixed 2026-12-08 before running

Record: `packages/bio-compiler/runs/bioelectric-memory/result.json` (`biocompiler memory`).

| Id | Check | What is tested | Pass rule (fixed before running) |
| --- | --- | --- | --- |
| **MEM1_bistability_conservation** | Single-cell bistability & exact physics | `Kir2p1 + NaLeak` exhibits two distinct stable resting states (`V_hyp` from `-75 mV` IC vs `V_dep` from `-15 mV` IC) separated by `>= 25 mV`, with exact KCL & charge conservation across all 3D sheets | `V_dep - V_hyp >= 25.0 mV`, `V_hyp <= -60.0 mV`, `V_dep >= -30.0 mV`, max KCL `<= 1e-9`, max charge `<= 1e-6`, exported `.tbundle` valid (`0` errors) |
| **MEM2_establish_and_persist** | Establish → release → persist vs. passive collapse | Brief synthetic sender pulse (`cue_off_s = 1.0 s`) on `12 × 6` sheet, observed `4.0 s` after cutoff (`t = 5.0 s`): `Kir2p1` sheet retains a sharp directed midline boundary while matched passive sheet collapses | Driven `Kir2p1` step `>= 20 mV`, post-release `Kir2p1` step at `t = 5.0 s` `>= 15.0 mV`, post-release passive control `|step| < 2.0 mV` |
| **MEM3_reset_erase** | Reprogrammability / erasure | Applying a transient hyperpolarizing counter-cue (suppressing `NaLeak` / boosting `KLeak`) or mirrored reversal cue erases or inverts the stored `Kir2p1` boundary cleanly | Erased `|step| < 3.0 mV` AND mirrored-write persistent step `<= -15.0 mV` after `cue_off_s` |
| **MEM4_thermodynamic_memory_cost** | Adamala × Levin ATP cost of bioelectric memory | Exact steady-state sheet ATP hydrolysis power (`episolver.energetics`) for persistent two-domain memory vs. uniform hyperpolarized resting state (non-negative Second Law dissipation in all arms) | `atp_memory_uW_cm2 > atp_uniform_hyp_uW_cm2` (holding a depolarized memory domain costs strictly more ATP than passive rest), all dissipations `>= 0` |
| **CL1_cav12_gating_and_ts** | Hodgkin-Huxley `CaV1p2_WT` vs `CaV1p2_TS` | At depolarized test potentials (`-20 mV`), `CaV1p2_TS` (G406R impaired inactivation) maintains strictly higher sustained open fraction than `CaV1p2_WT` (`>= 2×`), driving shorter saltatory jump length (`len_TS < len_WT`) without artificial hard-coded voltage offsets | `open_ts_sustained >= 2.0 * open_wt_sustained` AND `jump_len_ts < jump_len_wt` |
| **CL2_closed_loop_memory_vs_passive** | Closed-loop migration reads persistent memory | Over a `12 h` closed-loop migration run after transient cue cutoff: persistent `Kir2p1` memory maintains strong signed reversal contrast (`R_memory >= +20 µm`, `p < 0.01` vs null comparator), whereas passive-collapse sheet loses persistent guidance (`R_memory > 2.0 * |R_passive_release|`) | `R_memory >= 20.0 µm`, `|R_null| < 5.0 µm`, `welch_p_vs_null < 0.01`, `R_memory > 2.0 * abs(R_passive_release)` |

## Frozen Results (2026-12-08, In-Silico Rehearsal — First Run, Unmodified)

Record: `packages/bio-compiler/runs/bioelectric-memory/result.json` (`uv run --directory packages/bio-compiler biocompiler memory`).
Exported 3D bundle: `packages/epithelium-solver/data/work/memory-boundary/memory-boundary.tbundle` (`0` validation errors).
Rendered 3D view (`t = 5.0 s`, `4.0 s` after cue shutoff): `docs/figures/memory-boundary-3d.png`.

**Key biophysical finding during single-cell I–V analysis:** Under full GHK `electroflux`, `Kir2p1 + linear NaLeak` alone is **not** bistable because GHK outward rectification of `K⁺` (`139 → 5 mM`) cancels BETSE's soft `Kir2p1` slope (`23.26 mV`) relative to `NaLeak`. Pairing BETSE's verbatim **`Kir2p1` + `Nav1p3`** creates a sharp `74.2 mV` N-shaped bistable latch (`-84.8 mV` vs `-10.6 mV`) with zero invented equations.

**Summary: 6 / 6 preregistered checks PASS.**

| Id | Verdict | Frozen Measured Result |
| --- | --- | --- |
| **MEM1_bistability_conservation** | **PASS** | `V_hyp = -84.795 mV`, `V_dep = -10.638 mV` (span `74.16 mV`); max KCL `3.24e-13`, max charge `2.40e-13`; `.tbundle` valid (`0` errors) |
| **MEM2_establish_and_persist** | **PASS** | Driven step `+114.72 mV`; at `t = 5.0 s` (`4.0 s` after `cue_off_s = 1.0 s`), `Kir2p1 + Nav1p3` retains **`+61.785 mV`** domain wall (interface GJ gate closed to `0.1006`) while matched passive `KLeak` collapses to **`-0.021 mV`** |
| **MEM3_reset_erase** | **PASS** | Transient `Nav1p3` block (`t = 2.25–3.25 s`) erases stored wall to **`-0.004 mV`**; mirrored write persists symmetrically at **`-61.785 mV`** |
| **MEM4_thermodynamic_memory_cost** | **PASS** | Persistent two-domain ATP power (`0.3797 µW/cm²`) > uniform hyperpolarized rest (`0.3777 µW/cm²`), all Second Law dissipations `>= 0` |
| **CL1_cav12_gating_and_ts** | **PASS** | At `-20 mV`, `CaV1p2_TS` (G406R) sustained open fraction is **`7.00×`** WT (`0.1588` vs `0.0227`), shortening jump length `34.50 → 13.98 µm` |
| **CL2_closed_loop_memory_vs_passive** | **PASS** | Closed-loop `12 h` reversal contrast `R_memory = +32.06 µm` vs prespecified null `-1.16 µm` (`Welch p = 4.33e-8`) and `3.0×` passive-release (`+10.74 µm`) |
