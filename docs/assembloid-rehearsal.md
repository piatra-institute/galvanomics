# galvanomics: Adamala–Levin–Pașca In-Silico Assembloid Rehearsal (Phase D / Phase 4)

Written 2026-12-08, **before** implementing or running any Phase D simulation. Every simulation result here is explicitly labelled an **in-silico rehearsal and experimental design test** — never experimental proof in living human assembloids (`docs/strategy.md`).

## Scientific Purpose

Directly implements the cross-system architecture proposed in `chats/biological-compiler-export` on top of `galvanomics`'s real 3D multi-ion GHK/Nernst–Planck physics (`episolver`):
1. **Adamala (Layer 0 — Finite-Fuel Synthetic Sender):** A characterized local chemical/ionic cue source (`episolver/sender.py`) with finite cargo/fuel, release kinetics, spatial reach, and optional cutoff (`cue_off_s`) driving a coupled epithelial/neuroepithelial sheet. Distinguishes *sender fuel exhaustion* from *recipient tissue non-response*, and tests *establish vs. maintain vs. release persistence*.
2. **Levin + `galvanomics` (Layer 1 — 3D Spatial Bioelectric Sheet + KCC2):** A coupled `12 × 6` 3D hexagonal cell sheet (`radius = 12 µm`, `height = 15 µm`, gap junctions enabled, full Na⁺/K⁺/Cl⁻/m⁻/p⁻ conservation) extended with electroneutral **KCC2** (`kcc2_flux`, `1 K⁺ + 1 Cl⁻`, zero net charge) to model the developmental Cl⁻ switch (`[Cl⁻]i` ~`30 mM` immature/NKCC1 → ~`6–8 mM` mature/KCC2; Bortone & Polleux 2009 `Neuron`).
3. **Pașca (Layer 2 — Saltatory Migration Readout & Prespecified Null Comparator):** Discrete saltatory migration (`episolver/phenotype.py`) strictly separating **jump length** (`CaV1.2`/depolarization-coupled, anchored to Chen et al. 2024 control `38.3 µm` vs Timothy syndrome `26.1 µm`) from **jump frequency** (`GABA`/$E_{\text{Cl}}$/KCC2-coupled, anchored to Chen 2024 control `0.44/h` vs TS `1.23/h`) and **signed lateral displacement** along a fixed coordinate axis for forward ($m_+$), mirrored ($m_-$), and uniform ($m_0$) cues — always compared against a **prespecified bioelectric-off null comparator** (Phase 4 gate in `docs/plan.md`).
4. **Metrology & 3-Valued Feature Contracts (`packages/bio-compiler`):** Evaluates the spatial $V_{\text{mem}}$ boundary under `EXACT_SOLVER_VMEM`, `FLIM_OPTICAL_RELATIVE` (unknown shared offset → absolute means `UNKNOWN`, boundary step `PASS`), and `FLIM_OPTICAL_ANCHORED` (`Lazzari-Dean 2019` `3.5 / 19 mV` RMSD), plus `30 min` vs `60 min` trajectory cadence loss.

## Prespecified Null Comparator (fixed before any Phase 4 coupling run)

Every coupled migration arm is paired with a **zero-bioelectric-input comparator** (`vmem_bias_gain = 0.0`, `efield_bias_gain = 0.0`, identical jump-length/frequency baseline noise, identical RNG seed cohort, identical 12 h observation window). The bioelectric model earns credit only on the signed reversal contrast $R = (m_+ - m_-)/2$ exceeding the null comparator's reversal contrast with $p < 0.01$ across independent simulated specimens, while keeping unsigned motility shift $S = (m_+ + m_-)/2 - m_0$ and extracellular-field-only steering reported separately.

## Pre-registered checks (`AS1`–`AS6`), fixed 2026-12-08 before running

Record: `packages/bio-compiler/runs/assembloid-rehearsal/result.json` (`biocompiler rehearse`).

| Id | Check | What is tested | Pass rule (fixed before running) |
| --- | --- | --- | --- |
| **AS1_conservation_kcc2** | Exact physics & KCC2 Cl⁻ switch | All 3D rehearsal sheets (`forward`, `mirrored`, `uniform`, `release`, `fuel_exhausted`, `kcc2_mature`) conserve KCL/charge, and KCC2 upregulation lowers intracellular `[Cl⁻]i` below passive/NKCC1 level | KCL $\le 10^{-9}$, charge $\le 10^{-6}$, mature KCC2 `[Cl⁻]i` `< 15 mM` (vs immature `> 25 mM`) |
| **AS2_symmetry_and_boundary** | Reflection symmetry & directed boundary | Forward (`+`) and mirrored (`-`) synthetic senders produce exact mirror $V_{\text{mem}}$ profiles with identical whole-sheet mean, opposite midline steps (`>= +12 mV` vs `<= -12 mV`), and `uniform` (`0`) yields `|step| <= 0.5 mV` | `|mean_+ - mean_-| < 0.05 mV`, `step_+ >= +12 mV`, `step_- <= -12 mV`, `|step_0| <= 0.5 mV` |
| **AS3_establish_vs_persist** | Establish ≠ maintain ≠ persist | Turning off the synthetic cue (`cue_off_s`) OR exhausting finite sender fuel collapses the directed boundary back below `2 mV` | Driven `step >= 12 mV`, post-release `|step| < 2.0 mV`, fuel-exhausted `|step| < 2.0 mV` |
| **AS4_metrology_three_valued** | 3-valued `PASS / FAIL / UNKNOWN` contracts | Same forward 3D sheet evaluated via `biocompiler.contracts`: exact solver → `PASS`; unanchored `FLIM_OPTICAL_RELATIVE` (`±0.25 mV`, `shared_offset=None`) → overall `UNKNOWN` with `left_mean/right_mean = UNKNOWN` and `center_step = PASS`; reversed profile under relative FLIM → `FAIL` | Exact `PASS`, relative forward `UNKNOWN` (with `center_step == PASS`), relative mirrored `FAIL` |
| **AS5_saltation_vs_null** | Reversal contrast vs prespecified null comparator | Coupled migration cohort (`40` tracks/arm, `12 h`): reversal contrast $R = (m_+ - m_-)/2$ strongly positive and clearly separated from prespecified bioelectric-off null comparator (`|R_null| < 5 µm`), while `KCC2` maturation lowers jump frequency (Bortone & Polleux 2009 sign) and `CaV1.2` TS depolarization shortens jump length (Chen 2024 sign) | `R_coupled >= +20 µm`, `|R_null| < 5 µm`, `freq_mature_kcc2 < freq_immature`, `len_TS < len_ctrl` |
| **AS6_cadence_attenuation** | Microscopy cadence audit | Downsampling simulated 3D saltation tracks from `30 min` to `60 min` stride preserves net displacement (`< 1e-9 µm` diff) while reducing observed path length (`> 5%` median loss) | Exact endpoint invariance (`< 1e-9 µm`) and `median_path_loss_pct > 5%` |

## Frozen Results (2026-12-08, In-Silico Rehearsal — First Run, Unmodified)

Record: `packages/bio-compiler/runs/assembloid-rehearsal/result.json` (`uv run --directory packages/bio-compiler biocompiler rehearse`).
Exported 3D bundle: `packages/epithelium-solver/data/work/sender-boundary/sender-boundary.tbundle` (`0` validation errors).
Rendered 3D view: `docs/figures/sender-boundary-3d.png` (embedded in Tab 6 of `docs/dashboard.html`).

**Summary: 5 / 6 preregistered checks PASS (`AS1`, `AS2`, `AS3`, `AS5`, `AS6`); `AS4` honestly records a real 3D electrotonic-length catch on the `12 × 6` sheet.**

| Id | Verdict | Frozen Measured Result |
| --- | --- | --- |
| **AS1_conservation_kcc2** | **PASS** | Max KCL residual `3.46e-13`, max charge error `7.25e-13` across all 6 sheets; immature NKCC1 `[Cl⁻]i = 30.92 mM` → mature KCC2 `[Cl⁻]i = 5.66 mM` (`kcc2_dissipation_w = 3.11e-14 W >= 0`); exported `.tbundle` passes validation (`0` errors) |
| **AS2_symmetry_and_boundary** | **PASS** | Forward step `+39.348 mV`, mirrored step `-39.348 mV`, uniform step `0.000 mV`; `|mean_+ - mean_-| = 0.00000 mV` (`-42.1411 mV` both arms), `|step_+ + step_-| = 0.00001 mV` |
| **AS3_establish_vs_persist** | **PASS** | Continuous driven step `+39.348 mV`; cue-off `release` (`cue_off_s = 0.8 s`) peaks at `+38.882 mV` and collapses to `+0.142 mV`; finite-fuel `fuel_exhausted` (`k = 2.0/s`) peaks at `+26.213 mV`, fuel depletes to `0.00091`, and step collapses to `+0.343 mV` |
| **AS4_metrology_three_valued** | **FAIL** | Exact solver (`FAIL`), patch clamp (`FAIL`), `19 mV` anchored FLIM (`UNKNOWN`), unanchored relative FLIM forward (`UNKNOWN` with `left/right = UNKNOWN`, `center_step = PASS`, `flank_smoothness = PASS`), relative FLIM mirrored (`FAIL`) — see diagnosis below |
| **AS5_saltation_vs_null** | **PASS** | `R_coupled = +62.63 µm` vs prespecified bioelectric-off null `R_null = +4.79 µm` (`Welch p = 5.77e-14`); separate E-field-only comparator `R_efield = +7.12 µm`; KCC2 maturation lowers jump frequency (`0.380 → 0.292 /h`, Bortone & Polleux 2009 sign); CaV1.2 TS shift shortens jump length (`32.99 → 21.74 µm`, Chen 2024 sign) |
| **AS6_cadence_attenuation** | **PASS** | Across `40` simulated 3D tracks (`30 → 60 min` stride): `max_displacement_diff = 0.0 µm`, median 3D path-length loss **`23.93%`** (mean `24.80%`, Weidman 2026 audit) |

### Post-Hoc Diagnosis of `AS4_metrology_three_valued` (Kept Recorded as Failed)

On the wider `12 × 6` sheet (vs. the `8 × 4` unit-test sheet), weaker electrotonic pull across 12 columns allowed the unstimulated far-left flank (`sites 1–3`) to remain closer to resting `V_mem` (`[-69.17, -68.00, -62.88] mV`, mean **`-66.69 mV`**) — **`1.69 mV`** below the pre-specified `-65.0 mV` lower floor of `left_plateau_mean ∈ [-65, -30] mV`:
- **Exact solver** and **patch clamp (`±0.5 mV`)** immediately detected this `1.69 mV` breach and returned **`FAIL`**.
- **Anchored `19 mV` FLIM** (`Lazzari-Dean 2019`) returned **`UNKNOWN`** (`[-89.19, -44.19] mV` straddling `-65 mV`), unable to see the `1.69 mV` violation.
- **Unanchored relative FLIM** returned **`UNKNOWN`** on absolute flanks while still cleanly proving **`center_step = PASS` (`+41.43 ± 0.50 mV`)** on forward and **`FAIL` (`-41.43 ± 0.50 mV`)** on mirrored.

In line with `docs/strategy.md`, `runs/assembloid-rehearsal/result.json` is kept frozen and unmodified. Tab 6 of `docs/dashboard.html` includes an interactive 3-valued debugger where both the frozen `[-65, -30] mV` contract and a physiological resting `[-80, -30] mV` contract can be inspected live as local error and shared calibration offset vary.
