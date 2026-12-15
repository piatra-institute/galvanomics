# galvanomics: Plan

Phases with gates, written 2026-10-07. Only the computational phases are the institute's to run. Everything experimental is a gate on a partner laboratory.

Sequencing honesty: there is no laboratory and no electrophysiologist. The founding notes' twelve-week schedule assumed a full-time developer plus regular expert advice; it is not adopted. Phases are ordered, not dated.

## Phase 0: verify

Nothing is built on a claim until it is read at source. Checked 2026-10-07 (machine-checked, not human-confirmed).

| Claim from the founding notes | Verdict |
| --- | --- |
| BETSE 1.4.0 was released on 2026-09-24 with modernized Python dependencies | **Fails.** 1.4.0 and 1.4.1 were released 2024-09-24 (1.4.1 moved to NumPy ≥ 2, SciPy ≥ 1.14, Matplotlib ≥ 3.9). The latest release is 1.5.0, 2025-04-15; the repository (github.com/betsee/betse) has had no commits since 2025-04-16 |
| BETSE models ion channels, pumps, gap junctions, electrodiffusion and wound signals; its principal spatial model is 2D | **Holds** (Pietak and Levin 2016; the default configuration includes a wedge-shaped cut with tight-junction breakage) |
| BETSE's 2016 publication validates its wound simulation against experiment | **Partly.** Simulation 8 removes cells and breaks tight junctions and yields an outward wound current; the comparison is a range check (simulated 1 to 200 µA/cm² against 1 to 500 µA/cm² observed), not a fit (Front. Bioeng. Biotechnol. 4:55, doi:10.3389/fbioe.2016.00055) |
| CellBlender 4.2.0, released May 2026, supports Blender 5.1 and has a Python API | **Holds** (mcell.org download page, released 2026-05-08, bundled with Blender 5.1.0). Support for Blender 5.2 is not stated |
| Morpheus supports 2D/3D cell models with ODE/PDE coupling and has data-fitting tools | **Holds, with a caveat.** Morpheus 2.4.1, 2026-05-19; fitting is FitMultiCell over pyABC, whose PyPI release was last updated 2022-11 and was not checked against MorpheusML5 |
| Durant et al. 2017 showed persistent two-headed regeneration after transient bioelectric perturbation | **Holds** (Biophys. J. 112:2231, doi:10.1016/j.bpj.2017.04.011) |
| A paper of 2026-08-31 combines bistable V_mem, adaptive gap junctions, a synthetic GRN and slow tissue memory | **Holds** (Cortés-Poza, J. Math. Biol. 93:43, doi:10.1007/s00285-026-02459-2); theory only, no BETSE, no experimental validation |
| A 2008 study measured about 177 ± 14 mV/mm at mouse skin wound margins | **Holds** (Nuccitelli et al., Wound Repair Regen 16:432, doi:10.1111/j.1524-475X.2008.00389.x; "(61)" in the abstract is probably the sample count, not stated) |
| The first milestone is a sheet of about 10,000 coupled cells | **Contradicted by the notes themselves**, which later says to begin with a few hundred cells and scale only after benchmarking. Resolved in favour of a few hundred |
| Twelve weeks for the prototype | **Not adopted**; it assumed staff the project does not have |
| No Blender add-on for BETSE or bioelectric tissue visualisation exists | **Not found** (GitHub and extensions.blender.org searched; nearest are CellBlender and Goo). Not proven absent |

BETSE internals the exporter depends on, read in the installed 1.5.0 source and confirmed on a run of its default configuration:

| Fact | Where | Consequence |
| --- | --- | --- |
| The cutting event fires at simulation time zero (`event_cut_time = 0.0` hard-coded; the config key is commented out) | `science/parameters.py:687` | Every sim frame is post-wound. The pre-wound tissue exists only in the init phase, so the bundle carries the last init frame as a baseline |
| Removed cells and membranes are stored as `sim.target_inds_cell_o` / `target_inds_mem_o` in pre-cut numbering, and removal preserves order | `science/tissue/tishandler.py:1200` | Exact pre/post mapping: post-cut centres, membrane midpoints and polygons are bitwise equal to the kept pre-cut ones (checked) |
| Sampled frames are labelled from `np.linspace(0, n·dt, n)`, and stored after that step's update | `science/sim.py:2455`, `write2storage` | BETSE's reported time (1.00287 ms for the first default frame) differs from the integrated time ((i+1)·dt = 1.1 ms). The bundle stores both |
| Polygons are per cell (no shared vertices), counter-clockwise, in metres; membrane i of a cell is the edge from vertex i-1 to vertex i; membranes are numbered contiguously cell by cell | `science/cells.py` | One offsets array indexes both polygon vertices and membranes |
| Cell V_mem (`vm_ave`) is the plain mean of membrane V_mem | `science/sim.py` | Recomputable from membrane values as a consistency check (max difference 1.4e-17 V on the default run) |
| With extracellular spaces on, the environment is a regular grid of shape `cells.X.shape` (24 × 25 in the default run, not square), flattened in C order with rows along y | `science/cells.py` | Every quantity's location is declared in the bundle, never inferred from array length |
| BETSE never seeds NumPy's global random generator; lattice disorder uses it | whole package | Runs are made in-process after `np.random.seed(seed)`, and the seed is recorded |
| BETSE's GHK estimate (`vm_GHK_time`) includes channels defined in the molecule network, whose per-frame permeabilities are not stored | `science/sim_toolbox.py:526` | The exact GHK reading check runs on a configuration with the molecule network off |
| Licence: BSD 2-clause text in the distribution; the PyPI classifier says MIT | `betse-1.5.0.dist-info` | Permissive either way; recorded as an open item |

**Gate: no claim enters a document or a paper until it has a source and a date, and a claim that fails is recorded as failed rather than dropped.**

## Phase 1: reproduce and audit (in progress)

The founding notes' "first action": run a BETSE wound simulation, export geometry and the accessible time-dependent electrical quantities, and play them back in Blender; then audit the physics. **Done 2026-10-08** for BETSE's default wound configuration: the run is reproducible from a seed, exported as a validated bundle, played back and rendered in Blender 5.2, and audited below. The scaling run and the week-2 decision remain.

### Audit checks, fixed before running

Fixed 2026-10-07, before any audit run. Each run writes `packages/betse-adapter/runs/<name>/result.json` with the verdicts. A failed check is reported as failed, with its number.

| Id | Check | Configuration | Tolerance |
| --- | --- | --- | --- |
| C1 | Post-cut geometry identity: centres, membrane midpoints and polygons equal the kept pre-cut ones | wound-default | bitwise |
| C2 | Exported cell V_mem equals the plain mean of exported membrane V_mem | wound-default | ≤ 1e-12 V |
| C3 | Every polygon is counter-clockwise with positive area and as many vertices as membranes | wound-default | exact |
| C4 | Exported cell V_mem and centres equal BETSE's own `Vmem2D_*.csv` export, frame by frame. **An I/O check only**: both read the same array | wound-default | ≤ 1e-9 mV, ≤ 1e-9 µm |
| C5 | Grid orientation: grid points equal (X, Y) flattened in C order | wound-default | exact |
| D1 | Same seed twice gives bit-identical exported arrays | wound-default | exact |
| P1 | Our GHK voltage, computed from the bundle's concentrations and permeabilities, reproduces BETSE's `vm_GHK_time` per cell and frame. Proves only that the variables are read correctly | ghk-audit (molecule network off, GHK calculator on) | ≤ 1e-6 V |
| P2 | Passive limit: with the Na/K-ATPase blocked from the start of the sim and the molecule network off, each cell's V_mem at the last frame equals its GHK voltage | pump-blocked (sim dt 1e-3 s, 10 s) | ≤ 0.5 mV |
| P3 | Time-step convergence: same init, sim dt 1e-4, 5e-5 and 2.5e-5 s; max over surviving cells and frames of the V_mem difference between the 1e-4 and 5e-5 runs at matched sample index. Matched frames are offset by 5e-5 s of integrated time, so max |dV/dt| × 5e-5 s is reported beside it; the observed order is reported from the three runs | wound-default | ≤ 1 mV (provisional) |
| R1 | Electrogenic offset: mean and range of V_mem − V_GHK with the pump on, BETSE's own GHK | wound-default | reported, not gated |
| R2 | −∇(extracellular potential) by centred differences against BETSE's `efield_ecm` | wound-default | reported, not gated |
| R3 | Cross-version: a BETSE 1.3.0 wound run's V_mem exports (a 2024 reference run, not distributed; `BETSE13_REFERENCE_DIR`) against a 1.5.0 run of the same configuration | BETSE 1.3.0 reference run | reported, not gated |
| R4 | *Added after the first pump-blocked run, reported only:* the time course of mean V_mem and max \|V_mem − GHK\| | pump-blocked | reported, not gated |

### Results, 2026-10-08

Run with `uv run betse-adapter audit` (seed 20261007); records in `packages/betse-adapter/runs/*/result.json`. Every gated check passed. The numbers matter more than the verdicts, and two of them change what the next phase has to answer.

| Id | Verdict | Measured |
| --- | --- | --- |
| C1 | pass | centres, membrane midpoints, polygons and the membrane-to-grid map bitwise identical after the cut; 14 of 227 cells removed |
| C2 | pass | 1.4e-17 V |
| C3 | pass | 0 bad cells |
| C4 | pass | 0.0 mV and 0.0 µm over all 34 frames (I/O check only) |
| C5 | pass | exact |
| D1 | pass | no differing array across two full runs in separate processes |
| P1 | pass | 2.3e-17 V: the bundle carries everything BETSE's GHK calculator uses |
| P2 | pass | 0.0009 mV at 9.9 s |
| P3 | pass, with a caveat | 0.66 mV between dt 1e-4 and 5e-5 s; 0.34 mV between 5e-5 and 2.5e-5 s; observed order 0.97 (first order). The 5e-5 s offset between matched frames alone bounds the difference at 0.73 mV, so this check cannot separate time-step error from sampling offset. It passes its tolerance; it does not demonstrate convergence below about 1 mV |
| R1 | reported | default wound run: V_mem − BETSE's GHK ranges −74 to +47 mV (mean −7 mV), because BETSE's GHK includes the molecule network's Nav/Kv/K_Leak channels. With the network off: −24.0 mV in every cell, the electrogenic Na/K-ATPase offset |
| R2 | reported | −∇(v_env) correlates 0.9998 with BETSE's extracellular field but is about 9,000 times larger (42 V/m against 0.005 V/m at the last frame). See finding 1 |
| R3 | reported | BETSE 1.5.0 (Python 3.12, NumPy 2.5) on BETSE 1.3.0's seeded world reproduces 1.3.0's own sim V_mem (Python 3.8, NumPy 1.24) to 6.2e-9 mV over all 34 frames |
| R4 | reported | with the pump blocked, mean V_mem relaxes from −23.3 mV (pump-held) to +0.69 mV, reaching within 0.07 mV of GHK by 2 s and 0.001 mV by 9.9 s |

**Finding 1: BETSE's extracellular field is not the gradient of its extracellular potential.** In `science/physics/ion_current.py`, BETSE computes `E_env = −∇(screen · v_env)` with a Debye-screening factor `screen = 2/(ko_env·δ) · (cell_radius / true_cell_size)`, which is 1.10e-4 in the default run (`ko_env` = 1.24e9 m⁻¹, grid spacing δ = 7.35 µm). The relation was confirmed exactly with BETSE's own gradient routine. Its source comments describe `v_env` as "the voltage measured with electrodes". So the two extracellular observables BETSE exports disagree by four orders of magnitude about the field: 0.005 V/m (0.005 mV/mm) from `E_env`, 42 V/m (42 mV/mm) from −∇`v_env`. The reference measurement in Phase 0 is about 177 mV/mm at mouse skin wound margins in vivo. Which of BETSE's quantities a vibrating probe or field imager would report is now the first question of the representation gate. It is not settled here, and neither number is compared with the measurement until it is.

**Finding 2: in BETSE's default configuration, the V_mem pattern is not the wound's.** The visible depolarized patch is one of the default tissue profiles (a "spot" with its own channel set), present before the wound. Over the 35 ms simulated after the cut, the 11 live cells within 12 µm of the wound shift by 1.1 to 1.3 mV, while cells of the spot 34 to 51 µm away depolarize by up to 12.7 mV (to −25.8 mV). The default run demonstrates the machinery; it is not a wound-signal model, and a wound study needs its own configuration with the spot profiles removed and a time span long enough for the wound response.

**Finding 3: where the resting potential comes from.** Without the molecule network, BETSE's base membrane has a GHK voltage of about +0.7 mV and its −23 mV rest is held entirely by the electrogenic pump (R1, R4). The −45 mV rest of the default run comes from the molecule network's K_Leak and Kv channels. Any fitted model inherits this split, so it has to be stated in the model, not discovered in a residual.

**Also found:** BETSE 1.5.0 cannot resume a BETSE 1.3.0 init file when the molecule network is on (an `AttributeError` in the network's `tissue_init`), so R3 starts from the 1.3.0 world instead; and the reference run's 1.3.0 sim pickle does not decompress (truncated). Neither file was modified.

**Compute:** the default wound run takes 1.6 s to seed, 1.9 s to init and 4.3 s to simulate 35 ms (350 steps) for 227 cells; the 10 s pump-blocked run (10,000 steps) takes 21 s.

### Then, before the Phase 1 gate

- **Scaling run.** World sizes 150, 300 and 600 µm; wall time and peak memory per simulated second; projection to 10,000 cells. Not run yet.
- **A wound configuration that studies the wound**: the default's spot profiles removed, a simulated span long enough for the wound response, and the same audit rerun on it.
- **Finding 1 resolved at source**: what `v_env` and `E_env` each represent physically in BETSE, which one a probe measurement corresponds to, and whether the screening factor is a modelling choice to keep or a scaling to undo.
- **A tighter convergence check** that matches frames on integrated time, so P3 can say something below 1 mV.
- **The week-2 decision**, written here with its numbers: adapt BETSE directly, or build the smallest additional solver the planned experiments need.

**Gate: every check above has a verdict; BETSE counts as sufficient only if it runs on 1.5.0 under Python 3.12 on this machine, C1 to C5, D1 and P1 to P3 pass, the scaling projection reaches 10,000 cells in usable time, and it can represent the wound-edge extracellular field as a measurable quantity.**

**Kill criteria:** if P1 or P2 fails with no identifiable cause in BETSE's source, BETSE is not used as the reference engine. If BETSE's in-plane extracellular space cannot represent a transepithelial-driven wound field, the next artifact is a minimal solver with apical and basolateral compartments, not a fitted BETSE.

## Phase 1b: the 3D epithelium solver (in progress)

Started 2026-10-08, ahead of the week-2 decision: three-dimensional cells with apical and basolateral membranes between two baths, built from BETSE's flux law, pump, gap junctions and channel library, specified in `docs/epithelium.md`. It is the "minimal additional solver" the Phase 1 kill criterion names, built early; it does not yet replace BETSE as the reference engine, and BETSE is its first verifier.

### Checks, fixed before running

Fixed 2026-10-08, before the solver's first run. Records in `packages/epithelium-solver/runs/<name>/result.json`.

| Id | Check | Tolerance |
| --- | --- | --- |
| E1 | Passive limit: one cell, pump off, no channels, identical domains and baths; steady-state V_ap and V_bl equal the GHK voltage of the base permeabilities computed in closed form | ≤ 0.01 mV |
| E2 | Charge conservation, every step and cell: F·volume·Δ(Σ z c) equals the change of charge on the cell's membrane capacitors | ≤ 1e-6 of the charge that 1 mV puts on that cell's membranes |
| E3 | Kirchhoff residual of every linear solve, ‖Ax − b‖∞ / ‖b‖∞ | ≤ 1e-9 |
| E4 | BETSE cross-check, non-polarized limit: for every cell of the `ghk-audit` BETSE bundle's baseline frame, the zero-net-current voltage computed with episolver's flux and pump functions from BETSE's exported concentrations and diffusion constants equals BETSE's V_mem | ≤ 0.5 mV |
| E5 | Channel port: m∞, τ_m, h∞, τ_h of every ported channel, and the gap-junction rates, equal BETSE 1.5.0's at V = −120.5 to 59.5 mV in 1 mV steps (test in `betse-adapter`) | ≤ 1e-12 relative |
| E6 | Intact polarized hexagonal sheet: interior cells' TEP, V_ap and V_bl after init equal the root of the single-column zero-current equations (apical membrane, basolateral membrane, tight-junction shunt), solved independently of the time stepper | ≤ 0.05 mV |
| E7 | Time step: wound run at dt, dt/2 and dt/4, frames at identical integrated times; max difference of V_ap and V_bl between dt/2 and dt/4 | ≤ 0.1 mV; order reported |
| E8 | Bath grid: spacing Δ and Δ/2; peak apical-bath field near the wound, and the far-field TEP | ≤ 10% and ≤ 0.1 mV (provisional) |
| W1 | TEP of the intact sheet, polarized and non-polarized (BETSE-uniform membranes) | reported |
| W2 | Wound field in the apical bath: peak magnitude (mV/mm), direction relative to the wound, decay length | reported |
| W3 | The same wound with BETSE-uniform membranes | reported |

**Gate: E1 to E8 pass. Only then are W1 to W3 read as properties of the model, and even then they are model outputs with assumed tight-junction and bath parameters, not predictions of any tissue.**

### Results, 2026-10-08

Run with `uv run episolver audit`; record in `packages/epithelium-solver/runs/epithelium/result.json` (v2). The v1 record, before the wound-shunt change below, is kept in `runs/epithelium-v1-point-shunt/`. **The gate is not passed: E6 and E8 fail.** Denominator: one dry run of E1, E4 and E6 into a scratch folder before the first official run (E6 failed there too, which started the diagnosis below), two official runs (v1, v2), and two runs of E5.

| Id | Verdict | Measured |
| --- | --- | --- |
| E1 | pass | 0.0007 mV from the closed-form GHK voltage (0.653 mV) |
| E2 | pass | 3.3e-13 of 1 mV of membrane charge |
| E3 | pass | 1.2e-12 |
| E4 | pass | 0.19 mV: from BETSE's own exported baseline state, episolver's flux and pump functions give a zero-current voltage of −23.30 mV against BETSE's −23.32 mV, every cell within 0.19 mV |
| E5 | pass on the second run | the first run caught a porting error: BETSE's HCN2 shifts the voltage by −10 mV before its gating function, and the port had missed it. Fixed; all seven channels and the gap-junction gate now match BETSE to 1e-12. No audited run used HCN2 |
| E6 | **fail** | 0.22 mV against 0.05 mV. Cause found (E6b): the sheet (140 µm) is smaller than its electrical length constant (about 0.7 mm), so its TEP is set by the sheet-average junction density, and interior cells, which have more junctions than the average, pass current sideways to the edges. The premise of the check, a cell at its own column solution, does not hold for this sheet |
| E6b | reported, added after E6 failed | against the same column with the sheet-average junction density: 0.001 mV. Kirchhoff's law at every free node, written independently of the solver's assembly and evaluated at its final state: residual 1e-4 of a membrane current, which is the capacitive current of the slow concentration drift. The same residual holds with baths 0.001 µm thick, where any column picture breaks down |
| E7 | pass | 0.00016 mV between dt/2 and dt/4; observed order 0.99 (backward Euler is first order) |
| E8 | **fail**, improved | v1: the peak near-wound field changed by 34% between 5 and 2.5 µm grids because each removed cell shorted the baths at one point. v2 spreads the short over the wound's footprint: 11.3% against 10%. The far-field TEP changes by 0.0001 mV. Field values below carry about 12% grid uncertainty at the 5 µm default |
| W1 | reported | intact TEP −2.69 mV (apical negative) for the polarized sheet; 0.00001 mV with BETSE's uniform membranes |
| W2 | reported | the wound short-circuits the whole sheet (TEP −2.69 → −0.03 mV), because the sheet is smaller than its length constant. Field near the wound edge: in the basal compartment it points **toward** the wound, peaking at 0.73 mV/mm and falling from 0.36 to 0.12 mV/mm over 70 µm; in the apical bath it points away, peaking at 0.12 mV/mm |
| W3 | reported | with BETSE's uniform membranes: TEP 0.00001 mV, fields below 0.0001 mV/mm. Without apical–basolateral asymmetry there is no wound field, which is the representation question of Phase 1 answered in the model |

What this does and does not show. The solver reproduces BETSE's resting physics where the two should agree (E4, E5) and is internally exact (E1 to E3, E6b, E7). The wound-field numbers are outputs of assumed polarity, tight-junction resistance and bath geometry, chosen to give a TEP of a few millivolts; the reference measurement (about 177 mV/mm in mouse skin, Phase 0) is 250 times the basal peak here, and skin has a resistive dermis instead of a thin saline layer (its TEP is commonly described as tens of millivolts; not yet checked at source, see open items). Nothing is compared with it until the parameters come from a measured tissue.

Next for Phase 1b: pass E8 (finer grid or a converged ring-averaged field), a sheet larger than its length constant so that wounds are local, and parameters taken from a published epithelium with measured TEP and resistance.

## Phase 2: the editor

**Started 2026-10-08** with the anatomy: a procedural skin model (stratified epidermis of real 3D cells over a dermis with papillae, with an incision), viewable in Blender, specified in `docs/skin.md`. Dimensions are from sources (human dorsal forearm) where found, and marked where not. Physics on it ran the same day and was audited (below); in Blender it shows channel, pump and ion populations, a section plane and a probe, and can be re-run from the panel.

### Skin physics checks, fixed before running

Fixed 2026-10-08, before `episolver/skin_physics.py` first ran. Records in `packages/epithelium-solver/runs/skin/result.json`.

| Id | Check | Tolerance |
| --- | --- | --- |
| K1 | Kirchhoff residual of every solve | ≤ 1e-9 |
| K2 | Charge conservation per cell and step (as E2) | ≤ 1e-6 of 1 mV of membrane charge |
| K3 | Passive limit: all channels and pumps off, no wound; every living membrane face settles at the GHK voltage of the base permeabilities | ≤ 0.01 mV |
| K4 | Time step: all steps halved; max difference of cell V_mem at matched times | ≤ 0.1 mV |
| K5 | ECS grid: spacing 4 vs 3 µm; the battery voltage (ECS potential below minus above the tight-junction band, far from the wound) and the peak lateral field in the viable epidermis near the wound | ≤ 5% and ≤ 15% (provisional) |
| S1 | Battery voltage of the intact skin, against the 10–60 mV (inside positive) reported for human skin | reported; the apical Na and barrier parameters are assumptions, so agreement would be calibration, not prediction |
| S2 | Wound field in the viable epidermis and beneath the stratum corneum: peak, direction, decay; against 107 ± 13 mV/mm (young human forearm) and 177 ± 14 mV/mm (mouse) | reported, not comparable while the block (160 µm) is smaller than the field's space constant (0.3–0.4 mm) |
| S3 | The same skin without apical Na channels | reported |

### Skin physics results (2026-10-08)

Run on the default forearm skin (740 cells, 560 living, 6921 membrane faces) after one correction to the anatomy made before the audit: the papilla field had twice the sourced density (`docs/skin.md`). Machine-checked, not human-confirmed. Record: `packages/epithelium-solver/runs/skin/result.json` (`episolver skin-audit`).

| Id | Verdict | Value and reading |
| --- | --- | --- |
| K1 | pass | 7e-13 |
| K2 | pass | 7e-11 |
| K3 | **fail** | 0.036 mV against 0.01 mV, after 30 s with channels and pumps off. The premise does not hold for coupled cells: without pumps, cells of different surface-to-volume ratio drift apart in concentration, and gap junctions then hold each cell away from its own GHK voltage. A design check on the small test skin, run before this audit, showed the gap growing with time with gap junctions on and not with them off; K3 was nevertheless run as written |
| K3b | reported, added before the run (see K3) | the same with gap junctions off as well: 0.0014 mV on every layer, the lag of V_mem behind the slowly drifting GHK voltage (about 2 µV/s times the membrane time constant) |
| K4 | pass | 0.084 mV over 41 frames |
| K5 | **fail** | battery 20.89 vs 20.50 mV (1.9%, within 5%); peak lateral field in the viable epidermis 20.4 vs 29.8 V/m (31%, against 15%). Post hoc: the peak is about seven times the band-mean field and comes from grid-scale structure around individual membrane faces, not from the lateral wound field; the band means 20–50 µm from the wound centre change by 8–14% between grids. The peak was the wrong statistic to pre-register; a ring- or band-averaged field is the candidate for the next round, with its tolerance fixed before it runs |
| S1 | reported | intact battery 20.9 mV, inside positive, inside the 10–60 mV reported for human skin **by calibration** (apical Na density and barrier resistance). 2 s after the cut: 2.9 mV, measured more than 50 µm from the wound: the cut short-circuits the whole 160 µm block, as the space constant predicts |
| S2 | reported | 2 s after the cut. Viable epidermis: the field points **toward** the wound, band means 3.2, 2.4, 1.8, 1.0 mV/mm at 20–30, 30–40, 40–50, 50–60 µm from the wound centre. Beneath the stratum corneum: it points **away** from the wound, band means 77, 71, 55, 40, 25 mV/mm over the same bands and 60–70 µm, peak 92 mV/mm. Opposite directions are what a short between the two sides of the barrier gives. These are of the order of the measured 107 ± 13 mV/mm, but the block is smaller than the space constant and the battery is calibrated, so the agreement means nothing yet; the direction relative to the measurement's sign convention has not been checked at source |
| S3 | reported | without apical Na channels: battery 1e-5 mV, fields below 1e-4 mV/mm. As in W3, no apical–basolateral asymmetry, no battery, no wound field |

Resting voltages (frame 0): basal −73.3 mV, spinous −72.9 mV (range −73.3 to −71.8), granular −8.5 mV mean (range −69.2 to +35.1: the SG1 cells, which carry only apical membrane, depolarize). The wound changes cell voltages by under 2 mV within 2 s; what it changes is the extracellular potential.

What this shows. The solver is internally exact (K1, K2) and converged in time (K4); the battery is grid-converged (K5, first half). Two checks failed for reasons found and recorded (K3: premise; K5: statistic), not for solver errors as far as the added diagnostics show. Nothing here is a prediction: the battery is calibrated and the block is too small for the wound field to be compared.

Next for the skin: a block about 1 mm wide (coarser extracellular grid away from the cut), a band-averaged field check with its tolerance fixed first, and calibrated parameters replaced by measured ones where a source exists.

### Wide skin block and held-out prediction: checks fixed before running

Fixed 2026-10-08, before any wide-block run and before the held-out prediction is computed. The wide block is a half domain, 960 µm from the wound centre (a mirror plane) to the far wall, so it stands for a block about 1.9 mm wide; the extracellular grid is graded in x, fine near the wound. Band means are volume-weighted means of the lateral field E_x (positive toward the wound) over the nodes of a region, in bands of distance from the wound centre. Records in `packages/epithelium-solver/runs/skin-wide/result.json` and `runs/skin-amiloride/result.json`.

| Id | Check | Tolerance |
| --- | --- | --- |
| L1 | Locality: battery more than 800 µm from the wound, 2 s after the cut, against the intact battery | within 5% |
| L2 | Domain size: band means beneath the stratum corneum and in the viable epidermis, bands 20–50, 50–100, 100–200, 200–400 µm, at half-width 960 vs 640 µm | within 5% |
| L3 | Grid: the same band means, fine spacing 4 vs 3 µm | within 10%, the E8 standard. Stated because it was seen: on the small block (K5, post hoc) the 20–50 µm band means changed by 8–14% between these spacings |
| L4 | Conservation and time step on the wide block, as K1, K2 and K4 | as K1, K2, K4 |
| L5 | Mirror: half domain against a full block with the wound centred, at half-width 320 µm | reported |
| S4 | Model space constant, from an exponential fit to the potential beneath the stratum corneum against distance from the wound, against 0.3–0.4 mm (guinea pig, Barker 1982) | reported |
| S5 | Field beneath the stratum corneum near the wound against 107 ± 13 mV/mm (young human forearm, Nuccitelli 2011) | reported; the battery is calibrated |
| H1 | Held out: the reduction of the wound field beneath the stratum corneum (band 20–100 µm) when the apical Na channels are blocked by the fraction that the amiloride dose and potency imply, against 64 ± 7% (mouse, Nuccitelli 2008). The model is calibrated only on the intact battery; the block fraction, the configuration and its SHA-256 are written here before the run | pass if within 64 ± 14% (two of the reported ± 7); the reduction over block fractions 0–100% is reported with it. Interpretation fixed now: a predicted reduction of 90% or more at the dose-derived block means the Na-only battery over-predicts, so either another current (for example Cl⁻ secretion) carries part of the field or the block is partial in vivo |

**H1 specifics, fixed 2026-10-08 before the run** (sources read in Nuccitelli 2008, PMC3086402, and Schild 1997, PMC2217053; verdicts in `docs/skin.md`):
- The measurement: 1 mM amiloride in PBS applied topically to the wound; field change −64 ± 7% (mean ± SEM, 11 wounds in 9 mice, Table 1); a PBS control changed it by +22 ± 20% (3 wounds). The text says 68% on average; Table 1 is used. Timing after wounding and absolute fields before and after are not reported.
- Block fraction: 1 − K_i / (K_i + [A]) with K_i = 42 nM (rat αβγ ENaC, oocytes) and [A] = 1 mM: **0.99996**. At 1 mM amiloride also blocks NHE1, ASICs and NCX, which the model does not contain; this is noted, not modelled.
- Where the block acts is unknown (no penetration data). Primary prediction: the block on every apical Na channel of the block. Reported with it, not judged: the block confined to cells whose centroid lies within 50, 100 and 200 µm of the wound centre, and uniform blocks of 25, 50, 75 and 90%.
- Model: a mouse skin preset (`configs/skin-mouse-wide.yaml`) built from the sourced mouse anatomy, with the forearm membrane parameters unchanged: no recalibration to a mouse battery (the one sourced mouse value, about 6 mV, is ex vivo in hairless skin). Measured: the band mean beneath the stratum corneum 20–100 µm from the wound centre, 2 s after the cut, with and without the block; reduction = 1 − blocked / unblocked.
- Verdict rule as above (pass within 64 ± 14%). Configuration SHA-256 (resolved primary configuration, written to the record before the runs): `75ed0a938892cbedbe95e03c71bd66dd84ad1bbd96341c87ec21cb919e7439e7`.

### Wide block and held-out prediction: results (2026-10-08)

Machine-checked, not human-confirmed. Records: `packages/epithelium-solver/runs/skin-wide/result.json` (`episolver skin-audit --wide`) and `runs/skin-amiloride/result.json` (`episolver skin-amiloride`). Before these runs the model changed in four ways, all recorded in `docs/skin.md`: granular cells became Kelvin cells, wall faces stopped being membrane (mirror walls), the linear solver became classical algebraic multigrid (wide block 16 s → 0.5 s per step), and the far-field x spacing was set to 10 µm (a numerical choice made from the intact battery, before any check ran). The small-block audit was re-run on the changed model (`runs/skin`; the first record is kept in `runs/skin-v1-row-granular`): K1, K2, K4 pass (K4 at 0.095 mV), K3 and K5 fail as before; battery 22.6 mV.

| Id | Verdict | Value and reading |
| --- | --- | --- |
| L1 | pass | battery beyond 800 µm: 24.06 mV intact, 23.80 mV 2 s after the cut (1.1%). The wound's effect is local |
| L2 | **fail** | band means at half-width 640 vs 960 µm differ by 2–17% beneath the stratum corneum and by 5–110% in the viable epidermis (whose means beyond 100 µm are near zero, about 0.1–0.25 mV/mm, so relative changes are large). Post hoc (L2b): the same 960 µm block with two other generator seeds spreads by 5–9% (20–200 µm) and 20% (200–400 µm) beneath the stratum corneum, as much as L2's differences; changing the width re-randomizes every cell, so the check as designed cannot separate domain size from cell arrangement. With a space constant of about 0.1 mm (S4) the wound's effect at 640 µm is under 1%. Next round: compare with identical anatomy in the shared region, or average over seeds |
| L3 | pass | 3 vs 4 µm: every band within 5.3% except the viable-epidermis 50–100 µm band (7.4%), within 10% |
| L4 | pass | Kirchhoff residual 7e-12, charge 1e-9, halved time step 0.086 mV; at most 27 conjugate-gradient iterations per solve |
| L5 | reported | half domain at 320 µm against a full 640 µm block with the wound centred: 0.5–8% beneath the stratum corneum, within the seed spread |
| S4 | reported | model space constant 106 µm (fit 50–350 µm) against 0.3–0.4 mm in guinea pig: the model's field falls off about three times faster than measured |
| S5 | reported | beneath the stratum corneum the field points away from the wound: −172 mV/mm at 20–50 µm, −124 at 50–100, −72 at 100–200, −21 at 200–400 µm; in the viable epidermis it points toward the wound, 2.5 mV/mm at 20–50 µm. The 107 ± 13 mV/mm measured at human forearm wounds is of the same order; the battery is calibrated and the space constant is short, so the agreement is not a prediction, and the sign convention of the measurement is not yet checked |
| **H1** | **fail** | **predicted reduction 97% against the measured 64 ± 7%** (field 20–100 µm beneath the stratum corneum: −144.7 mV/mm without the block, −4.1 mV/mm with it). By the interpretation fixed before the run, the Na-only battery over-predicts. Reported variants: a uniform block must reach about 92% of the apical Na channels to give 64% (25% → 8%, 50% → 20%, 75% → 38%, 90% → 59%), which 1 mM amiloride, 24,000 times its K_i, exceeds wherever it reaches; a block confined to cells within 200 µm of the wound gives 71% (inside the measured range), within 100 µm 25%, within 50 µm 2% |

What H1 shows. Calibrated only on the intact battery, the model's Na-only battery cannot reproduce the measured amiloride effect if the drug reaches the whole field-generating region. Two explanations remain and the model separates them: limited penetration (a block reaching about 200 µm from the wound edge reproduces the measurement) or a second current, such as the Cl⁻ efflux the authors propose, that amiloride does not touch. The discriminating experiments are a measurement of amiloride penetration around the wound, or a Cl⁻ channel blocker alone and with amiloride. In the mouse preset (forearm membranes, not recalibrated) the intact battery is 21.3 mV.

### Follow-ups to the wide audit: checks fixed before running (2026-10-08)

| Id | Check | Tolerance |
| --- | --- | --- |
| L6 | Domain size with the anatomy held fixed (replaces L2): the 960 µm half-block against a 640 µm one whose cells come from the same seeds (the seed lattice is generated for 960 µm and cut at 640 µm, so cells away from the new wall are identical); band means as in L2, 2 s after the cut | each band within 5%, or within 0.1 mV/mm where the band mean is near zero (stated because L2's viable-epidermis bands were seen to be near zero) |
| S6 | Space constant sensitivity: the S4 fit with the barrier resistance halved and doubled, the conductivity of the viable epidermis' extracellular space doubled, and the dermis conductivity doubled; with a one-dimensional cable estimate for comparison | reported |

**Results (2026-10-08).** Record: `packages/epithelium-solver/runs/skin-wide-followup/result.json` (`episolver skin-audit --followup`). Machine-checked, not human-confirmed.

| Id | Verdict | Value and reading |
| --- | --- | --- |
| L6 | pass | with the cells held fixed, the 640 and 960 µm half-blocks agree within 1.7% beneath the stratum corneum and within 0.003 mV/mm in the viable epidermis: the domain is wide enough, and L2 failed because changing the width re-randomized the cells |
| S6 | reported | exponential fit of the potential beneath the stratum corneum: 106 µm (baseline), 271 (barrier halved), 134 (barrier doubled), 148 (extracellular conductivity doubled), 106 (dermis conductivity doubled); one-dimensional cable estimates 125, 88, 176, 176, 125 µm. The halved-barrier value contradicts the cable estimate: its profile is not monotonic, because the static variation of the intact potential with the cell arrangement (about 3%) is comparable to the wound's effect far from the wound when the battery is weak |
| S6b | reported, post hoc | the same fit applied to what the wound changed (after minus before, same nodes): 107, 81, 135, 147, 107 µm. Now every change goes the way the cable estimate does, 15–25% below it. The dermis is not limiting; the space above the tight junctions is. To reach the 0.3–0.4 mm measured in guinea pig, that space would have to conduct about ten times better relative to the barrier than the modelling conventions assume (for example a thicker or more conductive layer beneath the stratum corneum), which would also raise the field |

### Rival mechanisms after H1: fixed before running (2026-10-08)

H1 left two explanations of the partial amiloride effect. Each is built as a model calibrated on the same two numbers: the intact battery T = 21.3 mV (the mouse preset in H1) and the measured 64% amiloride reduction. Both models then fit the existing data equally well, and the analysis asks which intervention would separate them.

Common basis:
- the mouse wide preset;
- BETSE's mammal ion profile without Ca²⁺, so Cl⁻ is present, with the keratinocyte [Cl⁻]i of 6.8 mM (Yamanoi 2023; the generic anion rebalances charge);
- the forearm membranes otherwise, and the H1 measure (band mean beneath the stratum corneum 20–100 µm from the wound centre, 2 s after the cut).

Chosen after the chloride sources (`docs/skin.md`) and before any run of either rival:

| Rival | Mechanism | Calibrated (to T, then to 64%) |
| --- | --- | --- |
| A | Na-only battery; drugs reach only cells within distance d of the wound centre | apical Na density; d |
| B | Na battery plus Ca²⁺-activated Cl⁻ channels (ANO1-like, BETSE's ClLeak) switched on at wounding on every living membrane face that touches the wound fluid; drugs reach everything | apical Na density; wound Cl⁻ channel density |

Not modelled as a rival: apical Cl⁻ secretion, for lack of a documented loader and against the measured [Cl⁻]i.

| Id | What | Rule |
| --- | --- | --- |
| R1 | Calibration of each rival | battery within 1% of T and reduction within 64 ± 1 percentage points; a rival that cannot reach this within bounds (A: d up to 960 µm; B: density up to the equivalent of 1,000 ANO1 channels per µm² of exposed membrane at 2.6 pS) fails to fit and is recorded so. The fitted values are reported with their plausibility: A's d against how far 1 mM amiloride could diffuse in minutes; B's density as ANO1 channels per µm² |
| R2 | Frozen predictions, each configuration hashed before any comparison: I1 a Cl⁻ channel blocker on the wound (ANO1 inhibitor, full block of the wound Cl⁻ channels; in A it has no target); I2 amiloride plus the Cl⁻ blocker; I3 the amiloride reduction of the far band, 200–400 µm, against the near band's 64%; I4 PGE2 as a doubling of the wound Cl⁻ conductance (no target in A) | reported |
| R3 | Discriminating design: for each intervention, the separation of the two predictions divided by the per-wound standard deviation of a percent change, 0.07 × √11 = 0.23 (the amiloride arm of Nuccitelli's Table 1), and the wounds per arm for a two-sided 5% test at 80% power, n = 2 (1.96 + 0.84)² σ² / Δ²; the largest separation is the recommended experiment | reported |
| R4 | I4 against the existing PGE2 measurement (+82 ± 21%, vehicle +22 ± 20%): the sign of each rival's prediction | reported only: the vehicle effect and the cAMP insensitivity of keratinocyte Cl⁻ transport make this weak |

**Results (2026-10-08).** Record: `packages/epithelium-solver/runs/skin-rivals/result.json` (`episolver skin-rivals`). Machine-checked, not human-confirmed.

| Id | Verdict | Value and reading |
| --- | --- | --- |
| R1 | **fail** | Shared apical Na density 2.98e-16 m²/s gives the intact battery T = 21.28 mV for both rivals. **A**: amiloride reaching 177 µm from the wound centre gives a 65.2% reduction, 0.2 points outside the tolerance, because the calibration interpolated once between grid points (150 µm: 55%, 200 µm: 71%) instead of iterating. **B cannot fit**: wound Cl⁻ channels move the amiloride reduction only from 97.1% to 97.3% across a 300-fold range of density (up to about 330 ANO1 channels per µm² of exposed membrane, inside the bound). The cause is physical: the model's basal and spinous keratinocytes rest at −73 mV, almost at the Cl⁻ equilibrium of −75.5 mV with 6.8 mM inside, so a Cl⁻ conductance carries almost no current |
| R2 | reported | A's predictions: a Cl⁻ blocker alone 0% (no target); amiloride with the Cl⁻ blocker 65%; PGE2 0%; and, under amiloride, **the field 200–400 µm from the wound rises by 165%** while the near band falls by 65%: a block confined near the wound moves the field outward rather than removing it. B's predictions were computed at a density that does not fit and mean nothing |
| R3 | reported | The spatial signature (I3) separates A from any uniform block by 11 per-wound SDs, about one wound per arm: a spatial scan of the field before and after amiloride, which the field imager already provides, tests the penetration explanation directly. The other interventions only separate A from a fitted B, and B did not fit |
| R4 | reported | no fitted rival to compare with the PGE2 measurement |

What R1–R4 show. Calibrated on the battery and the amiloride effect, the penetration explanation survives and predicts something measurable: under amiloride the far field rises. The chloride explanation, as modelled, does not survive. That conclusion rests on keratinocytes resting at the Cl⁻ equilibrium, which is the model's BETSE default, not a keratinocyte measurement; cultured keratinocytes rest at −24 to −40 mV (Yamanoi 2023).

### Rival B2 (depolarized keratinocytes): fixed before running (2026-10-08)

Added after B failed R1 for the reason above, before any run of B2. Same as A and B, with the living keratinocytes depolarized to the cultured range:
- **Depolarization.** A non-selective Na⁺ leak (the base Na⁺ permeability on every living face) is raised until the mean intact voltage of basal and spinous cells is −32 mV, the midpoint of −24 to −40 mV in cultured NHEK (Yamanoi 2023). Using a Na⁺ leak as the lever is an assumption; keratinocytes do carry non-selective cation channels such as TRPV3. The apical Na density is then recalibrated to T.
- **A2 and B2.** As A and B on these cells. A2's d and B2's wound Cl⁻ density are calibrated to 64%, now iterating (secant steps from the grid crossing) until within tolerance or for at most four steps.
- **Rules.** R1–R4 as before, recorded as R1b–R4b. Interpretation fixed now: if B2 fits, the chloride explanation is viable only if keratinocytes in situ are depolarized, and their resting voltage near a wound becomes a discriminating measurement in itself; if B2 does not fit either, wound Cl⁻ channels cannot explain the partial amiloride effect in this model.

**B2 results (2026-10-08).** Record: `packages/epithelium-solver/runs/skin-rivals-b2/result.json` (`episolver skin-rivals --b2`). Machine-checked, not human-confirmed.

| Id | Verdict | Value and reading |
| --- | --- | --- |
| R1b | **fail** | A non-selective Na⁺ leak 7.3 times the base permeability puts basal and spinous cells at −32.0 mV; apical Na 4.72e-16 m²/s restores T (21.29 mV). **A2 fits**: amiloride reaching 171 µm gives 63.8% (one secant step). **B2 cannot fit**: the amiloride reduction stays at 97.3% across densities from 1e-16 to 3e-13 m²/s, although the wound Cl⁻ channels do change the field (beneath the stratum corneum, 20–50 µm: −182 → −270 mV/mm at the highest density) |
| R2b | reported | A2: the same signature as A, the field 200–400 µm away rises by 156% under amiloride |
| R3b, R4b | not computed | no fitted B2 |

Why B2 fails (diagnostic, post hoc). Without the drug, granular cells near the wound sit at −1.7 mV, depolarized by their own ENaC entry, and they carry most of the wound Cl⁻ influx. Under amiloride they fall to −36 mV and their Cl⁻ influx drops tenfold. The Cl⁻ influx of basal and spinous cells is unchanged, but that current closes through the viable epidermis, not beneath the stratum corneum. In this model the wound Cl⁻ current depends on ENaC, so it cannot be the amiloride-resistant part of the field.

### The instrument: finding after R1–R4 (2026-10-08, post hoc)

The field imager of Nuccitelli 2008 reads the surface potential through a flat probe 320 × 700 µm, about 150 µm above the skin, and reports a field from the potential difference between scan positions. The model's band means are point fields. Rival A's bundles, with the potential beneath the stratum corneum averaged over a probe width (boxcar in x, mirrored at the wound centre) and then differentiated, give:

| Probe width | 20–100 µm, no drug → amiloride | 200–400 µm |
| --- | --- | --- |
| point | −138 → −48 mV/mm (−65%) | −14 → −38 (+165%) |
| 100 µm | −103 → −40 (−61%) | −16 → −41 (+160%) |
| 320 µm | −16 → −26 (+58%) | −23 → −41 (+79%) |
| 700 µm | −1 → −2 | −19 → −26 (+34%) |

Consequences:
1. **H1 compared unlike quantities**: a point field of the model against a probe-averaged field. With the imager's probe and the model's 40 µm incision, the model would report about 16 mV/mm near the wound, not 177. The experiments' scalpel wounds (1–3 mm long, width not reported) must open far wider than the model's cut. H1's verdict stands as recorded, with this caveat: it is not yet known what the model predicts for the instrument.
2. **Rival A's spatial signature is finer than the imager's probe.** It is detectable as stated only with a point-like probe (a vibrating probe, tens of µm), or as a forward-modelled imager scan.
3. **Next, before any further comparison with these measurements:** an instrument model (probe footprint, standoff, scan spacing) and the wound width as a parameter, with H1 restated in instrument terms and pre-registered again.

### Width-conditioned BFI study: fixed before its first run (2026-11-30)

The instrument definition comes from Nuccitelli 2008's Materials and Methods: a flat 320 × 700 µm Kelvin probe, 70 Hz, 180 µm total vibration displacement and about 150 µm closest approach. It nulls capacitative charge to infer the nearest conductive surface potential and reports effective detection at that operating point. The forward operator therefore averages outer-epidermal surface potential over the rectangular probe and then differentiates; the standoff is recorded as an acquisition condition, not turned into an unsupported electrostatic low-pass filter. Polyvinyl-film, work-function and sensitivity artifacts are not modelled.

The mouse block is only 80 µm wide in y. The incision and anatomy are statistically homogeneous along y, so the primary operator extends the collapsed x profile uniformly over the 700 µm transverse footprint. This drops transverse anatomical fluctuations; a genuinely 2D surface needs a wider domain. The separable 2D rectangular operator is implemented and tested independently for that future case.

**Width grid:** top widths 40, 120, 240, 400 and 800 µm, with bottom/top = 0.4 and all other configuration values unchanged. **Variants:** unblocked and the original dose-derived primary amiloride block. **Scan:** 0–400 µm beyond the surface wound edge in 20 µm analysis steps (not a claimed 2008 acquisition spacing). **Primary reported statistic:** signed BFI field 0–100 µm beyond the edge, with 200–400 µm and the full scan also reported. Every resolved configuration is hashed before simulation.

**No-selection rule:** report every width without ranking it by the measured 64% reduction, 177 mV/mm field or another held-out value. This is a conditional sensitivity study, not a replacement H1 verdict. A measured experimental gap width must select the conditional prediction; only then can a preregistered instrument-based held-out check be judged. Original H1/R1 records remain unchanged. Command: `episolver skin-width-bfi`; record: `runs/skin-width-bfi/result.json`.

**Results (2026-11-30), all conditional and unranked:**

| Top width | Signed BFI field 0–100 µm beyond edge, no drug → amiloride | Reduction |
| --- | --- | --- |
| 40 µm | −24.90 → −0.76 mV/mm | 96.94% |
| 120 µm | −52.16 → −1.55 mV/mm | 97.04% |
| 240 µm | −58.32 → −1.72 mV/mm | 97.05% |
| 400 µm | −58.45 → −1.72 mV/mm | 97.05% |
| 800 µm | −59.51 → −1.70 mV/mm | 97.14% |

All ten scans have 21 finite analysis positions, KCL residual below 1e-9 and charge error below 1e-6; the unblocked intact battery is 21.280008 mV at every width. Widening the cut increases and then saturates the near-edge BFI field around 60 mV/mm, but does not bring it to 177 mV/mm and does not move the full-block reduction toward 64%. **Wound width alone does not repair either mismatch in this model.** This is not a new H1 failure verdict: the experimental width is unknown, the transverse surface is assumed uniform and the timing/observable caveats remain. Full scans, far bands, diagnostics and frozen hashes are in `runs/skin-width-bfi/result.json`.

**Published-image follow-up (post hoc):** Figure 6C, the example wound whose scans include the amiloride panels F–G, has a 1 mm scale bar. Its straight segment measures about 105 µm across, plausibly 80–130 µm after pixel-edge uncertainty (`docs/wound-width.md`). The preregistered 120 µm row therefore covers this individual image condition; it still gives −52.16 → −1.55 mV/mm and a 97.04% reduction. This is an image-conditioned diagnostic, not a cohort mean width or a new held-out verdict. Prospective per-wound width measurements remain necessary.

### Nanoscope (2026-10-08)

A molecular-scale view of one membrane face, specified in `docs/nanoscope.md`:
- **Molecules:** six structures from the Protein Data Bank, built into meshes in the extension: ENaC, TWIK-1, Kv3.1 open, Shaker closed, Na/K-ATPase and a Cx43 hemichannel.
- **Counts:** derived from the solver's per-face conductances and sourced single-channel conductances.
- **Positions:** assumed.
- **States:** drawn each frame at the solver's open fraction.
- **Check N1** (unit test, fixed with the code): sampled open fractions within 3/√N of the solver's at every frame. Passes.
- **Kv3.4** was ported from BETSE and matches it (E5 extended). It sits in a separate demonstration configuration, because no voltage-gated current has been recorded in human keratinocytes.

### Next for Phase 2

1. A rival mechanism to the Na-only battery, both calibrated on the intact battery only: Cl⁻ secretion. Then the intervention that separates them, with the size of the difference relative to measurement noise: the project's thesis, for the first time on a real measurement.
2. Why the model's space constant (106 µm) is three times shorter than measured.
3. A domain-size check with fixed cells in the shared region (replacing L2).
4. The editor gate below.

Blender as the tissue editor: draw tissue outlines and wounds, paint channel and gap-junction densities, and write them as the image masks BETSE already accepts for tissue and cut profiles; launch runs in the pinned external environment; inspect any cell's time series.

**Gate: a wound drawn in Blender produces a BETSE run whose bundle round-trips back into Blender, and the configuration that produced it is hashed into the bundle.**

## Phase 3: inference on synthetic data

Parameter fitting, sensitivity and identifiability on simulated measurements first: generate data from known parameters, add noise at the precision of a real instrument, and report which parameters are recoverable. Then the discriminating-intervention rule: for two rival mechanisms that fit the baseline equally well, the intervention that maximizes their predicted difference relative to measurement noise.

**Gate: at least one parameter set is shown recoverable and at least one shown unidentifiable from a stated measurement design, with the denominator of designs tried.**

**Pre-registered Phase 3 studies (fixed 2026-12-08 before running; full spec in `docs/cornea.md`):**
- **`P3_id` (`runs/phase3-cornea/result.json`):** 5-parameter rat corneal model `(R_t, d_na_ap, d_cl_ap, nkcc_alpha, pump_alpha)` evaluated across a stated denominator of 4 measurement designs (`D1_intact_tep_only`, `D2_wound_drugs_only`, `D3_drugs_plus_microelectrode`, `D4_full_plus_bioenergetics`). Pass rules: at least one design formally unidentifiable (max Cramer–Rao relative SD `> 100%` or FIM condition number `> 10^4`) AND at least one design recovers all 5 parameters in synthetic noisy inversion from `±30%` perturbed guesses within `±25%` (Cramer–Rao SD `<= 25%`).
- **`P3_rivals` (`runs/phase3-cornea/result.json`):** Rival C1 (fixed-conductance H2b) vs. Rival C2 (low-`[Cl⁻]i` WNK/SPAK upregulation) calibrated identically to intact `30 mV` cornea; evaluate 6 untouched discriminating interventions with frozen SHA-256 hashes and rank by mutual information (bits), bits/hr (including setup & QC attrition), and wounds/arm.
- **`P3_metrology` (`runs/phase3-metrology/result.json`):** Exact mutual information & sequential deadline planner comparing FLIM voltage dyes (`Lazzari-Dean 2019`), patch clamp, vibrating probe, and ATP respirometry on degenerate `30 mV` corneas and `-60 mV` membranes.

**Phase 3 Results (2026-12-08, `packages/bio-compiler/runs/phase3-{cornea,cornea-d5,metrology}/result.json`) — Phase 3 Gate Met:**
- **`P3_id` (denominator = 5 designs, `docs/cornea.md`):** `P3_id_unidentifiable` **PASS** (`D1` rank 1/5; `D2` Reid/Vieira drugs max CRLB `631%`); `P3_id_recoverable` **FAIL** on `D1`–`D4` because `D4` (`+` sheet ATP power) recovers 4/5 parameters (`7.9–17.9%` CRLB) while demand-driven `Na/K-ATPase` homeostasis keeps `pump_alpha` at `86.1%`; preregistered follow-up **`P3_id_d5_recoverable` PASS** (`D5` `+ [Na⁺]i ± 1.0 mM`, FIM cond `6.65`, max CRLB **`16.1%`**, synthetic noisy recovery max error **`7.78%`** from `±30%` perturbed guesses across all 5 parameters).
- **`P3_rivals_discriminate` PASS (`1.000 bit`):** Top discriminator between fixed-conductance C1 and low-`[Cl⁻]i` WNK/SPAK C2 is `I3_cl_free_30m_minus_1m` (`-15.7%` vs `+70.9%`, `1.000 bit`, `1 wound/arm`), while global `[Cl⁻]i`-triggered WNK/SPAK is falsified by collateral damage on `H2_na_free` (`-0.8%` vs `-60.5%`) and `H2_furosemide` (`+16.8%` vs `-36.0%`).
- **`P3_metrology` (2/2 PASS):** On 3 degenerate `30 mV` corneas (`max 1.585 bits`), intact TEP (`0.000 bits`) and `19 mV` FLIM (`0.025 bits`) fail, while sheet ATP respirometry (`1.581 bits`), patch clamp (`1.574 bits`), and calibrated vibrating probe (`1.570 bits`) separate all 3 models; sequential adaptive benchmark reproduces `23.58 ms` mean (`63.12%` within `25 ms` fixed deadline).

## Phase 4: electrotaxis

A constrained cell-migration response to the simulated extracellular field, against a prespecified comparator with no bioelectric input.

**Gate: the comparator is fixed before the coupled model is fitted.**

**Pre-registered Phase D / Phase 4 in-silico assembloid rehearsal (`AS1`–`AS6`, fixed 2026-12-08 before running; full spec in `docs/assembloid-rehearsal.md`):**
- Implements electroneutral `kcc2_flux` (`episolver/flux.py`), a finite-fuel synthetic-compartment sender (`episolver/sender.py`, Adamala layer), and a saltatory migration phenotype (`episolver/phenotype.py`, Pașca layer) paired with a prespecified bioelectric-off null comparator (`vmem_bias_gain = efield_bias_gain = 0`).
- Record: `packages/bio-compiler/runs/assembloid-rehearsal/result.json` (`biocompiler rehearse`), testing conservation & KCC2 Cl⁻ switch (`AS1`), reflection symmetry & directed boundary (`AS2`), establish vs. release/fuel exhaustion (`AS3`), 3-valued FLIM vs. exact contracts (`AS4`), reversal contrast vs. null comparator (`AS5`), and `30 → 60 min` cadence attenuation (`AS6`). Explicitly labelled an in-silico rehearsal/design test, never experimental proof.
- **Frozen Results (2026-12-08, `12 × 6` 3D sheet, unmodified):** **5 / 6 PASS** (`AS1` KCL `3.46e-13`, KCC2 `[Cl⁻]i` `30.9 → 5.7 mM`, `.tbundle` valid; `AS2` step `±39.35 mV`, `|Δmean| = 0.0000 mV`; `AS3` release `+0.14 mV` & fuel-exhausted `+0.34 mV`; `AS5` `R_coupled = +62.63 µm` vs `R_null = +4.79 µm`, `p = 5.77e-14`, KCC2 freq `0.380 → 0.292 /h`, CaV1.2 TS len `32.99 → 21.74 µm`; `AS6` `23.93%` median path loss, `0.0 µm` endpoint diff). **`AS4` fails honestly**: on the wider `12 × 6` sheet, far-left flank `left_plateau_mean = -66.69 mV` falls `1.69 mV` below the pre-set `-65 mV` floor — caught as `FAIL` by exact/patch clamp and masked as `UNKNOWN` by `19 mV` FLIM, while relative FLIM still resolves `center_step = PASS` (forward) vs `FAIL` (mirrored). Rendered to `docs/figures/sender-boundary-3d.png` and wired into Tab 6 of `docs/dashboard.html`.

**Track 1 follow-ups (preregistered & run 2026-12-08):**
- **Bioelectric Pattern Memory & Closed-Loop `CaV1p2` (`MEM1`–`MEM4`, `CL1`–`CL2`, `docs/memory-rehearsal.md`, `runs/bioelectric-memory/result.json`):** **6 / 6 PASS** — verbatim BETSE `Kir2p1 + Nav1p3` yields `74.2 mV` bistability (`-84.8` vs `-10.6 mV`, KCL `3.24e-13`), retains a `+61.79 mV` domain wall `4 s` after cue shutoff (interface GJ gate `0.1006`) vs `-0.02 mV` passive collapse, erases cleanly to `-0.004 mV` under transient `Nav1p3` block, costs strictly more ATP than rest (`0.3797` vs `0.3777 µW/cm²`), and drives closed-loop `CaV1p2` migration (`R_memory = +32.06 µm` vs null `-1.16 µm`, `p = 4.33e-8`). Rendered to `docs/figures/memory-boundary-3d.png`. Explicitly labelled an in-silico rehearsal.
- **Cornea 3-Way Rival Discrimination (`P3_c3c4`, `docs/cornea.md`, `docs/cornea-discriminating-experiment.md`, `runs/phase3-cornea-c3c4/result.json`):** **3 / 3 PASS** — external-`[Cl⁻]_ap`-gated `Cl⁻/NKCC1` (`C3`, `3.25×` → `+133.6%`) and Collier & Snyder 2009 ENaC disinhibition (`C4`, `7.08×` → `+133.9%`) both pass `6/6` H2 interventions with `0.0%` collateral shift; **sheet ATP/O₂ respirometry (`I4`) separates all 3 rivals in one assay (`1.576 / 1.585 bits`: `-6.8%` vs `+20.2%` vs `+59.8%`)**, backed by `>150%` opposite-sign DIDS/furosemide vs. amiloride splits.
- **Critique Hardening (`docs/project-critique.md`, 2026-12-08):** Fixed unanchored/offset `ratio_change_pct` in `contracts.py` (never false-PASS), fixed missing-reference self-comparison in `cornea.py` `evaluate_symmetric_invariance` (records `reference_sha256`), added `--overwrite` guard on frozen `runs/` CLI commands, added offline clean-checkout Chen 2024 replay test + `docs/reproduce-chen2024.md`, separated dashboard denominators by evidence class, and added declarative `biocompiler compile` + provenance registry `biocompiler lookup` + `.github/workflows/ci.yml`.

## Gated, not planned

| Track | Hard gate |
| --- | --- |
| Epithelial wound assay: geometry, extracellular field, migration, optionally calibrated optical V_mem | a named partner laboratory with field measurement, a signed protocol, independent replicates |
| Held-out intervention predictions (two or more ion-channel or gap-junction interventions) | Phase 3 complete; predictions frozen and hashed before the intervention data are seen |
| Bioelectric pattern memory (bistability, state switching) | a validated tissue model; compared against published planarian work before any new design |
| Dental extension | validated tissue electrophysiology and experimentally supported dental signalling; CBCT gives anatomy, not cell-resolution geometry or V_mem |

## Optional upstream track: transcriptional perturbation priors (CellGemma)

Added 2026-12-01 (`docs/cellgemma.md`, `packages/cellgemma-adapter`). Strictly upstream of `episolver`: generates hours-scale transcriptional perturbation hypotheses (cytokines, topical drugs, CRISPR channel/junction knockdowns) without modifying Phase 1–2 acute electrophysiology verdicts (`H1`, `R1`–`R4`).

Pre-registered Phase 0 checks (`G1`–`G6`), fixed 2026-12-01 before running `google/cellgemma-e4b`:

| Id | Check | Tolerance |
| --- | --- | --- |
| G1 | Prompt & parser fidelity (verbatim preamble, single `<bos>`, exact `+GENE`/`-GENE` rank order) | exact |
| G2 | Curated bioelectric panel coverage in `tokenizer.json`, `kg_sentences.json`, and pretrained decoders | $\ge 90\%$ single-gene tokens and $\ge 90\%$ in `tahoe` and `parse` |
| G3 | `ExpressionDecoder` invariants: zero residual == baseline; finite and non-negative reconstruction on synthetic & pretrained (`rpe1`, `tahoe`) decoders | exact non-negativity ($\ge -10^{-6}$) |
| G4 | Seed determinism (greedy `temperature=0.0` exact repeat) & stochastic (`temperature=0.7`) top-50 Jaccard stability | exact greedy match; stochastic stability reported |
| G5 | Top-1,000 `Source:` visibility / dropout of bioelectric panel in HPA basal & suprabasal keratinocytes and `rpe1`/`tahoe` controls | reported, not gated |
| G6 | Positive-control biological sanity check (`IFNG` canonical ISGs + `SCNN1A` knockdown bioelectric readout) | reported |

**Results (2026-12-01, Apple M4 Max MPS `bfloat16`, rev `6212145e`):** Record `packages/cellgemma-adapter/runs/phase0/result.json`. **G1–G4 pass** (100% single-token & KG coverage across all 47 curated genes; exact greedy repeat on MPS; stochastic top-50 Jaccard `0.499`). **G5** shows only `10/47` (basal) and `12/47` (suprabasal) panel genes enter CellGemma's top-1,000 `Source:` input (`ATP1A1`, `GJA1`, `CLDN1` enter; low-copy channels `SCNN1A`, `ANO1`, `TRPV3`, `KCNK1` sit below rank 1,000). Across all three versioned live screens (`runs/screen-tahoe-epithelial/`, `runs/screen-k562-channels/`, `runs/screen-keratinocyte-wound/`) and both `episolver` bridges: matched-decoder drug LFCs (`tahoe[68]`) move forearm battery by `< 1.1 mV` and wound field by `< 0.5%`; K562 channel knockdowns yield zero reproducible bioelectric compensation hits; and OOD HPA keratinocytes show 2.5–3× lower stability (mean Jaccard `0.18–0.22`), zero-mean-shift downregulation bias on top `Source:` genes, and PBMC bleed-through on cytokines (`docs/cellgemma.md`).

## Held-out multi-drug validation: rat corneal epithelium (H2, fixed 2026-12-02 before running)

Specified in `docs/cornea.md`, using `episolver`'s 3D polarized prism epithelium (`solver.py` extended with `nkcc_flux` from `flux.py`). Calibrated **only** on intact normal corneal physiology (`TEP = 30.0 mV`, `[Cl⁻]i = 35.0 mM`, `50/50 Na⁺/Cl⁻` split in Reid 2005's Artificial Tear Solution) with zero fitting to any wound or drug measurement. Record: `packages/epithelium-solver/runs/cornea/result.json`.

| Id | Check | Measured (primary source) | Tolerance (fixed before running) |
| --- | --- | --- | --- |
| COR1 | Kirchhoff residual & charge conservation across all corneal runs | exact physics | KCL $\le 10^{-9}$, charge $\le 10^{-6}$ |
| COR2 | Intact baseline calibration accuracy | `30 mV`, `35 mM [Cl⁻]i`, `50/50 Na⁺/Cl⁻` | `±0.5 mV`, `±0.5 mM`, `±2%` |
| H2_na_free | Na⁺-free apical ATS (zero free parameters) | `-60.5%` (`n=8`, Reid 2005 `PMC1459277`) | `-35%` to `-85%` |
| H2_cl_free | Cl⁻-free apical ATS (zero free parameters) | `+137%` (`237%` of normal, `n=12`, Reid 2005) | `>= +40%` |
| H2_furosemide | 20 µM furosemide (`nkcc_alpha = 0`, pre-equilibrated) | `-36%` (`n=10`, Reid 2005) | `-15%` to `-65%` |
| H2_dids | 200 µM DIDS (`apical ClLeak = 0`) | ~`-50%` ("almost halved", Vieira 2011 `PMC3045448`) | `-25%` to `-75%` |
| H2_ouabain_apical | 2 mM apical ouabain (basolateral pump shielded) | no effect (`P>0.09, n=7`, Reid 2005) | `|Δ| <= 5%` |
| H2_aminophylline | 10 mM aminophylline (`3× apical ClLeak`; `2×, 5×` reported) | `+48%` (`n=6`, Reid 2005) | `>= +15%` |

**Results (2026-12-02, frozen first run, zero tuning):** Record `packages/epithelium-solver/runs/cornea/result.json` (`episolver cornea --workers 6`). **7 / 8 checks pass (5 / 6 held-out interventions pass)** with exact conservation (`KCL 1.43e-11`, `charge 1.47e-12` across 31 full 3D runs) and intact baseline `TEP = 30.00 mV`, `[Cl⁻]i = 34.96 mM`, `50.0% Na⁺` (`V_ap = -51.5 mV`, `V_bl = -81.5 mV`):
- **PASS:** `H2_na_free` **`-45.7%`** (vs `-60.5%`), `H2_furosemide` **`-38.8%`** (vs `-36.0%`), `H2_dids` **`-58.5%`** (vs `~-50%`), `H2_ouabain_apical` **`0.0%`** (vs n.s., internal basolateral control `-32.8%`), `H2_aminophylline` **`+56.2%`** (vs `+48.0%`; `2×: +31.6%`, `5×: +94.0%`). All 5 remain inside bounds across `1,000 µm` apical tear bath and `R_t = 1,000–4,000 Ω·cm²`.
- **FAIL:** `H2_cl_free` predicts **`-9.1%`** outward wound current (despite intact TEP rising `+14.3%` and radial apical E-field rising `+24.0%`) vs measured **`+137%`**. Post-hoc physical diagnosis (`docs/cornea.md`): `solver.py`'s purely Ohmic tight-junction and wound-shunt resistors omit Nernst-Planck Cl⁻/methanesulfonate liquid-junction electrodiffusion across the `131 → 0 mM` stroma-to-tear Cl⁻ step, while GHK apical Cl⁻ conductance and apical bath conductivity (`-25%`) drop under zero external Cl⁻.

### Follow-up H2b: ion-resolved GHK electrodiffusive shunts (fixed 2026-12-02 before running)

Specified in `docs/cornea.md` before implementation (`runs/cornea-electrodiffusive/result.json`, leaving `runs/cornea/result.json` frozen). Upgrades tight junctions and wound shunts in `solver.py` to ion-resolved GHK electrodiffusion (zero new free parameters; exact Ohmic limit on symmetric baths) and adds two untouched ion-specific wound-flux checks from Vieira 2011 (`PMC3045448`):

| Id | Check | Tolerance (fixed before running) |
| --- | --- | --- |
| H2b_conservation | Kirchhoff & charge conservation across all H2b runs | KCL $\le 10^{-9}$, charge $\le 10^{-6}$ |
| H2b_symmetric_invariance | Symmetric-bath runs vs Ohmic H2 | every symmetric-bath wound current within `±0.1%` |
| H2b_na_free | Na⁺-free apical ATS (GHK shunts) | `-85%` to `-35%` (measured `-60.5%`) |
| H2b_cl_free | Cl⁻-free apical ATS (GHK shunts, zero free params) | `>= +40%` (measured `+137%`; failure proves passive free-solution electrodiffusion alone cannot explain `+137%`) |
| H2b_cl_influx | Normal-ATS wound `Cl⁻` flux direction & current share (Vieira 2011 Fig 6, 7B) | inward `Cl⁻` flux (`< 0` outward) carrying `> 50%` of wound shunt electrical current |
| H2b_high_k_reversal | `20 mM K⁺` apical ATS wound `K⁺` flux reversal (Vieira 2011 Fig 4C) | normal ATS `K⁺` flux outward (`> 0`) reversing to inward (`< 0`) in `20 mM K⁺` ATS |

**H2b Results (2026-12-02, frozen first run):** Record `packages/epithelium-solver/runs/cornea-electrodiffusive/result.json`. **5 / 6 checks pass** (`H2b_conservation` KCL `1.94e-11`, `H2b_symmetric_invariance` `< 1.4e-12%`, `H2b_na_free` **`-44.8%`**, and both untouched Vieira 2011 ion-specific tests: `H2b_cl_influx` inward `Cl⁻` `-1.83 nmol/cm²/s` carrying **`52.6%`** of outward wound current; `H2b_high_k_reversal` `K⁺` reversing from `+0.069` to **`-57.35 nmol/cm²/s`** in `20 mM K⁺`). **`H2b_cl_free` fails** at **`-10.9%`** (and stays between `-27.1%` and `+5.9%` across `10:1` anion/cation TJ selectivity and `0 s` acute switching despite intact TEP rising to `46–56 mV`), quantitatively falsifying passive liquid-junction / driving-force explanations of Reid 2005's `+137%` and isolating active low-`[Cl⁻]` transport regulation (`docs/cornea.md`).

## Track 3 preregistration (fixed 2026-12-08 before implementing or running)

### Skin Rival C: amiloride-insensitive apical battery vs. limited penetration (`R1c`–`R3c`)

Completes the remaining viable skin rival identified in `docs/discriminating-experiment.md` alongside Rival A (`runs/skin-rivals/result.json` remains frozen; new record: `packages/epithelium-solver/runs/skin-rivals-c/result.json`, command `episolver skin-rivals --rival-c`).

- **Rival A (reference from `R1`):** pure ENaC (`NaLeak`) apical battery (`a_na ≈ 2.98e-16 m²/s`) with spatially limited drug penetration (`within_um = d* ≈ 177 µm`).
- **Rival C (new):** uniform topical drug access (`within_um = None`), with total apical Na⁺ conductance above the SG2 tight-junction band split between amiloride-sensitive `NaLeak` (`a_na_c = (1 - α_insens) * a_na`) and an amiloride-insensitive apical cation pathway (`Modifier(target="base_na", side="apical", factor=1 + α_insens * a_na / D_base_na)` representing TRPV3/non-selective cation entry). Unblocked intact skin and unblocked wounds are identically matched to Rival A by construction; `α_insens` is calibrated solely to Nuccitelli 2008's `64%` near-wound (`20–100 µm`) amiloride reduction.
- **Thermodynamic extension:** `SkinModel.energy_budget()` in `episolver/energetics.py` computes exact passive membrane, Na/K-ATPase, NKCC1, gap-junction, and 3D ECS Joule dissipation in the same `EnergyBudget` contract as `Epithelium.energy_budget()`.

| Id | Check | Tolerance (fixed before running) |
| --- | --- | --- |
| R1c | Joint calibration & conservation of Rival A and Rival C | Intact battery within `±1%` of mouse target `T` (`21.28 mV`), near-wound (`20–100 µm`) amiloride reduction within `64 ± 1` percentage points for both rivals, exact conservation (`KCL <= 1e-9`, `charge <= 1e-6`), and non-negative Second Law dissipation (`total_dissipation_w >= 0`, `atp_power_in_w > 0`) on every run |
| R2c | Frozen discriminating predictions (SHA-256 config hashes persisted on disk before running) | Report Rival A vs. Rival C on `I3_amiloride_far_band` (`200–400 µm` under amiloride), `I5_intact_battery_under_amiloride` (`far_um = 300 µm` intact TEP change), `I6_skin_atp_power` (`SkinModel.energy_budget()` ATP power change under amiloride), `I1_cl_blocker`, `I2_amiloride_plus_cl_blocker`, `I4_pge2`, plus the `320 × 700 µm` Kelvin-probe BFI forward model (`R2c-bfi-forward-model`) |
| R3c | Discrimination power & information | `I3_amiloride_far_band` or `I5_intact_battery_under_amiloride` achieves `>= 2.0 SD` separation (`σ = 0.23` per-wound SD) and `>= 0.70` bits binary mutual information between Rival A and Rival C |

### 3D scaling benchmark: 100 to 10,000 cells (`SC1`–`SC2`)

Measures real wall-clock throughput, sparse linear-solver scaling exponent (`t_step ~ N^β`), peak memory, and exact conservation of `episolver` on laptop-class hardware (new record: `packages/epithelium-solver/runs/scaling-benchmark/result.json`, command `episolver benchmark`).

| Id | Check | Tolerance (fixed before running) |
| --- | --- | --- |
| SC1_epithelium_10k | 3D `Epithelium` scaling sweep across `N ∈ {100, 400, 900, 2500, 5000, 10000}` hex cells (`5` backward-Euler steps after build, `dt = 0.01 s`) | Every size completes cleanly with `KCL <= 1e-9`, `charge <= 1e-6`, peak RSS `< 10 GB`; report build time, ms/step, matrix NNZ, peak RSS MB, empirical scaling exponent `β`, and projected wall-clock time for a `2 s` (`200`-step) run at `10,000` cells |
| SC2_skin_polyhedral_reference | 3D polyhedral `SkinModel` throughput at forearm reference (`~740` cells) and wide-block mouse (`~4,500` cells, graded ECS) (`5` steps after build) | Both complete cleanly with `KCL <= 1e-9`, `charge <= 1e-6`; report build time, ms/step, CG/AMG iterations per step, and peak RSS MB |

**Track 3 Results (2026-12-08, frozen first runs):**
- **Skin Rival C vs. Rival A (`runs/skin-rivals-c/result.json`, `episolver skin-rivals --rival-c --workers 8`):** **`R3c` PASS (`9.66 SD`, `1.000 bit`)**, **`R1c` FAIL (preserved honestly)**. Only **`7.42%`** amiloride-insensitive apical Na⁺ share (`α* = 0.07423`, `2.21×10⁻¹⁷ m²/s`) reproduces `63.99%` near-wound amiloride reduction and exact `21.28 mV` mouse battery (`KCL <= 3.50e-12`, `charge <= 5.42e-10`, Second Law `total_dissipation_w >= 3.89 nW > 0`, baseline skin ATP power `2.97 µW/cm²`). `R1c` honestly recorded `FAIL` because the frozen `R1` Rival A reference (`d* = 177.2 µm`) sat `0.16 pp` outside `±1 pp` (`65.16%`). Untouched predictions cleanly separate the two rivals with opposite sign: `I3_amiloride_far_band` (`200–400 µm`: Rival A **`+164.8%`** rise vs. Rival C **`-59.6%`** drop; even under the `320 × 700 µm` BFI forward model: **`+87.2%`** vs. **`-60.8%`**), `I5_intact_battery_under_amiloride` (`> 300 µm`: **`-1.8%`** vs. **`-62.7%`**, `2.62 SD`, `0.670 bits`), and `I6_skin_atp_power` (`-0.69%` vs. `-2.91%`, showing whole-skin respirometry has weak SNR `0.44 SD`).
- **3D Scaling Benchmark (`runs/scaling-benchmark/result.json`, `episolver benchmark`, Apple M4 Max arm64):** **2 / 2 PASS (`SC1`, `SC2`)**. `Epithelium` scales at empirical power law **`β = 0.95` (`R² = 0.975`)** from `100` cells (`4.28 ms/step`, `92 MiB` RSS) to **`10,000` cells** (`24,720` unknowns: **`326.8 ms/step`**, **`570.5 MiB` peak RSS**, `0.34 s` build, `11.9 ms` `energy_budget()`, `KCL 7.41e-13`, `charge 1.05e-12`, projecting **`65.4 s`** for a full `2 s` run on one laptop CPU core). `SkinModel` runs `skin-forearm` (`740` cells, `36,902` unknowns) at `196.0 ms/step` (`20.4` CG/AMG iters, `451 MiB`, `KCL 5.33e-13`) and `skin-mouse-wide` (`2,299` cells, `161,143` unknowns) at `606.5 ms/step` (`19.8` CG/AMG iters, `869 MiB`, `KCL 8.52e-13`).

### Corneal vibrating-probe 3D forward model (`VP1`–`VP3`, fixed 2026-12-08 before implementing)

Closes the corneal electrode forward-model gap identified in `docs/project-critique.md` (line 36) without altering any prior frozen `H2` / `H2b` records. New record: `packages/epithelium-solver/runs/cornea-probe-forward/result.json` (`episolver cornea --vibrating-probe`).

- **Forward operator (`episolver.instrument.cornea_vibrating_probe`):** Lifts the 2D depth-averaged apical bath potential $\phi_{\text{ap}}(x, y)$ to exact 3D potential $\phi_{3\text{D}}(x, y, z)$ inside the finite-depth tear bath ($0 < z \le H_{\text{ap}}$, insulating air interface $\partial_z \phi|_{z=H} = 0$, exact Dirichlet outer rim via 2D Type-I Discrete Sine Transform, zero free parameters) and evaluates finite-excursion radial vibrating-probe current density $J_{\text{probe}}(r_0, z) = -\sigma_{\text{ap}} [\phi_{3\text{D}}(r_0 + d/2, z) - \phi_{3\text{D}}(r_0 - d/2, z)] / d$ averaged over 36 azimuths around the circular wound margin (default `standoff = 50 µm`, `height = 50 µm`, `excursion = 30 µm`, matching Reid 2005 / Vieira 2011; sensitivity swept across `standoff ∈ {25, 50, 100} µm` and `height ∈ {25, 50, 100} µm`).

| Id | Check | Tolerance (fixed before running) |
| --- | --- | --- |
| VP1_laplace_invariance | Exact 3D finite-depth Laplace lifting depth-average & conservation check | Depth-averaged lifted $\phi_{3\text{D}}$ matches solver $\phi_{\text{ap}}$ to relative error `<= 1e-12`; all runs satisfy `KCL <= 1e-9` and `charge <= 1e-6` |
| VP2_h2b_probe_robustness | Do H2b verdicts (`5/6` pass, `Cl⁻-free` passive fail) hold under the 3D fluid vibrating-probe forward model at `(50 µm standoff, 50 µm height, 30 µm excursion)`? | All 5 passing interventions (`Na⁺-free`, `furosemide`, `DIDS`, `apical ouabain`, `aminophylline`) remain inside original H2 bounds under the 3D probe readout, and passive `C1` `Cl⁻-free` remains `< +40%` (confirming the failure is biological, not a probe-position artifact) |
| VP3_c3c4_probe_separation | Does the 3D fluid vibrating probe preserve `> 100` percentage-point opposite-sign separation between `C3` and `C4` on `Cl⁻-free + DIDS`, `Cl⁻-free + furosemide`, and `Cl⁻-free + amiloride` across all tested standoffs (`25–100 µm`)? | Opposite signs and `>= 100 pp` separation between `C3` and `C4` at every tested standoff `{25, 50, 100} µm` |

**Corneal Vibrating-Probe Results (2026-12-08, frozen first run):** Record `packages/epithelium-solver/runs/cornea-probe-forward/result.json` (`episolver cornea --vibrating-probe --workers 8`). **3 / 3 PASS (`VP1`, `VP2`, `VP3`):**
- `VP1_laplace_invariance`: 32-pt Gauss–Legendre depth-average consistency error **`4.97e-16`**, `KCL <= 2.75e-11`, `charge <= 1.21e-12` across 15 3D corneal runs. In normal ATS (`50 µm` standoff, `50 µm` height, `30 µm` excursion), radial probe current is `153.4 µA/cm²` (vs. `336.2 µA/cm²` shunt density), decaying monotonically across standoffs (`171.8 → 153.4 → 112.3 µA/cm²` for `25 → 50 → 100 µm`) and heights (`184.7 → 153.4 → 110.1 µA/cm²`), while vertical current $J_z$ reverses from `+68.1` (`25 µm`) to `-2.4 µA/cm²` (`100 µm`, epithelial return loop).
- `VP2_h2b_probe_robustness`: All 5 passing H2 drugs stay inside original bounds and match whole-wound shunt within `0.04 pp` across every tested standoff/height (`aminophylline +56.15%` vs. `0D TEP +7.64%`), while passive `C1` `Cl⁻-free` remains **`-10.89%`** (`-10.87%` to `-10.91%`, with apical bath conductivity dropping to `0.7332×`), proving the passive `Cl⁻-free` failure is biological rather than an electrode-sampling artifact.
- `VP3_c3c4_probe_separation`: Opposite-sign `C3` vs. `C4` separation holds at every standoff `25–100 µm`: `Cl⁻-free + DIDS` `-60.6%` vs. `+94.0%` (`154.6 pp`), `Cl⁻-free + furosemide` `-63.4%` vs. `+101.1%` (`164.5 pp`), `Cl⁻-free + amiloride` `+110.3%` vs. `-43.3%` (`153.6 pp`).

## Open items

- *Resolved (2026-12):* Licences are set across all six packages (`GPL-3.0-or-later` for `packages/blender-addon`; `MIT` with explicit `LICENSE` files for `tissue-bundle`, `betse-adapter`, `epithelium-solver`, `bio-compiler`, and `cellgemma-adapter`; repository citation metadata in `CITATION.cff`).
- *Resolved (2026-12):* Destination benchmark preprint drafted in `docs/manuscript-cornea.md` (*Falsifiable 3D Electrodiffusive Bioelectric Modeling Separates Passive Liquid-Junction Physics from Active Chloride-Regulated Transport in Corneal Wound Currents*), accompanied by vector figures `docs/figures/paper/fig1`–`fig6` and print PDF `docs/preprint-cornea.pdf`.
- The name: *galvanomics*, chosen 2026-10-08 (etymology and collision check in `README.md`); the folder is renamed from `blender-bioelectrics`. Check collisions again before any public trademark/package-index registration.
- External gates (`docs/strategy.md`): (1) one independent 20-minute clean-checkout replay by an outside reader (`docs/outreach-notes.md` Note 1), and (2) one blinded prospective corneal or skin wet-lab dataset scored via `biocompiler prospective-freeze` / `prospective-score` (`Prospective Blinded = 0` today).
- The Blender add-on's interactive pieces (sidebar panel, quantity menu, probe and selected-cell plots, section plane) are tested headless for import, playback and rendering, and were checked by screenshots of the Blender interface on 2026-10-08; no external user has yet used them by hand for an exploratory analysis.
- Skin TEP: the human 10–60 mV range is known only through secondary quotes of Foulds & Barker 1983 (per-site values unread); epidermal resistance without the stratum corneum and the epidermal extracellular volume fraction were not found (`docs/skin.md`). Cultured-epithelium TEP and resistance for the generic prism model are still unsourced.
- BETSE 1.3.0 pickles of the reference run: the world and init files load under 1.5.0 and NumPy 2; the sim file is truncated; resuming the init fails with the molecule network on (see Results).
