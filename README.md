# galvanomics

**galvanomics** is the institute's program for simulating, and checking against measurement, the electrical state of living tissue:
- the voltage across each cell's membrane;
- the potential in the fluid between cells;
- the electric fields that tissues generate, above all the field that appears when a tissue is wounded and that guides cells into the wound.

It builds tissues cell by cell, from cultured epithelial sheets to a stratified skin, predicts what an instrument would read, tests those predictions against measurements that were not used to make them, and asks which experiment would separate rival explanations. Blender is the lens. It shows a run at every scale, from a millimetre of tissue down to single ion-channel molecules, but it never produces a number.

A note on the name:
- **Etymology.** *Galvanomics* is Galvani plus *-omics*: the study of a tissue's whole electrical state, its *galvanome*.
- **Why Galvani, not Volta.** Galvani's 1791 frog experiments claimed that living tissue makes its own electricity. Volta answered that the electricity came from the two metals of the apparatus, and built the battery in pursuing it. Both were partly right: tissues do generate current, including the injury current at wounds that this program models. Galvani names the object; Volta's objection (is the signal the tissue's or the instrument's?) is the program's method.
- **Why *-omics*.** It was chosen for findability. The suffix usually names large-scale systematic measurement, which this program does not do yet; the name describes the aim, not the data.
- **Chosen 2026-10-08**, over *galvanome*, *kathodos* (Greek "the way down", Faraday's root of *cathode*), *histovolt* and *histotasis*.
- **Collisions.** None found on 2026-10-08: the name is free on PyPI, npm and GitHub, galvanomics.com is unregistered, and a web search found no use. Check again before any public use.
- **The old name.** The working name was `blender-bioelectrics`, which named the tool rather than the program.

## What this is

- **The question.** Can a computational model of a bioelectric tissue predict the measured electrical response to an intervention that was held out of fitting it? And when it cannot, which experiment would tell the remaining explanations apart?
- **Why it is hard.** Three quantities are easily confused and are measured by different instruments: membrane voltage (a dye or microelectrode, one cell), extracellular potential, and the electric field (a vibrating probe or field imager, through tissue and averaged over a probe). A coloured picture of membrane voltage says nothing about a wound field.
- **What is built:**
  - three solvers, with BETSE (the established bioelectric tissue simulator) as the reference and two solvers of our own built from BETSE's physics;
  - a data format any solver writes and Blender reads;
  - a Blender extension;
  - an audit record for every model, with tolerances written down before each run.
- **The tissue is general.** Skin is the first tissue because its wound fields have been measured; the same machinery takes cultured sheets, cornea, airway, or regeneration models.

A longer introduction, with the physics in five ideas, how a result is produced, and a glossary: [`docs/guide.md`](docs/guide.md).

## What it can do today

- **Run BETSE** reproducibly from a recorded seed, and export its wound simulation (`packages/betse-adapter`).
- **Simulate a polarized 3D epithelium** of hexagonal prisms between apical and basolateral baths (`packages/epithelium-solver`): ion-resolved GHK electrodiffusive tight junctions & wound shunts, `Na/K-ATPase`, `NKCC1`, electroneutral `KCC2`, verbatim BETSE voltage-gated channels (`Kir2p1`, `Nav1p3`, `Kv1p5`, `HCN2`) plus `CaV1p2_WT/TS`, exact thermodynamic ATP/dissipation accounting (`episolver.energetics`), finite-fuel synthetic cue senders (`episolver.sender`), and closed-loop saltatory migration with prespecified bioelectric-off null comparators (`episolver.phenotype`).
- **Simulate stratified 3D skin & benchmark 3D scaling** (`episolver skin-sim`, `episolver skin-rivals --rival-c`, `episolver benchmark`): human forearm and mouse anatomy with polyhedral cells, 14-sided Kelvin granular cells, SG2 tight junctions, dermal papillae, V-shaped incision, `SkinModel.energy_budget()` Layer 0 energetics, the 320 × 700 µm Kelvin BFI forward operator (`episolver.instrument`), and isolated-process `100 → 10,000`-cell scaling benchmarks (`β = 0.95`, `326.8 ms/step` / `570 MiB` RSS at `10,000` cells on Apple M4 Max).
- **Compile, verify, and plan experiments** (`packages/bio-compiler`, zero PyTorch/Blender deps):
  - `biocompiler compile <program.yaml>` — declarative YAML program compiler enforcing dialect lowering, content-addressed `IncrementalDAG` caching, 3-valued (`PASS / FAIL / UNKNOWN`) conservative interval contracts, and nearest verified wet-lab benchmarks;
  - `biocompiler lookup <term>` — queryable provenance-verdicted biophysical parameter & benchmark registry (`V`/`P`/`U`);
  - `biocompiler replay-chen2024`, `replay-chen2024-fig3`, `replay-cole2019-cv` — SHA-256-verified public empirical replays & 3-valued contract audits across Chen et al. 2024 Fig. 4 (`158` pairs), Chen et al. 2024 Fig. 3f/3b (`60` patch-clamped human cortical organoid neurons + `110` Fura-2 traces), and Cole et al. 2019 Table S1 (`140` multi-day CFPS reactions; `docs/reproduce-chen2024.md`);
  - `biocompiler prospective-freeze` / `prospective-score` — SHA-256-sealed pre-unblinding corneal prediction manifests and tamper-checked prospective scorecards (`docs/cornea-prospective-protocol.md`);
  - `biocompiler phase3-cornea`, `phase3-cornea-rivals`, `phase3-metrology`, `rehearse`, `memory` — frozen Fisher identifiability, mutual-information discriminating-experiment ranking, and in-silico assembloid/memory rehearsals (with `--overwrite` guard protecting frozen archives).
- **Screen transcriptional priors optionally upstream** (`packages/cellgemma-adapter`): local `google/cellgemma-e4b` audit (`G1`–`G6`) and sensitivity-bracketed `episolver` skin bridge tagged `cellgemma_prior_unverified`.
- **Inspect every scale in Blender & offline HTML debugger:**
  - `packages/blender-addon` (`bioelectric_playback`): 3D voltage, bath fields, channel/ion glyphs, section planes, and molecular PDB nanoscope;
  - `docs/dashboard.html`: self-contained 6-tab offline debugger with separated audit/benchmark/rehearsal denominators, interactive 3-valued contract slider, and 5 embedded Blender renders (`open docs/dashboard.html`).

## What it has found so far

Every result below distinguishes **software/numerical audits**, **retrospective benchmarks against published wet-lab measurements**, and **in-silico rehearsals / experimental design tests** (`docs/project-critique.md`). No new prospective wet-lab experiment has been run yet.

- **Software & numerical audits (`41/46`):**
  - **BETSE's 2D tissue cannot carry the measurable wound field** (`runs/wound-default/`): it lacks apical–basolateral polarity and a short-circuitable transepithelial battery.
  - **All custom 3D solvers conserve KCL ($\le 10^{-9}$) and charge ($\le 10^{-6}$)**, satisfy exact steady-state First Law power balances (`< 0.1%`) and closed finite-pool free-energy dissipation (`< 0.2%`, `EN1`–`EN3`), and pass exact 3D finite-depth Laplace vibrating-probe invariance (`4.97e-16`, `VP1`–`VP3`).
  - **Laptop-scale 3D throughput (`SC1`–`SC2`, `runs/scaling-benchmark/`):** `Epithelium` scales near-linearly (`β = 0.95`, `R² = 0.975`) from `100` to `10,000` cells (`326.8 ms/step`, `570 MiB` RSS, `KCL 7.4e-13`, projecting `65.4 s` for a `2 s` run on one M4 Max core); 3D polyhedral `SkinModel` shows mesh-independent CG/AMG convergence (`20.4` iters on `36.9k` DOFs vs `19.8` iters on `161.1k` DOFs).
- **Retrospective comparisons against published wet-lab data (`13/19`):**
  - **Skin amiloride prediction failed (`H1`, `runs/skin-amiloride/`) and Rival A vs. Rival C (`runs/skin-rivals-c/`):** full sodium-channel block predicts `97.15%` wound-field reduction (`96.94–97.14%` across five wound widths `40–800 µm` under the `320 × 700 µm` BFI forward model) against Nuccitelli 2008's `64 ± 7%`. Wound-edge Cl⁻ currents fail (`Rival B/B2`). Two mechanisms survive: limited penetration (`Rival A`, `d* ≈ 177 µm`) and a `7.42%` amiloride-insensitive apical cation battery (`Rival C`, uniform access; nonlinear GHK saturation lets `7.4%` conductance hold `36%` of the wound field!). They split with opposite sign at `200–400 µm` (`I3`: **`+164.8%`** vs **`-59.6%`**, `9.66 SD`, `1.000 bit`; even on the `320 × 700 µm` BFI probe: **`+87.2%`** vs **`-60.8%`**) and on unwounded intact battery (`I5`: `-1.8%` vs **`-62.7%`**, `2.62 SD`, `0.670 bits`; `docs/discriminating-experiment.md`, `docs/partner-protocols.md`).
  - **Rat cornea held-out multi-drug & Vieira 2011 flux study (`H2` `7/8`, `H2b` `5/6`):** calibrated strictly to intact normal cornea (`30 mV` TEP, `35 mM [Cl⁻]i`, `50/50 Na⁺/Cl⁻`), the fixed-conductance 3D GHK model passes `5/6` Reid 2005 / Vieira 2011 interventions (`Na⁺-free`, `furosemide`, `DIDS`, `apical ouabain`, `aminophylline`) and both untouched Vieira 2011 ion-specific wound-flux tests (inward `Cl⁻` carrying `52.6%` of wound current; `K⁺` reversing in `20 mM K⁺`). A post-hoc 0D intact-TEP comparator clears `4/6` on `H2`, with **`aminophylline` (`+56.2%` vs `+7.6%` 0D TEP)** plus ion-specific wound fluxes isolating what the 3D wound solver adds (`docs/project-critique.md`). Passive physics fails `Cl⁻-free` (`-10.9%` vs `+137%`), ruling out liquid-junction explanations; follow-up 3-way rival analysis (`runs/phase3-cornea-c3c4/`) shows external-`[Cl⁻]_ap`-gated `Cl⁻/NKCC1` (`C3`, `3.25×`) and Collier & Snyder 2009 ENaC disinhibition (`C4`, `7.08×`) both pass `6/6` jointly and are separated in one assay by **sheet ATP/O₂ respirometry (`1.576 / 1.585 bits`: `-6.8%` vs `+20.2%` vs `+59.8%`)** (`docs/cornea-discriminating-experiment.md`).
  - **Three public empirical replays (`runs/empirical-chen2024/`, `empirical-chen2024-fig3/`, `empirical-cole2019-cv/`):** reproduce Chen et al. 2024 Fig. 4 ANOVAs (`F(3,125) = 14.03` & `5.648`, flagging a `35 vs. 37` row-count mismatch), Chen et al. 2024 Fig. 3f $\text{Ca}_{\text{V}}1.2$ inactivation ANOVA (`F(3,56) = 25.34`, plus `+0.0127` Fura-2 aggregation non-commutativity and `UNKNOWN` cross-assay cell linkage), and Cole et al. 2019 Table S1 multi-day CFPS within-day vs. unidentifiable cross-day CVs (`docs/reproduce-chen2024.md`).
  - **CellGemma audit (`runs/phase0/`, `docs/cellgemma.md`):** `G1`–`G4` pass (`47/47` token coverage), while `G5` reveals only `10–12 / 47` bioelectric genes enter CellGemma's top-1,000 `Source:` prompt in HPA keratinocytes; matched epithelial drug scenarios move skin wound fields by `< 0.5%`.
- **In-silico identifiability, metrology & dynamical rehearsals *(not wet-lab proof)*:**
  - **Phase 3 identifiability & metrology (`runs/phase3-cornea/`, `phase3-cornea-d5/`, `phase3-metrology/`):** drug curves alone are unidentifiable (`631%` CRLB SD); identical `30 mV` corneas hide a `2.25×` ATP spread invisible to `19 mV` FLIM (`0.025 bits`) yet resolved by ATP respirometry (`1.581 bits`); steady-state pump homeostasis hides `pump_alpha` until `[Na⁺]i` is added (`D5`: cond `6.65`, `7.78%` max noisy recovery error).
  - **Assembloid & bioelectric memory rehearsals (`runs/assembloid-rehearsal/`, `runs/bioelectric-memory/`):** demonstrates electroneutral KCC2 `[Cl⁻]i` extrusion (`30.9 → 5.7 mM`), mirror-symmetric synthetic senders, 3-valued contract catching a `-1.69 mV` flank shift masked by `19 mV` FLIM, and verbatim BETSE `Kir2p1 + Nav1p3 + GapJunctionGate` persistent 3D bioelectric pattern memory (`+61.79 mV` retained `4 s` after cue shutoff vs `-0.02 mV` passive collapse, erasable by transient `Nav1p3` block, read by closed-loop `CaV1p2_WT/TS` saltatory migration).

**Status, 2026-12-08:** Six packages built and verified (`tissue-bundle`, `betse-adapter`, `epithelium-solver`, `blender-addon`, `cellgemma-adapter`, `bio-compiler`). All failed pre-registered checks remain recorded honestly alongside passing checks; the next external scientific milestone is one prospectively frozen, independently scored corneal comparison against a simple proportional-TEP comparator (`docs/project-critique.md`).

## The position

The project began (2026-09-26) by asking whether a Blender plugin for membrane voltage could go beyond visuals. It can, but only if the three observables above stay distinct and every prediction is stated in what an instrument reads. An animation of regeneration is not evidence that regeneration has been explained.

What survives is narrower and testable: audit an established simulator, build the minimal solvers it cannot replace, fit to baseline measurements only, and predict interventions held out of fitting. **The distinctive contribution is meant to be the inverse problem and the discriminating experiment: which intervention would make rival mechanisms disagree, and by how much, given the instrument's precision.** The direction (an audited, sourced tool first; a product only after it proves useful) is in [`docs/strategy.md`](docs/strategy.md).

## The fork

| Track | Needs | Status |
| --- | --- | --- |
| **Computational**: solvers, audits, run bundles, Blender viewer and nanoscope, held-out predictions, discriminating-experiment design | public software, a laptop | under way; specified by `docs/plan.md` and `docs/architecture.md` |
| **Experimental**: a wound assay with field and migration measurements, ideally at point resolution (vibrating probe), with preregistered interventions | a laboratory with a vibrating probe or field imager, independent replicates | **blocked**, deliberately: a named experimental partner is the hard gate. `docs/discriminating-experiment.md` is written for that partner |

Everything in the first row stands alone and is worth having if the second never happens.

## Layout

| Path | What it is |
| --- | --- |
| `docs/guide.md` | Start here: the physics in five ideas, the pieces and how a result is produced, what is verified, tuned or assumed, how to look at a run in Blender, a glossary |
| `docs/strategy.md` | The question, the thesis, the direction (tool first), what is already the field's, what the project refuses |
| `docs/plan.md` | The ledger: Phase 0's verified and failed claims, every audit with tolerances fixed before running and its results, held-out predictions, open items |
| `docs/architecture.md` | The packages, the run-bundle contract, dependency direction, artifact policy, compute, commands |
| `docs/epithelium.md` | The polarized-epithelium model: geometry, network, BETSE ports, parameters and their sources |
| `docs/skin.md` | The skin model: forearm and mouse anatomy with sourced dimensions and verdicts, membranes, tight junctions, the 3D extracellular space, chloride, the amiloride measurement, what the model cannot say yet |
| `docs/nanoscope.md` | The molecular view: which voltage-gated channel and why, single-channel conductances, the structures drawn, how counts are derived |
| `docs/discriminating-experiment.md` | The amiloride puzzle: explanations examined, the prediction that would test limited drug access, what the field imager can see, recommended experiments |
| `docs/wound-width.md` | Scale-bar estimate for the Figure 6C amiloride example, with pixel calculation, uncertainty and limits |
| `docs/cornea.md` | Rat corneal epithelium multi-drug validation (H2, H2b), Phase 3 identifiability (D1–D5), and Rival C1–C4 analyses |
| `docs/cornea-discriminating-experiment.md` | Corneal Cl⁻-free (+137%) partner memo: 3-way rival discrimination (ATP respirometry & double-drug vibrating-probe protocols) |
| `docs/cornea-prospective-protocol.md` | Blinded prospective corneal validation contract (3D GHK vs. 0D proportional-TEP comparator, `biocompiler prospective-freeze/score` CLI) |
| `docs/manuscript-cornea.md` | Submission-ready corneal preprint manuscript keyed directly to frozen SHA-256 records and vector figures (`fig1`–`fig6`), compiled to `docs/preprint-cornea.pdf` via `scripts/build_preprint.py` |
| `docs/partner-protocols.md` | Three standalone 1-page wet-lab partner handoff briefs (cornea, skin Rival A vs. C, assembloid/synthetic-sender metrology) |
| `docs/outreach-notes.md` | Ready-to-send outreach notes for an outside Chen 2024 replay and corneal/skin wet-lab collaborators |
| `CITATION.cff` | Machine-readable software & primary-literature citation metadata |
| `scripts/verify_all.py` | One-command clean-checkout verification across all 6 packages (`166` automated tests), vector SVGs, and dashboard JS |
| `scripts/build_paper_figures.py` | Reproducible pure-Python vector SVG figure generator (`docs/figures/paper/` + SHA-256 `manifest.json`) |
| `scripts/build_preprint.py` | Pure-stdlib archival HTML & vector PDF preprint builder (`docs/preprint-cornea.{html,pdf}`) |
| `docs/assembloid-rehearsal.md` | Phase D Adamala–Levin–Pașca in-silico assembloid rehearsal (`AS1`–`AS6`) and honest `AS4` diagnosis |
| `docs/memory-rehearsal.md` | Track 1A–1B `Kir2p1 + Nav1p3` persistent bioelectric pattern memory (`MEM1`–`MEM4`) and closed-loop `CaV1p2` (`CL1`–`CL2`) |
| `docs/reproduce-chen2024.md` | Clean-checkout reproduction guide for Chen et al. 2024 Fig. 4 & Fig. 3 and Cole et al. 2019 Table S1 empirical audits |
| `docs/project-critique.md` | Independent maintainer review & action ledger (commit `913fbc6`) |
| `docs/dashboard.html` | Self-contained 6-tab offline interactive dashboard (`scripts/build_dashboard.py`) |
| `packages/tissue-bundle/` | The on-disk run-bundle format any solver writes and Blender reads |
| `packages/betse-adapter/` | Runs BETSE in-process with a recorded seed, exports bundles, audits it |
| `packages/epithelium-solver/` | The polarized-epithelium and skin solvers, bioenergetics, KCC2, synthetic sender, saltatory migration, and frozen `runs/*/result.json` records |
| `packages/blender-addon/` | The Blender 5.2 extension `bioelectric_playback`: playback of every bundle kind, skin views, the nanoscope, and the solvers launched from the panel |
| `packages/cellgemma-adapter/` | Optional, decoupled upstream `google/cellgemma-e4b` transcriptional audit & skin bridge |
| `packages/bio-compiler/` | Layer 3–4 declarative YAML compiler (`biocompiler compile`), parameter registry (`lookup`), 3-valued interval contracts, empirical replays, Phase 3 planner, and rehearsals |

Commands for building, testing and running everything: `docs/architecture.md`, "Running it".

## Destination

Tentative:
1. **An audit paper** on what BETSE's two-dimensional wound model can and cannot say about wound fields: the reproduction, the numerical checks and the observables distinction.
2. **A paper on the amiloride puzzle**, if an experimental partner runs the discriminating experiment: a held-out prediction, its failure, and the experiment that decided between the explanations, either way.

## Licence

- **Python packages** (`tissue-bundle`, `betse-adapter`, `epithelium-solver`, `bio-compiler`, `cellgemma-adapter`): MIT, `LICENSE`.
- **Blender extension** (`packages/blender-addon`): GPL-3.0-or-later, as Blender requires of extensions; `packages/blender-addon/LICENSE`.
- **Documentation and figures** (`docs/`): CC BY 4.0, `docs/LICENSE`.
- **Third-party material:** code ported from BETSE (BSD 2-clause) and meshes built from Protein Data Bank structures (CC0), listed in `THIRD_PARTY_NOTICES.md`.

Copyright 2026 Piatra Institute.

## Related work

- **BETSE**, the BioElectric Tissue Simulation Engine (Pietak & Levin, Front. Bioeng. Biotechnol. 4:55, 2016; https://gitlab.com/betse/betse): the reference simulator; our solvers port its physics.
- **Wound-field measurements**: Nuccitelli et al., Wound Repair Regen 16:432 (2008) and 19:645 (2011); Barker, Jaffe & Vanable, Am J Physiol 242:R358 (1982).
- **Corneal wound currents**: Reid et al., FASEB J 19:379 (2005); Vieira et al., PLoS One 6:e17411 (2011).
- **Blender front ends to simulators**: CellBlender with MCell (molecular reaction-diffusion); Molecular Nodes (protein structures in Blender).
