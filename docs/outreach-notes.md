# External Validation & Collaborator Outreach Templates

Concise, low-friction outreach notes matched to the two external gates in [docs/project-critique.md](project-critique.md): (1) a 20-minute clean-checkout outside replay of Chen et al. 2024 Fig. 4, and (2) one blinded prospective corneal or skin comparison.

---

## Note 1 — Outside Clean-Checkout Replay Request (Software & Scientific Usability Test)

**Subject:** Quick 20-minute reproducibility check on our bioelectric audit CLI (Chen et al. 2024 Fig. 4)

> Hi [Name],
>
> We built an open-source bioelectric tissue simulation & audit toolkit (`galvanomics`) and want one outside researcher to stress-test our clean-checkout reproduction flow before we ship a public benchmark release.
>
> Would you be willing to spend ~20 minutes starting from a fresh clone and running the single command in `docs/reproduce-chen2024.md` against Springer Nature's public Figure 4 workbook for Chen et al. 2024 (*Nature*)?
>
> Specifically, we want to know:
> 1. Whether the pinned `uv` command works out of the box on your machine,
> 2. How long it takes to reproduce both published ANOVAs (`F = 14.03` and `5.648`) and locate the `35 vs. 37` row/caption discrepancy in `TS_scrambled`,
> 3. Where the docs or CLI tripped you up (any friction is exactly what we want to fix).
>
> Repo + instructions: `docs/reproduce-chen2024.md`. Happy to return the favor on any code/paper review on your end.

---

## Note 2 — Corneal Electrophysiology / Vibrating-Probe Partner Outreach

**Subject:** Pre-registered 3D vs. 0D prediction test on the corneal `Cl⁻-free` wound current surge (`+137%`)

> Dear Prof. [Name],
>
> We have built a conservative 3D electrodiffusive model of the rat corneal epithelium calibrated strictly to intact normal corneal physiology (`30 mV` TEP, `35 mM [Cl⁻]i`, `50/50 Na⁺/Cl⁻`) with zero fitting to wound or drug measurements.
>
> Two findings from our retrospective benchmark against Reid et al. 2005 and Vieira et al. 2011 motivated this note:
> 1. Fixed-conductance 3D electrodiffusion reproduces `5 / 6` held-out perturbations (including `aminophylline`, where the 3D solver predicts `+55%` vs. `+7.6%` for a 0D proportional-TEP rule) and both Vieira 2011 ion-specific flux tests, **but fails Reid's `+137%` `Cl⁻-free` surge (`-11%`)** even under a 3D fluid vibrating-probe forward model—ruling out passive liquid-junction explanations.
> 2. Two external-`[Cl⁻]_ap`-gated mechanisms both clear `6 / 6` published drugs with zero collateral shift: apical `Cl⁻`/NKCC1 recruitment (`C3`, `3.25×`) and Collier & Snyder 2009 ENaC `Cl⁻` self-inhibition relief (`C4`, `7.08×`). They split with **>150 percentage-point opposite signs** under `Cl⁻-free + DIDS`/`furosemide` (`-60%` vs. `+93–100%`) vs. `Cl⁻-free + amiloride` (`+109%` vs. `-43%`), and are separated three ways in a single unwounded assay by intact corneal `O₂`/ATP respirometry (`-6.8%` vs. `+20.2%` vs. `+59.8%`, `1.576 / 1.585 bits`).
>
> Rather than claiming retrospective fits as validation, we want to run **one blinded prospective test** where we freeze and SHA-256-hash both our 3D model and a 0D intact-TEP comparator using only your baseline bath/probe parameters *before* seeing any treated-arm numbers (or score against an already-collected unpublished control/perturbation dataset held blind on your side).
>
> Attached/linked: our 1-page partner brief (`docs/partner-protocols.md`, Brief 1) and blinded scoring contract (`docs/cornea-prospective-protocol.md`). Even a clean falsification of all three models is a publishable, actionable outcome for us. Would you be open to a 15-minute call?

---

## Note 3 — Skin Wound Electrophysiology / BFI Partner Outreach

**Subject:** Opposite-sign test separating limited amiloride penetration from an amiloride-insensitive skin battery

> Dear Prof. [Name],
>
> Using a 3D stratified polyhedral model of mouse skin with a `320 × 700 µm` Kelvin-probe (BFI) forward operator, we reproduced Nuccitelli et al. 2008's setup and found that full ENaC block predicts a `97%` reduction across all wound widths (`40–800 µm`) vs. the measured `64 ± 7%`, while wound-edge `Cl⁻` channels fail to account for the residual `36%`.
>
> Two surviving hypotheses—limited topical penetration (`~177 µm`, Rival A) vs. a `7.4%` amiloride-insensitive apical cation battery above SG2 tight junctions (Rival C)—separate with **opposite sign** even at `320 × 700 µm` BFI resolution:
> - **Far band (`200–400 µm`) under `1 mM` amiloride:** Rival A predicts a **rise** (`+165%` point / `+87%` BFI), while Rival C predicts a **drop** (`-60%` point / `-61%` BFI; `9.7 SD`).
> - **Unwounded intact skin battery (`> 300 µm`, no incision needed):** Rival A stays flat (`-1.8%`), while Rival C drops `-63%` (`2.6 SD`).
>
> Our 1-page protocol brief (`docs/partner-protocols.md`, Brief 2) outlines a minimal `n = 6` comparison. If your group has an active BFI or vibrating-probe rig—or archived unpublished amiloride spatial scans—we would love to freeze predictions blind and co-author the outcome either way.
