# galvanomics: CellGemma transcriptional perturbation priors

Written 2026-12-01, when Google DeepMind released CellGemma (`google/cellgemma-e4b`, Apache 2.0) and `packages/cellgemma-adapter` was added as a strictly decoupled upstream package.

## What CellGemma is—and what it is not

- **What it is.** A non-conversational biological foundation model built on Gemma 4 E4B (8B total parameters with per-layer embeddings, 4.5B effective parameters, 15.61 GB in `bfloat16`), extending the tokenizer with ~20,000 dedicated human protein-coding gene symbols (`vocab_size: 282,240`). Pre-trained on CZ CELLxGENE, Human Cell Atlas, scBaseCount and WikiCrow, then fine-tuned across 10 public perturbation datasets spanning small molecules (`tahoe`, `sciplex`, `emeraldbay`, `l1000`), CRISPR screens (`norman`, `hepg2`, `jurkat`, `k562`, `rpe1`, `vcc`), and cytokines/clinical cohorts (`parse`, `dong`, `tisch`). Verified at source in `google/cellgemma-e4b` (`README.md`, `config.json`, 2026-12-01) **V**.
- **Two-stage structure.**
  1. **Stage 1 (`CellGemma`):** Takes a fixed prompt (`PREAMBLE`, perturbation description, `Source:` top-1,000 expressed genes, `Mean Global prediction:` top-1,000 genes) and outputs a ranked list of residual differentially expressed genes (`+GENE` / `-GENE`).
  2. **Stage 2 (`ExpressionDecoder`):** Lightweight dataset-specific MLP (`decoders/<dataset>/model.safetensors`) mapping Stage 1 ranks + baseline expression into continuous predicted expression and log-fold change (LFC). **Decoders do not transfer across assays with different normalization** (model card, Best Practices #5) **V**.
- **What it is not.** CellGemma predicts **transcriptional (mRNA) shifts** over hours–days, not acute ion-channel pore block, membrane voltage, extracellular potential, tight-junction polarity, or mouse skin wound fields at 2 s. It does not touch or supersede any Phase 1–2 electrophysiology verdict (`H1`, `R1`–`R4`, `K1`–`K5`, `L1`–`L6`).

## Four epistemic boundaries enforced in code

1. **Zero solver coupling.** `tissue-bundle`, `epithelium-solver`, `betse-adapter`, and `blender-addon` never import `cellgemma-adapter`, PyTorch, or `transformers`. The bridge emits frozen, SHA-256-hashed `SkinRunConfig` YAML files and optionally runs `episolver skin-sim` in a subprocess.
2. **No uncalibrated Stage 2 claims.** Out-of-distribution baselines—such as Human Protein Atlas (HPA) `Basal keratinocytes` and `Suprabasal keratinocytes` (`rna_single_cell_type.tsv.zip`, CC BY-SA 3.0) or custom CELLxGENE CSVs—default to **Stage 1 rank-only mode** (`mode: stage1_rank_only`). Matched Stage 2 LFCs (`mode: stage2_matched`) are produced only when the baseline comes from a matched dataset in `controls_sample.json` (`tahoe` epithelial cell `68` and `k562`—the two datasets bundled in `google/cellgemma-e4b/controls_sample.json`; `decoders/rpe1/` weights are also verified in `G3` for users supplying external Nadig/Replogle RPE1 controls).
3. **mRNA $\neq$ functional conductance.** As already established in `docs/nanoscope.md`, human keratinocytes express `KCNC4` (Kv3.4) and Nav1.5–1.7 mRNA without measurable native voltage-gated currents (Manaves 2004), and `SLC12A2` (NKCC1) and `CFTR` are absent in human epidermis. `panel.py` tags every curated gene with its evidence class (`verified_current`, `structural`, `protein_only`, `mrna_only`, `absent_human_epidermis`, `marker`), and `bridge.py` blocks `mrna_only` and `absent_human_epidermis` genes from scenario emission by default.
4. **Sensitivity brackets, not point constants.** When `emit-scenarios` translates reproducible transcriptional hits (default replicate hit rate $\ge 0.6$) into `SkinRunConfig` overrides, it always emits a three-tier sensitivity envelope (`conservative`, `nominal`, `strong`) tagged `source_kind: cellgemma_prior_unverified`.

## Top-1,000 `Source:` truncation caveat

CellGemma's input sentence `Source:` includes only the **top 1,000 expressed genes**. Ion channels in keratinocytes are low-copy-number molecules (`docs/nanoscope.md`: ~2 ENaC/$\mu\text{m}^2$, ~1 TWIK-1 per 60 $\mu\text{m}^2$). Many bioelectric genes therefore sit below rank 1,000 in `Source:` even when expressed (though they remain in the 282K output vocabulary and `kg_sentences.json`). Check **G5** measures this visibility explicitly before any biological conclusion is drawn.

## Pre-registered Phase 0 checks (`G1`–`G6`)

Fixed 2026-12-01, before running `google/cellgemma-e4b`. Records live in `packages/cellgemma-adapter/runs/phase0/result.json`.

| Id | Check | Scope | Tolerance / Rule |
| --- | --- | --- | --- |
| G1 | Prompt & parser fidelity: verbatim preamble, single `<bos>` under `add_special_tokens=False`, exact `+GENE`/`-GENE` rank preservation | offline or metadata | exact |
| G2 | Bioelectric panel coverage: single whole-gene tokens in `tokenizer.json`, entries in `kg_sentences.json`, coverage in `tahoe`, `rpe1`, `parse`, `l1000` decoders | metadata (~100 MB) | $\ge 90\%$ single-gene tokens and $\ge 90\%$ coverage in `tahoe` and `parse` |
| G3 | `ExpressionDecoder` invariants: zero residual returns baseline; all reconstructed expressions finite and $\ge 0$ on synthetic and pretrained (`rpe1`, `tahoe`) weights | offline + metadata | exact non-negativity ($\ge -10^{-6}$), finite outputs |
| G4 | Determinism & replicate stability: repeated greedy (`temperature=0.0`) draw with same seed is bit-identical; stochastic (`temperature=0.7`) top-50 pairwise Jaccard reported | live (`--live`) | exact greedy match; stochastic stability reported |
| G5 | Top-1,000 `Source:` visibility / dropout diagnostic across HPA basal & suprabasal keratinocytes and `rpe1`/`tahoe` controls | metadata + HPA | reported, not gated |
| G6 | Positive-control biological sanity check: canonical interferon-stimulated genes (`STAT1`, `ISG15`, `GBP1`, `IRF1`, `B2M`, etc.) under `IFNG` + `SCNN1A` knockdown readout | live (`--live`) | reported |

## Phase 0 results (2026-12-01, Apple M4 Max MPS `bfloat16`)

Record: `packages/cellgemma-adapter/runs/phase0/result.json` (`google/cellgemma-e4b` rev `6212145e0131d3744171739ea5232afc6aaa7c76`). Machine-checked, not human-confirmed.

| Id | Verdict | Measured |
| --- | --- | --- |
| G1 | pass | exact prompt sections, single `<bos>` (`id=2`), exact `+GENE`/`-GENE` rank preservation |
| G2 | pass | **47/47 (100%)** curated panel genes are single whole-gene tokens in `tokenizer.json` and present in `kg_sentences.json`; decoder coverage: `tahoe` 47/47 (100%), `parse` 45/47 (95.7%), `rpe1` 43/47 (91.5%), `l1000` 40/47 (85.1%) |
| G3 | pass | synthetic zero-identity & non-negativity exact; pretrained `tahoe`, `k562`, `rpe1`, `parse` decoders (`input_dim=12`, `hidden_dims=[32, 32, 32]`) load cleanly with min reconstructed expression $\ge 0.0$ |
| G4 | pass | exact greedy repeat (`temperature=0.0`, 128 up / 126 down) on MPS `bfloat16`; 3-replicate stochastic (`temperature=0.7`) top-50 pairwise Jaccard = **0.499** (~25 s/draw) |
| G5 | reported | HPA `basal keratinocytes`: **10/47** in top-1,000 `Source:` (34 expressed below 1,000, 3 zero); HPA `suprabasal keratinocytes`: **12/47** in top-1,000 (32 below 1,000, 3 zero). Pumps (`ATP1A1` rank 407→784), connexins (`GJA1`, `GJB2` enter top-1,000 suprabasally) and tight junctions (`CLDN1`, `CLDN4`) enter `Source:`, while low-copy ion channels (`SCNN1A` 7,177→3,185; `ANO1` 6,607→4,190; `TRPV3` ~6,600; `KCNK1` 1,303→1,750) sit below rank 1,000 |
| G6 | reported | On epithelial `tahoe[68]`, `SCNN1A` knockdown reproducibly downregulates `TJP1` (ZO-1, rank 5.5, LFC −0.213, 2/2) and `EGFR` (rank 13.0, LFC −0.269, 2/2). Mixing `IFNG` cytokine with `tahoe`'s small-molecule mean-shift produced `ifng_up_isgs: []` (modality mismatch) |

### Live screen & bridge findings (2026-12-01)

- **Matched epithelial pharmacology (`runs/screen-tahoe-epithelial/summary.md`):** On `tahoe[68]` (`stage2_matched`, 6 compounds × 2 replicates), top-50 Jaccard is **0.50–0.60**. Reproducible hits are modest structural/pump shifts (`CLDN1` LFC −0.051 under 1 mM amiloride; `TJP1` −0.093 under 10 µM benzamil; `ATP1B1` −0.131 under forskolin and −0.196 under Ani9; `SLC12A2` under Ani9 auto-flagged `absent_human_epidermis`). No low-copy ion channels (`SCNN1A/B/G`, `ANO1`, `TRPV3`, `KCNK1`) appeared in residual DEGs. Running all 4 eligible scenarios through `episolver skin-sim` (`strong` $\gamma = 1.0$ tier) shifts intact forearm battery (`22.57 mV`) by only **−0.07 to −1.06 mV** and near-wound field (`−64.34 mV/mm`) by **+0.16 to +0.31 mV/mm (< 0.5%)**.
- **Matched K562 CRISPR channel screen (`runs/screen-k562-channels/summary.md`):** Across all 7 single/dual knockdowns (`SCNN1A`, `ANO1`, `TRPV3`, `GJA1`, `ATP1A1`, `CLDN1`, `SCNN1A+TRPV3`; `stage2_matched`, 2 replicates each), **zero** reproducible ($\ge 0.6$ rate) bioelectric compensation hits appeared (`|LFC| <= 0.017` on all single-replicate hits), consistent with K562's non-epithelial background.
- **Full OOD HPA keratinocyte wound screen (`runs/screen-keratinocyte-wound/summary.md`, 2 strata × 16 perturbations × 2 replicates = 64 draws, `stage1_rank_only`):**
  - Replicate stability is 2.5–3× lower than matched `tahoe[68]`: mean top-50 Jaccard is **0.219** (cytokines), **0.182** (drugs), and **0.187** (CRISPR KOs).
  - All 18/32 pairs with reproducible (`2/2`) `episolver`-mapped hits were exclusively `'down'`—predominantly high-abundance `Source:` genes (`ATP1B3` in basal; `CLDN4`, `CLDN1`, `GJA1` in suprabasal), indicating a systematic downregulation bias when `Mean Global prediction:` is zero-shifted on OOD cells—plus PBMC/lymphocyte bleed-through (`CD52`, `GZMA`, `CD2`) under `IFNG` (`runs/screen-keratinocyte-pilot/summary.md`).
  - Two verified-channel hits did recur `2/2` in suprabasal keratinocytes: `ko-TRPV3` (`TRPV3` + `CLDN4` down) and `drug-pge2-10uM` (`SCNN1A` + `GJA1` down—opposite in sign to Nuccitelli 2008's `+82%` wound-field rise under PGE$_2$).
  - Bridging 8 representative basal/suprabasal scenarios (`nominal` $0.67\times$ tier) into forearm `episolver skin-sim` (`data/work/keratinocyte-bridge/bridge.json`; emitted `.tbundle` passed `tissuebundle validate`) separates the five biophysical levers: `tight_junction_ohm_cm2` $0.67\times$ cuts intact battery by **−6.0 to −6.5 mV (−27 to −29%)** with smaller near-wound field drop (−3.6 to −6.6%); apical `NaLeak` + `gap_junctions` (`SCNN1A` + `GJA1`) cuts near-wound field by **−15.4% (+9.93 mV/mm)** and hyperpolarizes granular $V_{\text{mem}}$ by −4.7 mV; `base_na` (`TRPV3`) hyperpolarizes basal/spinous $V_{\text{mem}}$ by **−5.6 mV** while changing near-wound field by only −2.8%; `pump_alpha` (`ATP1B3`) changes battery and field by ~1%.

## Intended scientific uses

1. **Slow-timescale (hours–days) wound & drug screening** (`configs/screen-keratinocyte-wound.yaml`): surface candidate transcriptional shifts across the curated channel/pump/connexin/claudin panel under wound cytokines (`IL1B`, `TNF`, `EGF`, `TGFB1`, `IFNG`), topical skin-field compounds (amiloride, benzamil, PGE$_2$, forskolin, Ani9), and channel/junction CRISPR knockdowns in HPA basal and suprabasal keratinocytes (Stage 1 rank-only).
2. **Matched-decoder pharmacology & CRISPR compensation screens** (`configs/screen-tahoe-epithelial.yaml`, `configs/screen-k562-channels.yaml`): run skin-field small molecules on epithelial `tahoe[68]` (co-expressing `CDH1`, `EPCAM`, `SCNN1A`, `ANO1`, `GJA1`, `CLDN1`, `KCNK1`, `ATP1A1`) and single/dual channel knockdowns on `k562[0]` with matched Stage 2 `ExpressionDecoder` LFCs.
3. **Observable sensitivity bridge** (`emit-scenarios` / `run-bridge`): test whether CellGemma-proposed slow transcriptional shifts actually move measurable electrical observables (intact battery, wound field, resting $V_{\text{mem}}$) in `episolver`.
