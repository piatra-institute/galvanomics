# cellgemma-adapter

Decoupled, audited adapter for **CellGemma** (`google/cellgemma-e4b`, Apache 2.0) inside **galvanomics**.

## Scope and boundaries

- CellGemma predicts **transcriptional (mRNA) perturbation responses** over hours–days, not acute biophysical channel block, membrane voltage, or 3D extracellular wound fields.
- This package stays strictly upstream of `epithelium-solver`. Neither `tissue-bundle`, `epithelium-solver`, `betse-adapter`, nor `blender-addon` imports `cellgemma-adapter`, PyTorch, or `transformers`.
- Out-of-distribution baselines (such as Human Protein Atlas keratinocytes or custom CELLxGENE pseudobulk CSVs) default to **Stage 1 rank-only mode** (`+GENE` / `-GENE` residual ranks across replicates), respecting CellGemma's non-transferable Stage 2 `ExpressionDecoder` constraint.
- Emitted `SkinRunConfig` scenarios carry explicit sensitivity brackets, SHA-256 hashes, and `source_kind: cellgemma_prior_unverified` provenance; genes flagged `mrna_only` or `absent_human_epidermis` are excluded unless explicitly overridden.

See [`docs/cellgemma.md`](../../docs/cellgemma.md) for the pre-registered Phase 0 checks (`G1`–`G6`) and provenance rules.

## Commands

```bash
cd packages/cellgemma-adapter
uv sync
uv run pytest                                                 # offline unit + schema contract tests
uv run ruff check .
uv run cellgemma-adapter fetch-hpa                            # fetch HPA single-cell TSV (~16 MB)
uv run cellgemma-adapter audit --only G1 G2 G3 G5             # lightweight metadata + HPA checks
uv run cellgemma-adapter audit --live --device mps            # full Phase 0 audit (15.6 GB model)
uv run cellgemma-adapter screen configs/screen-tahoe-epithelial.yaml --live --replicates 3
uv run cellgemma-adapter screen configs/screen-k562-channels.yaml --live --replicates 3
uv run cellgemma-adapter screen configs/screen-keratinocyte-wound.yaml --live --replicates 3
uv run cellgemma-adapter emit-scenarios runs/screen-keratinocyte-wound/result.json
uv run cellgemma-adapter run-bridge data/work/scenarios/scenarios.json
```
