# bio-compiler

Layer 3–4 compiler, 3-valued metrology debugger, incremental provenance cache, and Phase 3
identifiability / optimal experiment planner for `galvanomics`.

## Architecture
- Strictly above `tissue-bundle` and `epithelium-solver` (zero PyTorch or Blender dependencies).
- Five MLIR-inspired typed Pydantic dialects (`ir.py`):
  `FeatureContract` → `InstrumentModel` → `MechanismSpec` → `TargetManifest` → `EvidenceRecord`.
- Conservative interval evaluation (`contracts.py`) returning `PASS`, `FAIL`, or `UNKNOWN`
  whenever calibration offsets or measurement bounds leave a clause unresolved.
- Content-addressed incremental replay cache (`cache.py`).
- Empirical workbook replays (`empirical.py`: Chen et al. 2024 Fig 4 saltation & cornea/skin
  benchmarks) with SHA-256 verification.
- Phase 3 Fisher identifiability and deadline-aware exact mutual-information planner (`planner.py`).
