# Reproducing Chen et al. 2024 Figure 4 from a Clean Checkout

An independent reviewer can verify `bio-compiler`'s SHA-256-checked empirical replay in under 30 seconds from a clean clone — without any private archive, Excel installation, or ML weights.

## 1. Download the Public Source Workbook

Download Supplementary Source Data for Figure 4 from Chen et al., *Nature* 628, 836–845 (2024):

```bash
curl -L -o fig4.xlsx \
  "https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-024-07310-6/MediaObjects/41586_2024_7310_MOESM6_ESM.xlsx"
```

Expected cryptographic digest:
```text
SHA-256: 76923cd31ad6a61484014e734264596dacd79a48f7db8ef1e7aed5f9fdea8ed8
```

## 2. Run the Single-Command Replay

From the repository root:

```bash
uv run --frozen --project packages/bio-compiler \
  biocompiler replay-chen2024 --source fig4.xlsx --out /tmp/chen2024-replay.json
```

## 3. Verify Exact Byte-for-Byte Match Against the Archived Record

```bash
diff -u packages/bio-compiler/runs/empirical-chen2024/result.json /tmp/chen2024-replay.json
```

### Expected Findings
- **Paired observations:** `158` paired rows across 6 experimental groups (`Ctrl_untreated`, `Ctrl_scrambled`, `Ctrl_ASO14`, `TS_untreated`, `TS_scrambled`, `TS_ASO14`).
- **Post-exposure one-way ANOVAs (`df = 3, 125`):**
  - Jump frequency (`Fig. 4d`): **`F = 14.027477`** (matches published `14.03` to printed precision).
  - Mean jump length (`Fig. 4e`): **`F = 5.648014`** (matches published `5.648` to printed precision).
- **Caption vs. workbook count discrepancy:** `TS_scrambled` contains **`35`** paired workbook rows whereas the published Figure 4 caption states **`37`** cells (`count_matches_caption: false`; both counts are preserved explicitly).
- **Explicit non-identifiables recorded:** donor/batch membership and the fraction of non-migrating cells are absent from the public workbook and listed under `unavailable` rather than imputed.

## 4. Run the Test Suite Against Your Downloaded Workbook

```bash
CHEN2024_XLSX=$PWD/fig4.xlsx uv run --frozen --project packages/bio-compiler pytest tests/test_empirical.py -v
```
