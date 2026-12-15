# Reproducing Public Empirical Audits from a Clean Checkout

An independent reviewer can verify `bio-compiler`'s SHA-256-checked empirical replays and three-valued (`PASS` / `FAIL` / `UNKNOWN`) contract evaluations in under 30 seconds from a clean clone — without any private archive, Excel installation, or ML weights.

---

## 1. Chen et al. 2024 Figure 4 — Saltatory Interneuron Migration (`MOESM6`)

Download Supplementary Source Data for Figure 4 from Chen et al., *Nature* 628, 818–825 (2024):

```bash
curl -L -o fig4.xlsx \
  "https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-024-07310-6/MediaObjects/41586_2024_7310_MOESM6_ESM.xlsx"
```

Expected cryptographic digest:
```text
SHA-256: 76923cd31ad6a61484014e734264596dacd79a48f7db8ef1e7aed5f9fdea8ed8
```

Run and verify exact byte-for-byte agreement with the committed record:

```bash
uv run --frozen --project packages/bio-compiler \
  biocompiler replay-chen2024 --source fig4.xlsx --out /tmp/chen2024-fig4-replay.json

diff -u packages/bio-compiler/runs/empirical-chen2024/result.json /tmp/chen2024-fig4-replay.json
```

### Expected Findings
- **Paired observations:** `158` paired rows across 6 experimental groups (`control_baseline`, `TS_baseline`, `control_scrambled`, `TS_scrambled`, `TS_ASO14`, `TS_ASO17`).
- **Post-exposure one-way ANOVAs (`df = 3, 125`):**
  - Jump frequency (`Fig. 4d`): **`F = 14.027477`** (matches published `14.03` to printed precision).
  - Mean jump length (`Fig. 4e`): **`F = 5.648014`** (matches published `5.648` to printed precision).
- **Caption vs. workbook count discrepancy:** `TS_scrambled` contains **`35`** paired workbook rows whereas the published Figure 4 caption states **`37`** cells (`count_matches_caption: false`; both counts preserved explicitly).

---

## 2. Chen et al. 2024 Figure 3 — $\text{Ca}_{\text{V}}1.2$ Patch Clamp & Fura-2 Optical Traces (`MOESM5`)

Download Supplementary Source Data for Figure 3 from the same open-access article (CC BY 4.0):

```bash
curl -L -o fig3.xlsx \
  "https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-024-07310-6/MediaObjects/41586_2024_7310_MOESM5_ESM.xlsx"
```

Expected cryptographic digest:
```text
SHA-256: 1aeeb79eb5ab6c478f430873a1bc3244b9ce5680f572753a3b861e2051d18560
```

Run and verify exact byte-for-byte agreement:

```bash
uv run --frozen --project packages/bio-compiler \
  biocompiler replay-chen2024-fig3 --source fig3.xlsx --out /tmp/chen2024-fig3-replay.json

diff -u packages/bio-compiler/runs/empirical-chen2024-fig3/result.json /tmp/chen2024-fig3-replay.json
```

### Expected Findings
- **Figure 3f whole-cell $\text{Ba}^{2+}$ current inactivation at `2 s` (`n = 60` patched human cortical organoid neurons):**
  - `control_scrambled` (`n = 14`): **`70.78%`**, `TS_scrambled` (`n = 22`): **`33.23%`**, `TS_ASO17` (`n = 14`): **`66.45%`**, `TS_ASO14` (`n = 10`): **`75.10%`**.
  - One-way ANOVA (`df = 3, 56`): **`F = 25.340596`** (matches published `25.34` to printed precision).
- **Figure 3b Fura-2 `340/380 nm` optical traces (`n = 110` cells: `55×74`, `31×68`, `24×88` frames):**
  - Demonstrates **order-of-operations non-commutativity**: normalizing each cell's post-peak residual before averaging vs. averaging traces before computing the residual diverges by **`+0.0127`** on `TS_ASO14` (`0.4640` vs. `0.4767`).
- **3-valued `FeatureContract` verdict:** All three within-assay $\text{Ca}_{\text{V}}1.2$ deficit and ASO rescue clauses evaluate to **`PASS`** under empirical SEM intervals, whereas cross-assay single-cell identity linkage across Figures `3b`, `3f`, and `4` evaluates honestly to **`UNKNOWN`** (`unavailable` in the published workbook).

---

## 3. Cole et al. 2019 Table S1 — Multi-Day Cell-Free Dispersion Contract (Bundled CSV)

From Cole et al., *ACS Synthetic Biology* 8, 2080–2091 (2019), DOI `10.1021/acssynbio.9b00178`, Supplementary Table S1 (upstream supplement PDF `SHA-256: b86566d27d4f3ac9d77fb27eab9ab87e56929f49384af048fb5774f22f77448d`), transcribed verbatim in `packages/bio-compiler/data/cole2019_table_s1_daily_cv.csv`:

```bash
uv run --frozen --project packages/bio-compiler \
  biocompiler replay-cole2019-cv --out /tmp/cole2019-cv-replay.json

diff -u packages/bio-compiler/runs/empirical-cole2019-cv/result.json /tmp/cole2019-cv-replay.json
```

### Expected Findings
- **Within-day CVs across 5 days:** `baseline_fresh` (`8` reactions/day, `40` total) averages **`7.08%`** (`3.3%–9.4%`); `acoustic_handling` (`20` reactions/day, `100` total) averages **`7.10%`** (`4.9%–9.2%`), compared against the study's `40.3%` intersite reagent-exchange CV.
- **3-valued `FeatureContract` verdict:** Within-day precision (`<= 10%`) and acoustic-vs-fresh parity (`+0.02 pp`, within `±3 pp`) evaluate to **`PASS`**, while pooled multi-day CV evaluates to **`UNKNOWN`** (`pooled_cv_across_days: null`) because day-level scale factors $\mu_d$ cancel inside daily CVs $\sigma_d / \mu_d$.

---

## 4. Run the Full Empirical Test Suite

```bash
CHEN2024_XLSX=$PWD/fig4.xlsx CHEN2024_FIG3_XLSX=$PWD/fig3.xlsx \
  uv run --frozen --project packages/bio-compiler pytest tests/test_empirical.py -v
```

*(Without external `.xlsx` downloads, offline synthetic workbook tests for both Fig. 3 and Fig. 4 plus the full Cole 2019 Table S1 contract test still execute automatically on every clean checkout.)*
