# CellGemma bioelectric screen: `screen-k562-channels`

- **Config SHA-256:** `f10d5a44afa002202719fa04b537dd65cb1a107d6191c716f6d7c28b02a9dc65`
- **Backend:** `cellgemma` (`google/cellgemma-e4b`, rev `6212145e0131d3744171739ea5232afc6aaa7c76`, device `mps`)
- **Epistemic tag:** `cellgemma_prior_unverified` (transcriptional mRNA prediction, not functional ion-channel conductance).

## hf:k562[0] × `ko-SCNN1A` (stage2_matched)
Replicates: 2 | top-50 Jaccard: 0.481 | elapsed: 49.1 s

_No curated bioelectric panel genes appeared in residual DEGs._

## hf:k562[0] × `ko-ANO1` (stage2_matched)
Replicates: 2 | top-50 Jaccard: 0.227 | elapsed: 47.0 s

| Gene | Category | Target | Evidence | Dir | Up/Down rate | Rank | LFC | Warnings |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `SCN9A` | na_channel | Nav1p3 | mrna_only | up | 0.50 / 0.00 | 55.0 | +0.017 | mrna_only_no_native_current_in_human_keratinocytes |
| `ANO1` | cl_channel | ClLeak | verified_current | down | 0.00 / 0.50 | 86.0 | +0.001 |  |

## hf:k562[0] × `ko-TRPV3` (stage2_matched)
Replicates: 2 | top-50 Jaccard: 0.149 | elapsed: 50.4 s

| Gene | Category | Target | Evidence | Dir | Up/Down rate | Rank | LFC | Warnings |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `KCNK4` | k_channel | KLeak | mrna_only | up | 0.50 / 0.00 | 100.0 | +0.000 | mrna_only_no_native_current_in_human_keratinocytes |

## hf:k562[0] × `ko-GJA1` (stage2_matched)
Replicates: 2 | top-50 Jaccard: 0.493 | elapsed: 117.0 s

_No curated bioelectric panel genes appeared in residual DEGs._

## hf:k562[0] × `ko-ATP1A1` (stage2_matched)
Replicates: 2 | top-50 Jaccard: 0.183 | elapsed: 92.7 s

_No curated bioelectric panel genes appeared in residual DEGs._

## hf:k562[0] × `ko-CLDN1` (stage2_matched)
Replicates: 2 | top-50 Jaccard: 0.307 | elapsed: 75.7 s

| Gene | Category | Target | Evidence | Dir | Up/Down rate | Rank | LFC | Warnings |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `MMP9` | migration_marker | — | marker | up | 0.50 / 0.00 | 80.0 | +0.002 |  |

## hf:k562[0] × `ko-SCNN1A+TRPV3` (stage2_matched)
Replicates: 2 | top-50 Jaccard: 0.429 | elapsed: 70.1 s

_No curated bioelectric panel genes appeared in residual DEGs._

