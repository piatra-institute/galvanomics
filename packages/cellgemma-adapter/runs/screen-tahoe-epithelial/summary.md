# CellGemma bioelectric screen: `screen-tahoe-epithelial`

- **Config SHA-256:** `af69288a5d3b863fa98d7373fc612b5a41d5db3b1e1557a55e7a95da71786b37`
- **Backend:** `cellgemma` (`google/cellgemma-e4b`, rev `6212145e0131d3744171739ea5232afc6aaa7c76`, device `mps`)
- **Epistemic tag:** `cellgemma_prior_unverified` (transcriptional mRNA prediction, not functional ion-channel conductance).

## hf:tahoe[68] × `drug-amiloride-1mM` (stage2_matched)
Replicates: 2 | top-50 Jaccard: 0.600 | elapsed: 49.4 s

| Gene | Category | Target | Evidence | Dir | Up/Down rate | Rank | LFC | Warnings |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `CLDN1` | tight_junction | tight_junction_ohm_cm2 | structural | down | 0.00 / 1.00 | 44.5 | -0.051 |  |

## hf:tahoe[68] × `drug-amiloride-10uM` (stage2_matched)
Replicates: 2 | top-50 Jaccard: 0.550 | elapsed: 45.3 s

| Gene | Category | Target | Evidence | Dir | Up/Down rate | Rank | LFC | Warnings |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `PTGS2` | migration_marker | — | marker | down | 0.00 / 1.00 | 41.5 | -0.103 |  |
| `TJP1` | tight_junction | tight_junction_ohm_cm2 | structural | down | 0.00 / 0.50 | 65.0 | -0.015 |  |

## hf:tahoe[68] × `drug-benzamil-10uM` (stage2_matched)
Replicates: 2 | top-50 Jaccard: 0.600 | elapsed: 49.2 s

| Gene | Category | Target | Evidence | Dir | Up/Down rate | Rank | LFC | Warnings |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `PTGS2` | migration_marker | — | marker | down | 0.00 / 1.00 | 3.0 | -0.242 |  |
| `TJP1` | tight_junction | tight_junction_ohm_cm2 | structural | down | 0.00 / 1.00 | 46.5 | -0.093 |  |

## hf:tahoe[68] × `drug-pge2-10uM` (stage2_matched)
Replicates: 2 | top-50 Jaccard: 0.504 | elapsed: 75.5 s

| Gene | Category | Target | Evidence | Dir | Up/Down rate | Rank | LFC | Warnings |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `EGFR` | migration_marker | — | marker | down | 0.00 / 1.00 | 12.5 | -0.270 |  |
| `PTGS2` | migration_marker | — | marker | down | 0.00 / 0.50 | 7.0 | -0.126 |  |

## hf:tahoe[68] × `drug-forskolin-10uM` (stage2_matched)
Replicates: 2 | top-50 Jaccard: 0.504 | elapsed: 76.0 s

| Gene | Category | Target | Evidence | Dir | Up/Down rate | Rank | LFC | Warnings |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `PTGS2` | migration_marker | — | marker | down | 0.00 / 1.00 | 7.5 | -0.226 |  |
| `ATP1B1` | pump | pump_alpha | verified_current | down | 0.00 / 1.00 | 28.5 | -0.131 |  |
| `CLDN1` | tight_junction | tight_junction_ohm_cm2 | structural | down | 0.00 / 1.00 | 115.0 | -0.001 |  |

## hf:tahoe[68] × `drug-ani9-10uM` (stage2_matched)
Replicates: 2 | top-50 Jaccard: 0.550 | elapsed: 73.8 s

| Gene | Category | Target | Evidence | Dir | Up/Down rate | Rank | LFC | Warnings |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `ATP1B1` | pump | pump_alpha | verified_current | down | 0.00 / 1.00 | 14.0 | -0.196 |  |
| `PTGS2` | migration_marker | — | marker | down | 0.00 / 1.00 | 21.5 | -0.172 |  |
| `SLC12A2` | cotransporter_exchanger | nkcc | absent_human_epidermis | down | 0.00 / 1.00 | 89.5 | -0.020 | absent_in_human_epidermis_by_source |
| `TJP1` | tight_junction | tight_junction_ohm_cm2 | structural | down | 0.00 / 0.50 | 47.0 | -0.032 |  |

