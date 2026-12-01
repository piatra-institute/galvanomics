# CellGemma bioelectric screen: `screen-keratinocyte-pilot`

- **Config SHA-256:** `eaeda1519a2f23305e9a22fd250305e6b8d78c71aa960bf47215de26a9a3d0be`
- **Backend:** `cellgemma` (`google/cellgemma-e4b`, rev `6212145e0131d3744171739ea5232afc6aaa7c76`, device `mps`)
- **Epistemic tag:** `cellgemma_prior_unverified` (transcriptional mRNA prediction, not functional ion-channel conductance).

## hpa:suprabasal keratinocytes × `cytokine-IFNG` (stage1_rank_only)
Replicates: 2 | top-50 Jaccard: 0.212 | elapsed: 54.2 s

| Gene | Category | Target | Evidence | Dir | Up/Down rate | Rank | LFC | Warnings |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `GJA1` | gap_junction | gap_junctions | structural | down | 0.00 / 1.00 | 45.0 | — |  |
| `KRT1` | stratum_marker | — | marker | down | 0.00 / 0.50 | 1.0 | — |  |
| `KRT10` | stratum_marker | — | marker | down | 0.00 / 0.50 | 3.0 | — |  |
| `KRT5` | stratum_marker | — | marker | down | 0.00 / 0.50 | 18.0 | — |  |
| `KRT14` | stratum_marker | — | marker | down | 0.00 / 0.50 | 19.0 | — |  |
| `IVL` | stratum_marker | — | marker | down | 0.00 / 0.50 | 28.0 | — |  |
| `ATP1B3` | pump | pump_alpha | protein_only | down | 0.00 / 0.50 | 61.0 | — |  |
| `TJP1` | tight_junction | tight_junction_ohm_cm2 | structural | down | 0.00 / 0.50 | 122.0 | — |  |

## hpa:suprabasal keratinocytes × `cytokine-IL1B` (stage1_rank_only)
Replicates: 2 | top-50 Jaccard: 0.105 | elapsed: 48.9 s

| Gene | Category | Target | Evidence | Dir | Up/Down rate | Rank | LFC | Warnings |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `KRT14` | stratum_marker | — | marker | down | 0.00 / 1.00 | 18.0 | — |  |
| `CLDN1` | tight_junction | tight_junction_ohm_cm2 | structural | down | 0.00 / 1.00 | 24.5 | — |  |
| `ATP1B3` | pump | pump_alpha | protein_only | down | 0.00 / 1.00 | 42.5 | — |  |
| `EGFR` | migration_marker | — | marker | down | 0.00 / 1.00 | 56.5 | — |  |
| `KRT1` | stratum_marker | — | marker | down | 0.00 / 0.50 | 7.0 | — |  |
| `KRT5` | stratum_marker | — | marker | down | 0.00 / 0.50 | 21.0 | — |  |
| `GJA1` | gap_junction | gap_junctions | structural | down | 0.00 / 0.50 | 27.0 | — |  |
| `KCNK1` | k_channel | KLeak | verified_current | down | 0.00 / 0.50 | 81.0 | — |  |
| `CLDN4` | tight_junction | tight_junction_ohm_cm2 | structural | down | 0.00 / 0.50 | 100.0 | — |  |
| `IVL` | stratum_marker | — | marker | down | 0.00 / 0.50 | 118.0 | — |  |

## hpa:suprabasal keratinocytes × `drug-amiloride-1mM` (stage1_rank_only)
Replicates: 2 | top-50 Jaccard: 0.342 | elapsed: 51.1 s

| Gene | Category | Target | Evidence | Dir | Up/Down rate | Rank | LFC | Warnings |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `KRT10` | stratum_marker | — | marker | down | 0.00 / 1.00 | 5.0 | — |  |
| `OCLN` | tight_junction | tight_junction_ohm_cm2 | structural | down | 0.00 / 1.00 | 25.5 | — |  |
| `CLDN1` | tight_junction | tight_junction_ohm_cm2 | structural | down | 0.00 / 0.50 | 20.0 | — |  |
| `EGFR` | migration_marker | — | marker | down | 0.00 / 0.50 | 21.0 | — |  |
| `CLDN4` | tight_junction | tight_junction_ohm_cm2 | structural | down | 0.00 / 0.50 | 49.0 | — |  |

## hpa:suprabasal keratinocytes × `ko-SCNN1A` (stage1_rank_only)
Replicates: 2 | top-50 Jaccard: 0.250 | elapsed: 109.8 s

| Gene | Category | Target | Evidence | Dir | Up/Down rate | Rank | LFC | Warnings |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `KRT5` | stratum_marker | — | marker | down | 0.00 / 1.00 | 11.0 | — |  |
| `KRT14` | stratum_marker | — | marker | down | 0.00 / 1.00 | 26.0 | — |  |
| `SCN9A` | na_channel | Nav1p3 | mrna_only | up | 1.00 / 0.00 | 28.0 | — | mrna_only_no_native_current_in_human_keratinocytes |
| `GJA1` | gap_junction | gap_junctions | structural | down | 0.00 / 1.00 | 75.0 | — |  |
| `ATP1B3` | pump | pump_alpha | protein_only | down | 0.00 / 0.50 | 34.0 | — |  |
| `IVL` | stratum_marker | — | marker | down | 0.00 / 0.50 | 41.0 | — |  |
| `SCNN1A` | na_channel | NaLeak | verified_current | down | 0.00 / 0.50 | 46.0 | — |  |
| `GJB2` | gap_junction | gap_junctions | structural | down | 0.00 / 0.50 | 101.0 | — |  |
| `ITGB1` | migration_marker | — | marker | down | 0.00 / 0.50 | 110.0 | — |  |
| `EGFR` | migration_marker | — | marker | down | 0.00 / 0.50 | 112.0 | — |  |

