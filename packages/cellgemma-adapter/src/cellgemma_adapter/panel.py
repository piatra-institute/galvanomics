"""Curated human bioelectric gene panel mapping HGNC symbols to galvanomics targets.

Every entry carries an evidence class and a source verdict (V/P/U) matching ``docs/skin.md``
and ``docs/nanoscope.md``. Genes flagged ``mrna_only`` or ``absent_human_epidermis`` are
explicitly excluded from automatic biophysical scenario emission unless overridden.
"""

from __future__ import annotations

from typing import Literal

from pydantic import BaseModel, ConfigDict

GeneCategory = Literal[
    "na_channel",
    "nonselective_cation",
    "k_channel",
    "cl_channel",
    "pump",
    "cotransporter_exchanger",
    "gap_junction",
    "tight_junction",
    "stratum_marker",
    "migration_marker",
]

EvidenceKind = Literal[
    "verified_current",
    "protein_only",
    "mrna_only",
    "absent_human_epidermis",
    "structural",
    "marker",
]

Verdict = Literal["V", "P", "U"]

# Targets accepted by episolver's SkinPhysics Modifier or top-level parameters.
MODIFIER_TARGETS = frozenset(
    {
        "NaLeak",
        "KLeak",
        "ClLeak",
        "Kir2p1",
        "Kv1p5",
        "Kv3p4",
        "Nav1p3",
        "HCN2",
        "CaV1p2_WT",
        "CaV1p2_TS",
        "nkcc",
        "base_cl",
        "base_na",
    }
)
STRUCTURAL_TARGETS = frozenset({"pump_alpha", "gap_junctions", "tight_junction_ohm_cm2"})
ALL_EPISOLVER_TARGETS = MODIFIER_TARGETS | STRUCTURAL_TARGETS


class GeneEntry(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)

    symbol: str
    protein: str
    category: GeneCategory
    episolver_target: str | None = None
    episolver_side: Literal["apical", "basolateral", "wound", "any"] = "any"
    evidence: EvidenceKind
    source: str
    verdict: Verdict
    note: str = ""

    def model_post_init(self, _context: object) -> None:
        if self.symbol != self.symbol.upper():
            raise ValueError(f"gene symbol must be uppercase HGNC: {self.symbol!r}")
        if (
            self.episolver_target is not None
            and self.episolver_target not in ALL_EPISOLVER_TARGETS
        ):
            raise ValueError(
                f"unknown episolver_target {self.episolver_target!r} for {self.symbol}"
            )


BIOELECTRIC_PANEL: tuple[GeneEntry, ...] = (
    # --- Sodium entry & amiloride targets ---
    GeneEntry(
        symbol="SCNN1A",
        protein="ENaC alpha subunit",
        category="na_channel",
        episolver_target="NaLeak",
        episolver_side="apical",
        evidence="verified_current",
        source="Oda 1999; Hanukoglu 2017; Barker 1982; Nuccitelli 2008 (docs/skin.md)",
        verdict="V",
        note="Primary apical skin-battery Na+ channel; amiloride Ki 42 nM (Schild 1997).",
    ),
    GeneEntry(
        symbol="SCNN1B",
        protein="ENaC beta subunit",
        category="na_channel",
        episolver_target="NaLeak",
        episolver_side="apical",
        evidence="verified_current",
        source="Oda 1999; Hanukoglu 2017 (docs/skin.md)",
        verdict="V",
    ),
    GeneEntry(
        symbol="SCNN1G",
        protein="ENaC gamma subunit",
        category="na_channel",
        episolver_target="NaLeak",
        episolver_side="apical",
        evidence="verified_current",
        source="Oda 1999; Hanukoglu 2017 (docs/skin.md)",
        verdict="V",
    ),
    GeneEntry(
        symbol="SLC9A1",
        protein="NHE1 Na+/H+ exchanger",
        category="cotransporter_exchanger",
        episolver_target=None,
        evidence="protein_only",
        source="docs/skin.md (blocked by 1 mM amiloride; Ki ~3 uM)",
        verdict="P",
        note="Off-target of 1 mM amiloride; not modelled in episolver.",
    ),
    GeneEntry(
        symbol="ASIC1",
        protein="Acid-sensing ion channel 1",
        category="na_channel",
        episolver_target=None,
        evidence="mrna_only",
        source="docs/skin.md (amiloride-sensitive ASIC family)",
        verdict="P",
    ),
    GeneEntry(
        symbol="ASIC3",
        protein="Acid-sensing ion channel 3",
        category="na_channel",
        episolver_target=None,
        evidence="protein_only",
        source="docs/skin.md (amiloride IC50 9.5-18.6 uM)",
        verdict="V",
        note="Off-target of 1 mM amiloride; not modelled in episolver.",
    ),
    GeneEntry(
        symbol="SLC8A1",
        protein="NCX1 Na+/Ca2+ exchanger",
        category="cotransporter_exchanger",
        episolver_target=None,
        evidence="mrna_only",
        source="docs/skin.md (inferred amiloride off-target at ~1 mM)",
        verdict="P",
    ),
    GeneEntry(
        symbol="SCN5A",
        protein="Nav1.5 voltage-gated Na+ channel",
        category="na_channel",
        episolver_target="Nav1p3",
        episolver_side="any",
        evidence="mrna_only",
        source="Zhao 2008; Manaves 2004 (docs/nanoscope.md)",
        verdict="V",
        note="Protein/mRNA reported, but no native voltage-gated current recorded in human KCs.",
    ),
    GeneEntry(
        symbol="SCN9A",
        protein="Nav1.7 voltage-gated Na+ channel",
        category="na_channel",
        episolver_target="Nav1p3",
        episolver_side="any",
        evidence="mrna_only",
        source="Zhao 2008; Manaves 2004 (docs/nanoscope.md)",
        verdict="V",
        note="No native voltage-gated Na+ current recorded in primary human keratinocytes.",
    ),
    # --- Amiloride-insensitive non-selective cation channels (next rival candidate) ---
    GeneEntry(
        symbol="TRPV3",
        protein="TRPV3 non-selective cation channel",
        category="nonselective_cation",
        episolver_target="base_na",
        episolver_side="any",
        evidence="verified_current",
        source="Yamanoi 2023 (docs/plan.md R1b; docs/skin.md)",
        verdict="V",
        note="Candidate amiloride-insensitive cation leak and ANO1 Ca2+ activator.",
    ),
    GeneEntry(
        symbol="TRPV4",
        protein="TRPV4 non-selective cation channel",
        category="nonselective_cation",
        episolver_target="base_na",
        episolver_side="any",
        evidence="protein_only",
        source="Keratinocyte barrier/osmosensory cation channel candidate",
        verdict="U",
        note="Candidate amiloride-insensitive cation pathway; verify electrophysiology at source.",
    ),
    GeneEntry(
        symbol="TRPM4",
        protein="TRPM4 Ca2+-activated monovalent cation channel",
        category="nonselective_cation",
        episolver_target=None,
        evidence="mrna_only",
        source="Candidate amiloride-insensitive Na+ entry pathway",
        verdict="U",
    ),
    GeneEntry(
        symbol="PIEZO1",
        protein="Piezo1 mechanosensitive cation channel",
        category="nonselective_cation",
        episolver_target=None,
        evidence="protein_only",
        source="Epidermal wound-edge mechanotransduction candidate",
        verdict="U",
    ),
    # --- Potassium channels ---
    GeneEntry(
        symbol="KCNK1",
        protein="TWIK-1 two-pore-domain K+ channel",
        category="k_channel",
        episolver_target="KLeak",
        episolver_side="any",
        evidence="verified_current",
        source="Human Protein Atlas; Lesage 1996 (docs/nanoscope.md)",
        verdict="V",
        note="Most abundant K2P transcript in keratinocytes (149/130 nCPM); KLeak stand-in.",
    ),
    GeneEntry(
        symbol="KCNK2",
        protein="TREK-1 two-pore-domain K+ channel",
        category="k_channel",
        episolver_target="KLeak",
        episolver_side="any",
        evidence="mrna_only",
        source="Kang 2007; Human Protein Atlas near zero (docs/nanoscope.md)",
        verdict="V",
    ),
    GeneEntry(
        symbol="KCNK3",
        protein="TASK-1 two-pore-domain K+ channel",
        category="k_channel",
        episolver_target="KLeak",
        episolver_side="any",
        evidence="mrna_only",
        source="Kang 2007; Human Protein Atlas near zero (docs/nanoscope.md)",
        verdict="V",
    ),
    GeneEntry(
        symbol="KCNK4",
        protein="TRAAK two-pore-domain K+ channel",
        category="k_channel",
        episolver_target="KLeak",
        episolver_side="any",
        evidence="mrna_only",
        source="Kang 2007 (docs/nanoscope.md)",
        verdict="V",
    ),
    GeneEntry(
        symbol="KCNJ2",
        protein="Kir2.1 inward-rectifier K+ channel",
        category="k_channel",
        episolver_target="Kir2p1",
        episolver_side="basolateral",
        evidence="mrna_only",
        source="Human Protein Atlas, mostly basal (docs/nanoscope.md)",
        verdict="V",
    ),
    GeneEntry(
        symbol="KCNQ2",
        protein="Kv7.2 voltage-gated K+ channel",
        category="k_channel",
        episolver_target=None,
        evidence="protein_only",
        source="Reilly 2013 neonatal rat KCs; Manaves 2004 human (docs/nanoscope.md)",
        verdict="V",
    ),
    GeneEntry(
        symbol="KCNC4",
        protein="Kv3.4 voltage-gated K+ channel",
        category="k_channel",
        episolver_target="Kv3p4",
        episolver_side="basolateral",
        evidence="mrna_only",
        source="HPA 9.7/7.0 nCPM; Manaves 2004 no native current (docs/nanoscope.md)",
        verdict="V",
        note="Demo channel only in skin-forearm-vgic.yaml; no established native current.",
    ),
    # --- Chloride channels & loaders ---
    GeneEntry(
        symbol="ANO1",
        protein="ANO1 / TMEM16A Ca2+-activated Cl- channel",
        category="cl_channel",
        episolver_target="ClLeak",
        episolver_side="wound",
        evidence="verified_current",
        source="Yamanoi 2023; Hartzell & Whitlock 2016 (docs/skin.md)",
        verdict="V",
        note="2.63 pS single-channel conductance; Rival B/B2 wound Cl- pathway.",
    ),
    GeneEntry(
        symbol="ANO6",
        protein="ANO6 / TMEM16F scramblase/Cl- channel",
        category="cl_channel",
        episolver_target=None,
        evidence="mrna_only",
        source="Paralogue of ANO1 in keratinocytes",
        verdict="U",
    ),
    GeneEntry(
        symbol="CFTR",
        protein="CFTR cAMP-regulated Cl- channel",
        category="cl_channel",
        episolver_target="ClLeak",
        episolver_side="apical",
        evidence="absent_human_epidermis",
        source="HPA (not detected in human KCs); Dong 2015 mouse (docs/skin.md)",
        verdict="V",
        note="Absent in human keratinocytes by HPA (3 antibodies); present in mouse epidermis.",
    ),
    GeneEntry(
        symbol="SLC12A2",
        protein="NKCC1 Na-K-2Cl cotransporter",
        category="cotransporter_exchanger",
        episolver_target="nkcc",
        episolver_side="basolateral",
        evidence="absent_human_epidermis",
        source="Nejsum 2005 (absent from epidermis; present in sweat gland; docs/skin.md)",
        verdict="P",
        note="Implemented in episolver but ruled out for intact epidermis by Nejsum 2005.",
    ),
    GeneEntry(
        symbol="CLCN2",
        protein="ClC-2 voltage-gated Cl- channel",
        category="cl_channel",
        episolver_target=None,
        evidence="mrna_only",
        source="Epithelial Cl- channel family candidate",
        verdict="U",
    ),
    GeneEntry(
        symbol="LRRC8A",
        protein="SWELL1 / VRAC volume-regulated anion channel",
        category="cl_channel",
        episolver_target=None,
        evidence="protein_only",
        source="Ubiquitous volume-regulated Cl- channel candidate",
        verdict="U",
    ),
    # --- Pumps ---
    GeneEntry(
        symbol="ATP1A1",
        protein="Na+/K+-ATPase alpha-1 catalytic subunit",
        category="pump",
        episolver_target="pump_alpha",
        episolver_side="basolateral",
        evidence="verified_current",
        source="Moulin 2012; Friedrich 1996 (docs/skin.md; docs/nanoscope.md)",
        verdict="V",
    ),
    GeneEntry(
        symbol="ATP1B1",
        protein="Na+/K+-ATPase beta-1 regulatory subunit",
        category="pump",
        episolver_target="pump_alpha",
        episolver_side="basolateral",
        evidence="verified_current",
        source="Moulin 2012; PDB 7E20 alpha1-beta1 (docs/nanoscope.md)",
        verdict="V",
    ),
    GeneEntry(
        symbol="ATP1B3",
        protein="Na+/K+-ATPase beta-3 subunit",
        category="pump",
        episolver_target="pump_alpha",
        episolver_side="basolateral",
        evidence="protein_only",
        source="Human keratinocyte Na+/K+-ATPase beta isoform",
        verdict="U",
    ),
    GeneEntry(
        symbol="CACNA1C",
        protein="Cav1.2 L-type Ca2+ channel",
        category="nonselective_cation",
        episolver_target=None,
        evidence="protein_only",
        source="Denda 2006 (protein in epidermis; no Ca2+ solver yet; docs/nanoscope.md)",
        verdict="V",
    ),
    # --- Gap junctions (connexins) ---
    GeneEntry(
        symbol="GJA1",
        protein="Connexin 43 (Cx43)",
        category="gap_junction",
        episolver_target="gap_junctions",
        episolver_side="any",
        evidence="structural",
        source="Salomon 1994; Bukauskas & Peracchia 1997 (docs/skin.md; docs/nanoscope.md)",
        verdict="V",
        note="Highest in spinous layer, reduced in granular layer (~120 pS main state).",
    ),
    GeneEntry(
        symbol="GJB2",
        protein="Connexin 26 (Cx26)",
        category="gap_junction",
        episolver_target="gap_junctions",
        episolver_side="any",
        evidence="structural",
        source="Suchyna 1999 (135 pS; docs/nanoscope.md)",
        verdict="V",
    ),
    GeneEntry(
        symbol="GJB6",
        protein="Connexin 30 (Cx30)",
        category="gap_junction",
        episolver_target="gap_junctions",
        episolver_side="any",
        evidence="structural",
        source="Epidermal connexin family (docs/skin.md)",
        verdict="P",
    ),
    # --- Tight junctions (SG2 barrier) ---
    GeneEntry(
        symbol="CLDN1",
        protein="Claudin-1 epidermal tight-junction barrier protein",
        category="tight_junction",
        episolver_target="tight_junction_ohm_cm2",
        episolver_side="any",
        evidence="structural",
        source="Yoshida 2013; Kubo 2009 SG2 tight-junction barrier (docs/skin.md)",
        verdict="V",
    ),
    GeneEntry(
        symbol="CLDN4",
        protein="Claudin-4 epidermal tight-junction protein",
        category="tight_junction",
        episolver_target="tight_junction_ohm_cm2",
        episolver_side="any",
        evidence="structural",
        source="Yoshida 2013 SG2 tight-junction barrier (docs/skin.md)",
        verdict="P",
    ),
    GeneEntry(
        symbol="OCLN",
        protein="Occludin tight-junction protein",
        category="tight_junction",
        episolver_target="tight_junction_ohm_cm2",
        episolver_side="any",
        evidence="structural",
        source="Yoshida 2013 SG2 tight-junction barrier (docs/skin.md)",
        verdict="P",
    ),
    GeneEntry(
        symbol="TJP1",
        protein="ZO-1 tight-junction scaffold",
        category="tight_junction",
        episolver_target="tight_junction_ohm_cm2",
        episolver_side="any",
        evidence="structural",
        source="Tight-junction cytoplasmic plaque protein",
        verdict="P",
    ),
    # --- Epidermal stratum identity markers (input sanity checks) ---
    GeneEntry(
        symbol="KRT5",
        protein="Keratin 5 (basal stratum marker)",
        category="stratum_marker",
        episolver_target=None,
        evidence="marker",
        source="Canonical basal keratinocyte marker",
        verdict="V",
    ),
    GeneEntry(
        symbol="KRT14",
        protein="Keratin 14 (basal stratum marker)",
        category="stratum_marker",
        episolver_target=None,
        evidence="marker",
        source="Canonical basal keratinocyte marker",
        verdict="V",
    ),
    GeneEntry(
        symbol="KRT1",
        protein="Keratin 1 (spinous/suprabasal marker)",
        category="stratum_marker",
        episolver_target=None,
        evidence="marker",
        source="Canonical suprabasal keratinocyte marker",
        verdict="V",
    ),
    GeneEntry(
        symbol="KRT10",
        protein="Keratin 10 (spinous/suprabasal marker)",
        category="stratum_marker",
        episolver_target=None,
        evidence="marker",
        source="Canonical suprabasal keratinocyte marker",
        verdict="V",
    ),
    GeneEntry(
        symbol="IVL",
        protein="Involucrin (granular/late-spinous marker)",
        category="stratum_marker",
        episolver_target=None,
        evidence="marker",
        source="Canonical late-differentiation keratinocyte marker",
        verdict="V",
    ),
    GeneEntry(
        symbol="FLG",
        protein="Filaggrin (stratum granulosum marker)",
        category="stratum_marker",
        episolver_target=None,
        evidence="marker",
        source="Canonical granular keratinocyte marker",
        verdict="V",
    ),
    # --- Wound response / electrotaxis comparator markers ---
    GeneEntry(
        symbol="EGFR",
        protein="Epidermal growth factor receptor",
        category="migration_marker",
        episolver_target=None,
        evidence="marker",
        source="Keratinocyte electrotaxis and migration signalling",
        verdict="P",
    ),
    GeneEntry(
        symbol="ITGB1",
        protein="Integrin beta-1",
        category="migration_marker",
        episolver_target=None,
        evidence="marker",
        source="Keratinocyte wound migration marker",
        verdict="P",
    ),
    GeneEntry(
        symbol="MMP9",
        protein="Matrix metalloproteinase-9",
        category="migration_marker",
        episolver_target=None,
        evidence="marker",
        source="Wound-edge keratinocyte migration marker",
        verdict="P",
    ),
    GeneEntry(
        symbol="PTGS2",
        protein="COX-2 (prostaglandin E2 synthase pathway)",
        category="migration_marker",
        episolver_target=None,
        evidence="marker",
        source="Endogenous PGE2 biosynthesis in wounded skin",
        verdict="P",
    ),
)

PANEL_BY_SYMBOL: dict[str, GeneEntry] = {entry.symbol: entry for entry in BIOELECTRIC_PANEL}

# Core 25 bioelectric transport/junction genes (excluding stratum/migration markers).
CORE_TRANSPORT_SYMBOLS: tuple[str, ...] = tuple(
    e.symbol for e in BIOELECTRIC_PANEL if e.category not in ("stratum_marker", "migration_marker")
)


def bridge_eligible(entry: GeneEntry, include_unverified: bool = False) -> bool:
    """Whether a panel gene may be mapped into an episolver scenario Modifier/override."""
    if entry.episolver_target is None:
        return False
    if include_unverified:
        return entry.evidence != "marker"
    return entry.evidence in ("verified_current", "structural", "protein_only")
