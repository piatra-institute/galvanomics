"""Held-out multi-drug validation on rat corneal epithelium (H2; docs/cornea.md).

Calibrated strictly to intact normal mammalian corneal physiology in Reid et al. 2005's
Artificial Tear Solution (TEP = 30.0 mV basal-positive, [Cl-]i = 35.0 mM, 50/50 Na+/Cl-
transcellular split) with zero reference to any wounded cornea or pharmacological data.
Every resolved intervention configuration is SHA-256 hashed to ``runs/cornea/result.json``
before any 3D wounded simulation runs.
"""

from __future__ import annotations

import hashlib
import json
import logging
import os
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

import numpy as np
import yaml
from scipy.integrate import solve_ivp
from scipy.optimize import root
from tissuebundle.synthetic import hex_sheet
from tissuebundle.validate import validate_bundle

from episolver.audit import Record
from episolver.export import export_bundle
from episolver.flux import Constants, PumpParameters, electroflux, nkcc_flux, pump_nak
from episolver.geometry import UM, build_tissue
from episolver.params import (
    Baths,
    ChannelSpec,
    Domain,
    Footprint,
    GapJunctions,
    Ion,
    PhysicalConstants,
    Pump,
    RunConfig,
    TightJunctions,
    TimeSpec,
    Wound,
)
from episolver.solver import Epithelium

logger = logging.getLogger(__name__)

# Preregistered baseline anatomy and parameters (docs/cornea.md, fixed 2026-12-02).
CORNEA_COLS = 30
CORNEA_ROWS = 30
CORNEA_CELL_RADIUS_UM = 27.0
CORNEA_HEX_SHRINK = 0.97
CORNEA_HEIGHT_UM = 50.0
CORNEA_WOUND_RADIUS_UM = 200.0
CORNEA_RT_OHM_CM2 = 2000.0
CORNEA_APICAL_BATH_UM = 200.0
CORNEA_BASAL_BATH_UM = 200.0
CORNEA_GRID_SPACING_UM = 20.0
CORNEA_GRID_MARGIN_UM = 100.0

CORNEA_TARGET_TEP_MV = 30.0
CORNEA_TARGET_CL_MM = 35.0
CORNEA_TARGET_NA_FRAC = 0.50

CORNEA_PUMP_ALPHA = 3.0e-7
CORNEA_BL_KLEAK = 5.0e-16
CORNEA_FIXED_M_MM = 12.0
CORNEA_FIXED_P_MM = 104.0
CORNEA_FIXED_ANIONS_MM = CORNEA_FIXED_M_MM + CORNEA_FIXED_P_MM  # 116.0 mM

# Pre-incubation relaxation window matching Reid 2005 / Vieira 2011 (20 min - 4 h).
CORNEA_PREINCUBATE_S = 1800.0

CORNEA_BASE_D = {
    "na": 2.0e-18,
    "k": 1.0e-18,
    "cl": 1.0e-18,
    "m": 0.0,
    "p": 0.0,
    "ch": 0.0,
}

CORNEA_TIME = TimeSpec(
    init_dt_s=0.01,
    init_s=0.2,
    dt_s=0.01,
    sim_s=2.0,
    sample_s=0.1,
)

# Reid 2005 (PMC1459277) Methods & Vieira 2011 (PMC3045448) 20 mM high-K+ ATS (158.2 mM balance).
ATS_NORMAL_BATH = {"na": 153.1, "k": 5.1, "cl": 131.34, "m": 26.86, "p": 0.0, "ch": 0.0}
ATS_NA_FREE_APICAL = {"na": 0.0, "k": 5.1, "cl": 131.34, "m": 26.86, "p": 0.0, "ch": 153.1}
ATS_CL_FREE_APICAL = {"na": 153.1, "k": 5.1, "cl": 0.0, "m": 158.2, "p": 0.0, "ch": 0.0}
ATS_HIGH_K_APICAL = {"na": 138.2, "k": 20.0, "cl": 131.34, "m": 26.86, "p": 0.0, "ch": 0.0}

ION_ORDER = ("na", "k", "cl", "m", "p", "ch")
ION_Z = np.array([1.0, 1.0, -1.0, -1.0, -1.0, 1.0], dtype=float)
ION_D_FREE = np.array([1.33e-9, 1.96e-9, 2.03e-9, 1.00e-9, 0.0, 1.10e-9], dtype=float)

H2B_NOTE = (
    "H2b was preregistered in docs/cornea.md and docs/plan.md before implementation: ion-resolved "
    "GHK electrodiffusion across tight junctions and wound shunts (zero new free parameters) plus "
    "untouched Vieira 2011 ion-specific flux tests. Machine-checked, not human-confirmed."
)

NOTE = (
    "H2 was preregistered in docs/cornea.md and docs/plan.md before any corneal simulation ran: "
    "intact-only baseline calibration (30 mV TEP, 35 mM [Cl-]i, 50/50 Na+/Cl-), frozen config "
    "hashes, and pass tolerances. Machine-checked, not human-confirmed."
)


@dataclass(frozen=True)
class CorneaBaseline:
    rt_ohm_cm2: float
    pump_alpha: float
    k_leak_bl: float
    d_na_ap: float
    d_cl_ap: float
    nkcc_alpha: float
    v_ap_v: float
    v_bl_v: float
    tep_mv: float
    na_i_mm: float
    k_i_mm: float
    cl_i_mm: float
    na_current_fraction: float
    intact_current_uA_cm2: float


@dataclass(frozen=True)
class EquilibratedState:
    na_i_mm: float
    k_i_mm: float
    cl_i_mm: float
    v_ap_v: float
    v_bl_v: float
    tep_mv: float
    intact_current_uA_cm2: float
    final_dna_dt_mm_s: float
    final_dcl_dt_mm_s: float


@dataclass(frozen=True)
class InterventionSpec:
    id: str
    label: str
    short_label: str
    apical_bath: str = "normal"
    d_na_scale: float = 1.0
    d_cl_scale: float = 1.0
    nkcc_scale: float = 1.0
    pump_bl_scale: float = 1.0
    pump_ap_scale: float = 0.0
    measured_pct: float | None = None
    measured_sem: float = 0.0
    source: str = ""
    pass_lo: float | None = None
    pass_hi: float | None = None
    tolerance_text: str = ""
    detail: str = ""


PRIMARY_INTERVENTIONS: tuple[InterventionSpec, ...] = (
    InterventionSpec(
        id="H2_na_free",
        label="Na+-free apical ATS (choline+ substitution)",
        short_label="Na+-free",
        apical_bath="na_free",
        measured_pct=-60.5,
        measured_sem=0.0,
        source="Reid 2005 PMC1459277 (39.5% of normal, n=8, P<0.03)",
        pass_lo=-85.0,
        pass_hi=-35.0,
        tolerance_text="-85% to -35% (measured -60.5%)",
        detail="Zero-parameter bath substitution: [Na+]_ap = 0, [choline+]_ap = 153.1 mM",
    ),
    InterventionSpec(
        id="H2_cl_free",
        label="Cl--free apical ATS (methanesulfonate substitution)",
        short_label="Cl--free",
        apical_bath="cl_free",
        measured_pct=137.0,
        measured_sem=0.0,
        source="Reid 2005 PMC1459277 (237% of normal, n=12, P<0.001)",
        pass_lo=40.0,
        pass_hi=None,
        tolerance_text=">= +40% (measured +137%)",
        detail="Zero-parameter bath substitution: [Cl-]_ap = 0, [m-]_ap = 158.2 mM",
    ),
    InterventionSpec(
        id="H2_furosemide",
        label="Furosemide 20 uM (basolateral NKCC1 block)",
        short_label="Furosemide",
        nkcc_scale=0.0,
        measured_pct=-36.0,
        measured_sem=0.0,
        source="Reid 2005 PMC1459277 (-36%, n=10, P<0.01; intact TCPD -72%)",
        pass_lo=-65.0,
        pass_hi=-15.0,
        tolerance_text="-65% to -15% (measured -36%)",
        detail="Basolateral nkcc_alpha = 0, pre-equilibrated 30 min intact before wounding",
    ),
    InterventionSpec(
        id="H2_dids",
        label="DIDS 200 uM (apical Cl- channel block)",
        short_label="DIDS",
        d_cl_scale=0.0,
        measured_pct=-50.0,
        measured_sem=0.0,
        source="Vieira 2011 PMC3045448 ('almost halved', P<0.03)",
        pass_lo=-75.0,
        pass_hi=-25.0,
        tolerance_text="-75% to -25% (measured ~-50%)",
        detail="Apical ClLeak = 0, pre-equilibrated 30 min intact before wounding",
    ),
    InterventionSpec(
        id="H2_ouabain_apical",
        label="Topical apical ouabain 2 mM (pump shielded by tight junctions)",
        short_label="Ap. ouabain",
        pump_ap_scale=0.0,
        measured_pct=0.0,
        measured_sem=0.0,
        source="Reid 2005 PMC1459277 (no significant effect, n=7, P>0.09)",
        pass_lo=-5.0,
        pass_hi=5.0,
        tolerance_text="|delta| <= 5% (measured n.s., P>0.09)",
        detail="Apical pump_alpha blocked only; basolateral Na/K-ATPase shielded behind TJs",
    ),
    InterventionSpec(
        id="H2_aminophylline",
        label="Aminophylline 10 mM (cAMP 3x apical Cl- activation)",
        short_label="Aminoph. 3x",
        d_cl_scale=3.0,
        measured_pct=48.0,
        measured_sem=0.0,
        source="Reid 2005 PMC1459277 (+48%, n=6, P<0.04; intact TCPD +188%)",
        pass_lo=15.0,
        pass_hi=None,
        tolerance_text=">= +15% (measured +48%)",
        detail="Primary 3x apical ClLeak activation (2x and 5x reported as sensitivity)",
    ),
)

CONTROL_INTERVENTIONS: tuple[InterventionSpec, ...] = (
    InterventionSpec(
        id="ouabain_basal",
        label="Basolateral ouabain (negative control: basolateral pump blocked)",
        short_label="Bl. ouabain",
        pump_bl_scale=0.0,
        source="Positive internal control (pump rundown over 30 min)",
    ),
    InterventionSpec(
        id="aminophylline_2x",
        label="Aminophylline sensitivity (2x apical ClLeak)",
        short_label="Aminoph. 2x",
        d_cl_scale=2.0,
        source="Fold-activation sensitivity (reported, not judged)",
    ),
    InterventionSpec(
        id="aminophylline_5x",
        label="Aminophylline sensitivity (5x apical ClLeak)",
        short_label="Aminoph. 5x",
        d_cl_scale=5.0,
        source="Fold-activation sensitivity (reported, not judged)",
    ),
)


def cell_geometry(
    radius_um: float = CORNEA_CELL_RADIUS_UM,
    height_um: float = CORNEA_HEIGHT_UM,
    shrink: float = CORNEA_HEX_SHRINK,
) -> tuple[float, float, float]:
    """Apical area [m^2], basolateral (basal+lateral) area [m^2], and cell volume [m^3]."""
    r_eff = radius_um * shrink * UM
    h = height_um * UM
    a_ap = 1.5 * np.sqrt(3.0) * r_eff**2
    a_lat = 6.0 * r_eff * h
    a_bl = a_ap + a_lat
    vol = a_ap * h
    return float(a_ap), float(a_bl), float(vol)


def wound_centre_um(
    cols: int = CORNEA_COLS,
    rows: int = CORNEA_ROWS,
    radius_um: float = CORNEA_CELL_RADIUS_UM,
) -> tuple[float, float]:
    _, _, centres = hex_sheet(cols, rows, radius_um, shrink=CORNEA_HEX_SHRINK)
    return float(centres[:, 0].mean()), float(centres[:, 1].mean())


def bath_dict(name: str) -> dict[str, float]:
    if name == "normal":
        return dict(ATS_NORMAL_BATH)
    if name == "na_free":
        return dict(ATS_NA_FREE_APICAL)
    if name == "cl_free":
        return dict(ATS_CL_FREE_APICAL)
    if name == "high_k":
        return dict(ATS_HIGH_K_APICAL)
    raise ValueError(f"unknown apical bath variant {name!r}")


def ats_ions(
    apical_variant: str,
    na_i: float,
    k_i: float,
    cl_i: float,
    m_i: float = CORNEA_FIXED_M_MM,
    p_i: float = CORNEA_FIXED_P_MM,
) -> tuple[Ion, ...]:
    """Construct electroneutral Reid 2005 ATS ion species for the requested apical bath."""
    ap = bath_dict(apical_variant)
    bl = ATS_NORMAL_BATH
    return (
        Ion(name="na", z=1, d_free=1.33e-9, cell=na_i, bath_apical=ap["na"], bath_basal=bl["na"]),
        Ion(name="k", z=1, d_free=1.96e-9, cell=k_i, bath_apical=ap["k"], bath_basal=bl["k"]),
        Ion(name="cl", z=-1, d_free=2.03e-9, cell=cl_i, bath_apical=ap["cl"], bath_basal=bl["cl"]),
        Ion(name="m", z=-1, d_free=1.00e-9, cell=m_i, bath_apical=ap["m"], bath_basal=bl["m"]),
        Ion(name="p", z=-1, d_free=0.0, cell=p_i, bath_apical=ap["p"], bath_basal=bl["p"]),
        Ion(name="ch", z=1, d_free=1.10e-9, cell=0.0, bath_apical=ap["ch"], bath_basal=bl["ch"]),
    )


def _column_fluxes(
    v_ap: float,
    v_bl: float,
    na_i: float,
    k_i: float,
    cl_i: float,
    ap_bath: dict[str, float],
    bl_bath: dict[str, float],
    d_na_ap: float,
    d_cl_ap: float,
    k_leak_bl: float,
    nkcc_alpha: float,
    pump_bl: float,
    pump_ap: float,
    const: Constants,
    pump: PumpParameters,
) -> tuple[tuple[float, float, float], tuple[float, float, float]]:
    """Inward fluxes (na, k, cl) [mol/m^2/s] on apical and basolateral membranes."""
    dm = const.membrane_thickness_m
    f_ap_na = float(
        electroflux(ap_bath["na"], na_i, CORNEA_BASE_D["na"] + d_na_ap, dm, 1.0, v_ap, const)
    )
    f_ap_k = float(electroflux(ap_bath["k"], k_i, CORNEA_BASE_D["k"], dm, 1.0, v_ap, const))
    f_ap_cl = float(
        electroflux(ap_bath["cl"], cl_i, CORNEA_BASE_D["cl"] + d_cl_ap, dm, -1.0, v_ap, const)
    )
    if pump_ap > 0.0:
        p_na, p_k = pump_nak(na_i, ap_bath["na"], k_i, ap_bath["k"], v_ap, pump_ap, const, pump)
        f_ap_na += float(p_na)
        f_ap_k += float(p_k)

    f_bl_na = float(electroflux(bl_bath["na"], na_i, CORNEA_BASE_D["na"], dm, 1.0, v_bl, const))
    f_bl_k = float(
        electroflux(bl_bath["k"], k_i, CORNEA_BASE_D["k"] + k_leak_bl, dm, 1.0, v_bl, const)
    )
    f_bl_cl = float(electroflux(bl_bath["cl"], cl_i, CORNEA_BASE_D["cl"], dm, -1.0, v_bl, const))
    if pump_bl > 0.0:
        p_na, p_k = pump_nak(na_i, bl_bath["na"], k_i, bl_bath["k"], v_bl, pump_bl, const, pump)
        f_bl_na += float(p_na)
        f_bl_k += float(p_k)
    if nkcc_alpha > 0.0:
        j = float(
            nkcc_flux(
                na_i, k_i, cl_i, bl_bath["na"], bl_bath["k"], bl_bath["cl"], nkcc_alpha
            )
        )
        f_bl_na += j
        f_bl_k += j
        f_bl_cl += 2.0 * j

    return (f_ap_na, f_ap_k, f_ap_cl), (f_bl_na, f_bl_k, f_bl_cl)


def calibrate_intact_baseline(
    rt_ohm_cm2: float = CORNEA_RT_OHM_CM2,
    target_tep_mv: float = CORNEA_TARGET_TEP_MV,
    target_cl_mm: float = CORNEA_TARGET_CL_MM,
    target_na_frac: float = CORNEA_TARGET_NA_FRAC,
    pump_alpha: float = CORNEA_PUMP_ALPHA,
    k_leak_bl: float = CORNEA_BL_KLEAK,
) -> CorneaBaseline:
    """Solve uniquely for (apical NaLeak, apical ClLeak, basolateral NKCC1) on intact cornea.

    Uses strictly intact normal-ATS steady-state physics (zero wound or drug measurements).
    """
    const = Constants()
    pump = PumpParameters()
    a_ap, a_bl, _ = cell_geometry()
    r_t = rt_ohm_cm2 * 1e-4
    tep_v = target_tep_mv * 1e-3
    j_target = tep_v / r_t  # A/m^2 of apical area
    scale = j_target / const.faraday

    def residual(x: np.ndarray) -> np.ndarray:
        v_ap, na_i, log_dna, log_dcl, log_nkcc = x
        v_bl = v_ap - tep_v
        cl_i = target_cl_mm
        k_i = CORNEA_FIXED_ANIONS_MM + cl_i - na_i
        if na_i <= 0.1 or k_i <= 1.0:
            return np.full(5, 1e6)
        dna = float(np.exp(np.clip(log_dna, -55.0, -20.0)))
        dcl = float(np.exp(np.clip(log_dcl, -55.0, -20.0)))
        nkcc = float(np.exp(np.clip(log_nkcc, -35.0, -5.0)))
        ap_f, bl_f = _column_fluxes(
            v_ap,
            v_bl,
            na_i,
            k_i,
            cl_i,
            ATS_NORMAL_BATH,
            ATS_NORMAL_BATH,
            dna,
            dcl,
            k_leak_bl,
            nkcc,
            pump_alpha,
            0.0,
            const,
            pump,
        )
        i_ap_na = const.faraday * ap_f[0]
        i_ap_k = const.faraday * ap_f[1]
        i_ap_cl = -const.faraday * ap_f[2]
        i_ap_tot = i_ap_na + i_ap_k + i_ap_cl
        return np.array(
            [
                (a_ap * ap_f[0] + a_bl * bl_f[0]) / (a_ap * scale),
                (a_ap * ap_f[1] + a_bl * bl_f[1]) / (a_ap * scale),
                (a_ap * ap_f[2] + a_bl * bl_f[2]) / (a_ap * scale),
                (i_ap_tot - j_target) / j_target,
                (i_ap_na / max(i_ap_na + i_ap_cl, 1e-30)) - target_na_frac,
            ],
            dtype=float,
        )

    guess = np.array([-0.050, 12.0, np.log(1.5e-17), np.log(1.5e-16), np.log(1.0e-7)])
    sol = root(residual, guess, method="hybr", tol=1e-12)
    max_res = float(np.max(np.abs(sol.fun)))
    if max_res > 1e-8:
        raise RuntimeError(f"Cornea intact calibration failed (max residual {max_res:.2e})")
    v_ap, na_i, ldna, ldcl, lnkcc = sol.x
    v_bl = v_ap - tep_v
    k_i = CORNEA_FIXED_ANIONS_MM + target_cl_mm - na_i
    dna, dcl, nkcc = float(np.exp(ldna)), float(np.exp(ldcl)), float(np.exp(lnkcc))
    ap_f, _ = _column_fluxes(
        v_ap,
        v_bl,
        na_i,
        k_i,
        target_cl_mm,
        ATS_NORMAL_BATH,
        ATS_NORMAL_BATH,
        dna,
        dcl,
        k_leak_bl,
        nkcc,
        pump_alpha,
        0.0,
        const,
        pump,
    )
    i_na = const.faraday * ap_f[0]
    i_cl = -const.faraday * ap_f[2]
    na_frac = float(i_na / (i_na + i_cl))
    return CorneaBaseline(
        rt_ohm_cm2=rt_ohm_cm2,
        pump_alpha=pump_alpha,
        k_leak_bl=k_leak_bl,
        d_na_ap=dna,
        d_cl_ap=dcl,
        nkcc_alpha=nkcc,
        v_ap_v=float(v_ap),
        v_bl_v=float(v_bl),
        tep_mv=float((v_ap - v_bl) * 1e3),
        na_i_mm=float(na_i),
        k_i_mm=float(k_i),
        cl_i_mm=float(target_cl_mm),
        na_current_fraction=na_frac,
        intact_current_uA_cm2=float(j_target * 100.0),
    )


def solve_intact_voltages(
    na_i: float,
    k_i: float,
    cl_i: float,
    ap_bath: dict[str, float],
    d_na_ap: float,
    d_cl_ap: float,
    k_leak_bl: float,
    nkcc_alpha: float,
    pump_bl: float,
    pump_ap: float,
    rt_ohm_cm2: float,
    guess_v: tuple[float, float] = (-0.05, -0.08),
    *,
    electrodiffusive: bool = False,
    tj_ion_weights: dict[str, float] | None = None,
) -> tuple[float, float]:
    """Solve intact single-column Kirchhoff equations for (V_ap, V_bl) at fixed concentrations."""
    const = Constants()
    pump = PumpParameters()
    a_ap, a_bl, _ = cell_geometry()
    g_tj = a_ap / (rt_ohm_cm2 * 1e-4)
    c_ap_vec = np.array([ap_bath[name] for name in ION_ORDER], dtype=float)
    c_bl_vec = np.array([ATS_NORMAL_BATH[name] for name in ION_ORDER], dtype=float)
    w_tj = (
        np.array([float(tj_ion_weights.get(name, 1.0)) for name in ION_ORDER], dtype=float)
        if tj_ion_weights is not None
        else np.ones(len(ION_ORDER), dtype=float)
    )
    d_tj = ION_D_FREE * w_tj
    rt_val = const.gas_constant * const.temperature_k
    sigma_tj_ref = (const.faraday**2 / rt_val) * float(np.sum(ION_Z**2 * d_tj * c_bl_vec))
    geom_tj = g_tj / sigma_tj_ref if sigma_tj_ref > 0.0 else 0.0

    def kcl(v: np.ndarray) -> np.ndarray:
        v_ap, v_bl = float(v[0]), float(v[1])
        ap_f, bl_f = _column_fluxes(
            v_ap,
            v_bl,
            na_i,
            k_i,
            cl_i,
            ap_bath,
            ATS_NORMAL_BATH,
            d_na_ap,
            d_cl_ap,
            k_leak_bl,
            nkcc_alpha,
            pump_bl,
            pump_ap,
            const,
            pump,
        )
        i_ap_out = -const.faraday * a_ap * (ap_f[0] + ap_f[1] - ap_f[2])
        i_bl_out = -const.faraday * a_bl * (bl_f[0] + bl_f[1] - bl_f[2])
        if electrodiffusive:
            f_ap_to_bl = electroflux(c_ap_vec, c_bl_vec, d_tj, 1.0, ION_Z, v_ap - v_bl, const)
            i_tj = float(-const.faraday * geom_tj * np.sum(ION_Z * f_ap_to_bl))
        else:
            i_tj = g_tj * (v_ap - v_bl)
        return np.array([i_ap_out + i_bl_out, i_bl_out - i_tj], dtype=float)

    sol = root(kcl, np.array(guess_v, dtype=float), method="hybr", tol=1e-13)
    if float(np.max(np.abs(sol.fun))) > 1e-12:
        raise RuntimeError(f"Intact Kirchhoff solve failed: residual={sol.fun}")
    return float(sol.x[0]), float(sol.x[1])


def wnk_upregulation_factor(
    cl_i_mm: float,
    f_max: float = 1.0,
    cl_ref_mm: float = CORNEA_TARGET_CL_MM,
    k_half_mm: float = 6.0,
    hill_n: float = 2.0,
) -> float:
    """Hill-type WNK/SPAK upregulation of Cl- transport when [Cl-]i falls below intact baseline.

    Returns exact ``1.0`` whenever ``f_max <= 1.0`` or ``cl_i_mm >= cl_ref_mm``, so Rival C2
    is strictly identical to Rival C1 at the intact 30 mV / 35 mM [Cl-]i baseline.
    """
    if f_max <= 1.0 or cl_i_mm >= cl_ref_mm:
        return 1.0
    deficit = cl_ref_mm - cl_i_mm
    return float(1.0 + (f_max - 1.0) * (deficit**hill_n) / (k_half_mm**hill_n + deficit**hill_n))


def ext_cl_upregulation_factor(
    cl_ap_mm: float,
    f_max: float = 1.0,
    cl_normal_mm: float = ATS_NORMAL_BATH["cl"],
    threshold_mm: float = 120.0,
) -> float:
    """External apical [Cl-]ap-sensing upregulation (Rivals C3 and C4).

    Returns exact ``1.0`` for normal-Cl- apical ATS (``cl_ap_mm >= threshold_mm``) so all 5
    normal-ATS corneal drug interventions remain bit-for-bit identical to Rival C1.
    """
    if f_max <= 1.0 or cl_ap_mm >= threshold_mm:
        return 1.0
    ratio = max(0.0, min(1.0, cl_ap_mm / cl_normal_mm))
    return float(1.0 + (f_max - 1.0) * (1.0 - ratio**2))


def equilibrate_intact_column(
    baseline: CorneaBaseline,
    spec: InterventionSpec,
    preincubate_s: float = CORNEA_PREINCUBATE_S,
    *,
    electrodiffusive: bool = False,
    tj_ion_weights: dict[str, float] | None = None,
    wnk_fmax: float = 1.0,
    ext_cl_fmax: float = 1.0,
    ext_na_fmax: float = 1.0,
) -> EquilibratedState:
    """Integrate the exact intact single-column ODE over the experimental pre-incubation window."""
    const = Constants()
    pump = PumpParameters()
    a_ap, a_bl, vol = cell_geometry()
    ap_bath = bath_dict(spec.apical_bath)
    f_ext_cl = ext_cl_upregulation_factor(ap_bath["cl"], ext_cl_fmax)
    f_ext_na = ext_cl_upregulation_factor(ap_bath["cl"], ext_na_fmax)
    base_d_na_ap = baseline.d_na_ap * spec.d_na_scale * f_ext_na
    base_d_cl_ap = baseline.d_cl_ap * spec.d_cl_scale * f_ext_cl
    base_nkcc_alpha = baseline.nkcc_alpha * spec.nkcc_scale * f_ext_cl
    pump_bl = baseline.pump_alpha * spec.pump_bl_scale
    pump_ap = baseline.pump_alpha * spec.pump_ap_scale
    last_v = [baseline.v_ap_v, baseline.v_bl_v]

    def rhs(_t: float, y: np.ndarray) -> np.ndarray:
        na_i = float(max(y[0], 1e-4))
        cl_i = float(max(y[1], 1e-4))
        k_i = float(max(CORNEA_FIXED_ANIONS_MM + cl_i - na_i, 1e-4))
        wnk = wnk_upregulation_factor(cl_i, wnk_fmax)
        d_cl_ap = base_d_cl_ap * wnk
        nkcc_alpha = base_nkcc_alpha * wnk
        v_ap, v_bl = solve_intact_voltages(
            na_i,
            k_i,
            cl_i,
            ap_bath,
            base_d_na_ap,
            d_cl_ap,
            baseline.k_leak_bl,
            nkcc_alpha,
            pump_bl,
            pump_ap,
            baseline.rt_ohm_cm2,
            (last_v[0], last_v[1]),
            electrodiffusive=electrodiffusive,
            tj_ion_weights=tj_ion_weights,
        )
        last_v[0], last_v[1] = v_ap, v_bl
        ap_f, bl_f = _column_fluxes(
            v_ap,
            v_bl,
            na_i,
            k_i,
            cl_i,
            ap_bath,
            ATS_NORMAL_BATH,
            base_d_na_ap,
            d_cl_ap,
            baseline.k_leak_bl,
            nkcc_alpha,
            pump_bl,
            pump_ap,
            const,
            pump,
        )
        dna_dt = (a_ap * ap_f[0] + a_bl * bl_f[0]) / vol
        dcl_dt = (a_ap * ap_f[2] + a_bl * bl_f[2]) / vol
        return np.array([dna_dt, dcl_dt], dtype=float)

    y0 = np.array([baseline.na_i_mm, baseline.cl_i_mm], dtype=float)
    if preincubate_s > 0.0:
        sol = solve_ivp(rhs, (0.0, preincubate_s), y0, method="BDF", rtol=1e-9, atol=1e-9)
        if not sol.success:
            raise RuntimeError(f"Pre-incubation ODE failed for {spec.id}: {sol.message}")
        y_end = sol.y[:, -1]
    else:
        y_end = y0

    na_i = float(y_end[0])
    cl_i = float(y_end[1])
    k_i = float(CORNEA_FIXED_ANIONS_MM + cl_i - na_i)
    wnk_end = wnk_upregulation_factor(cl_i, wnk_fmax)
    v_ap, v_bl = solve_intact_voltages(
        na_i,
        k_i,
        cl_i,
        ap_bath,
        base_d_na_ap,
        base_d_cl_ap * wnk_end,
        baseline.k_leak_bl,
        base_nkcc_alpha * wnk_end,
        pump_bl,
        pump_ap,
        baseline.rt_ohm_cm2,
        (last_v[0], last_v[1]),
        electrodiffusive=electrodiffusive,
        tj_ion_weights=tj_ion_weights,
    )
    end_deriv = rhs(preincubate_s, y_end)
    tep_v = v_ap - v_bl
    j_intact = (tep_v / (baseline.rt_ohm_cm2 * 1e-4)) * 100.0  # uA/cm^2
    return EquilibratedState(
        na_i_mm=na_i,
        k_i_mm=k_i,
        cl_i_mm=cl_i,
        v_ap_v=v_ap,
        v_bl_v=v_bl,
        tep_mv=float(tep_v * 1e3),
        intact_current_uA_cm2=float(j_intact),
        final_dna_dt_mm_s=float(end_deriv[0]),
        final_dcl_dt_mm_s=float(end_deriv[1]),
    )


def build_cornea_config(
    name: str,
    baseline: CorneaBaseline,
    state: EquilibratedState,
    spec: InterventionSpec | None = None,
    *,
    apical_bath_um: float = CORNEA_APICAL_BATH_UM,
    basal_bath_um: float = CORNEA_BASAL_BATH_UM,
    time_spec: TimeSpec = CORNEA_TIME,
    cols: int = CORNEA_COLS,
    rows: int = CORNEA_ROWS,
    wound_radius_um: float = CORNEA_WOUND_RADIUS_UM,
    electrodiffusive: bool = False,
    tj_ion_weights: dict[str, float] | None = None,
    wnk_fmax: float = 1.0,
    ext_cl_fmax: float = 1.0,
    ext_na_fmax: float = 1.0,
) -> RunConfig:
    """Build a fully resolved 3D corneal ``RunConfig`` for ``Epithelium``."""
    spec = spec or InterventionSpec(id="normal", label="Normal ATS control", short_label="Control")
    cx, cy = wound_centre_um(cols, rows, CORNEA_CELL_RADIUS_UM)
    ap_bath = bath_dict(spec.apical_bath)
    wnk = wnk_upregulation_factor(state.cl_i_mm, wnk_fmax)
    f_ext_cl = ext_cl_upregulation_factor(ap_bath["cl"], ext_cl_fmax)
    f_ext_na = ext_cl_upregulation_factor(ap_bath["cl"], ext_na_fmax)
    d_na_ap = baseline.d_na_ap * spec.d_na_scale * f_ext_na
    d_cl_ap = baseline.d_cl_ap * spec.d_cl_scale * wnk * f_ext_cl
    nkcc_alpha = baseline.nkcc_alpha * spec.nkcc_scale * wnk * f_ext_cl
    pump_bl = baseline.pump_alpha * spec.pump_bl_scale
    pump_ap = baseline.pump_alpha * spec.pump_ap_scale

    ap_channels: list[ChannelSpec] = []
    if d_na_ap > 0.0:
        ap_channels.append(ChannelSpec(type="NaLeak", max_d=d_na_ap))
    if d_cl_ap > 0.0:
        ap_channels.append(ChannelSpec(type="ClLeak", max_d=d_cl_ap))

    return RunConfig(
        name=name,
        description=f"Rat corneal epithelium (H2): {spec.label}",
        footprint=Footprint(kind="hex", cols=cols, rows=rows, radius_um=CORNEA_CELL_RADIUS_UM),
        height_um=CORNEA_HEIGHT_UM,
        wound=Wound(kind="circle", x_um=cx, y_um=cy, r_um=wound_radius_um),
        ions=ats_ions(spec.apical_bath, state.na_i_mm, state.k_i_mm, state.cl_i_mm),
        initial_conc_from_bundle=False,
        apical=Domain(
            base_d=dict(CORNEA_BASE_D),
            pump_alpha=pump_ap,
            nkcc_alpha=0.0,
            channels=tuple(ap_channels),
        ),
        basolateral=Domain(
            base_d=dict(CORNEA_BASE_D),
            pump_alpha=pump_bl,
            nkcc_alpha=nkcc_alpha,
            channels=(ChannelSpec(type="KLeak", max_d=baseline.k_leak_bl),),
        ),
        gap_junctions=GapJunctions(enabled=True),
        tight_junctions=TightJunctions(
            resistance_ohm_cm2=baseline.rt_ohm_cm2,
            electrodiffusive=electrodiffusive,
            ion_weights=tj_ion_weights,
        ),
        baths=Baths(
            apical_thickness_um=apical_bath_um,
            basal_thickness_um=basal_bath_um,
            spacing_um=CORNEA_GRID_SPACING_UM,
            margin_um=CORNEA_GRID_MARGIN_UM,
        ),
        time=time_spec,
        constants=PhysicalConstants(),
        pump=Pump(),
        initial_vmem_mv=float(state.v_ap_v * 1e3),
    )


def measure_cornea_observables(model: Epithelium, frames: list) -> dict[str, Any]:
    """Extract intact TEP, wound current density, edge E-field, and ion-resolved wound fluxes."""
    f0 = frames[0]
    flast = frames[-1]
    # Note: solver.py stores tep = phi_ap - phi_bl; basal-positive TEP is -(tep).
    intact_tep_mv = float(-np.mean(f0.data["tep"]) * 1e3)
    wounded_area_m2 = float(model.tissue.area_m2[model.tissue.wounded].sum())
    i_shunt_a = model.wound_shunt_current_a()
    wound_current_uA_cm2 = float((i_shunt_a / wounded_area_m2) * 100.0) if wounded_area_m2 else 0.0

    # Secondary diagnostic: radial apical bath E-field & radial sheet current at wound edge.
    phi_ap = flast.data["phi_bath_apical"]
    spacing_m = model.grid.spacing_um * UM
    gy, gx = np.gradient(phi_ap, spacing_m, spacing_m)
    ex, ey = -gx, -gy
    gx_um, gy_um = model.grid.coordinates()
    wx, wy = model.config.wound.x_um, model.config.wound.y_um
    dx, dy = gx_um - wx, gy_um - wy
    r_um = np.hypot(dx, dy)
    r_safe = np.where(r_um > 0.0, r_um, 1.0)
    # Outward radial E-field [V/m] (= mV/mm); tear-bath current flows radially away from wound.
    e_rad = (ex * dx + ey * dy) / r_safe
    r_w = model.config.wound.r_um
    ring = (r_um >= r_w + 15.0) & (r_um <= r_w + 75.0)
    mean_e_rad_mv_mm = float(np.mean(e_rad[ring])) if np.any(ring) else 0.0
    # Equivalent current crossing ring of radius r_mid = r_w + 45 um divided by wound area.
    r_mid_m = (r_w + 45.0) * UM
    j_ring_a = float(2.0 * np.pi * r_mid_m * model.sheet["apical"] * mean_e_rad_mv_mm)
    wound_edge_radial_uA_cm2 = (
        float((j_ring_a / wounded_area_m2) * 100.0) if wounded_area_m2 else 0.0
    )

    alive = model.alive
    conc_final = {
        ion: float(np.mean(flast.data["conc_cell"][idx, alive]))
        for idx, ion in enumerate(model.ions)
        if ion in ("na", "k", "cl")
    }
    flux_mol_s = model.wound_shunt_ion_fluxes_mol_s()
    # Outward molar flux density [nmol / cm^2 / s]; negative = influx (tear -> stroma).
    flux_nmol_cm2_s = {
        ion: float((val / wounded_area_m2) * 1e5) if wounded_area_m2 else 0.0
        for ion, val in flux_mol_s.items()
    }
    ion_current_uA_cm2 = {
        ion: float((model.z[i] * model.const.faraday * flux_mol_s[ion] / wounded_area_m2) * 100.0)
        if wounded_area_m2
        else 0.0
        for i, ion in enumerate(model.ions)
    }
    denom = abs(wound_current_uA_cm2) if abs(wound_current_uA_cm2) > 1e-12 else 1.0
    ion_current_share = {ion: float(val / denom) for ion, val in ion_current_uA_cm2.items()}
    j_center, j_edge = model.wound_shunt_center_vs_edge_uA_cm2()
    return {
        "intact_tep_mV": intact_tep_mv,
        "intact_vmem_apical_mV": float(np.mean(f0.data["vmem_apical"]) * 1e3),
        "intact_vmem_basolateral_mV": float(np.mean(f0.data["vmem_basolateral"]) * 1e3),
        "wound_current_uA_cm2": wound_current_uA_cm2,
        "wound_center_uA_cm2": j_center,
        "wound_edge_shunt_uA_cm2": j_edge,
        "wound_current_nA": float(i_shunt_a * 1e9),
        "wound_area_mm2": float(wounded_area_m2 * 1e6),
        "wound_edge_radial_uA_cm2": wound_edge_radial_uA_cm2,
        "wound_edge_efield_mV_per_mm": mean_e_rad_mv_mm,
        "wound_ion_flux_nmol_cm2_s": flux_nmol_cm2_s,
        "wound_ion_current_uA_cm2": ion_current_uA_cm2,
        "wound_ion_current_share": ion_current_share,
        "conc_final_mM": conc_final,
        "max_kcl_residual": float(model.diag.max_kcl_residual),
        "max_charge_error": float(model.diag.max_charge_error),
        "steps": int(model.diag.steps),
        "observable_metadata": {
            "wound_current_unit": "uA/cm2",
            "wound_current_averaging": "total_shunt_current_over_wound_footprint_area",
            "time_s": float(flast.time_s),
        },
    }


_measure_cornea_model = measure_cornea_observables


def evaluate_symmetric_invariance(
    results: dict[str, dict[str, Any]],
    runs_dir: Path,
    sym_keys: tuple[str, ...] = (
        "normal",
        "H2_furosemide",
        "H2_dids",
        "H2_ouabain_apical",
        "H2_aminophylline",
    ),
    tol_pct: float = 0.1,
) -> tuple[bool, dict[str, Any]]:
    """Compare electrodiffusive symmetric-bath runs against the frozen Ohmic H2 reference.

    Never falls back to self-comparison: if ``runs_dir / 'cornea' / 'result.json'`` is absent,
    returns ``(False, {...})`` with ``reference_available=False``.
    """
    h2_path = runs_dir / "cornea" / "result.json"
    if not h2_path.is_file():
        return False, {
            "reference_available": False,
            "reference_path": str(h2_path),
            "reference_sha256": None,
            "max_diff_pct": None,
            "per_run_diff_pct": {},
            "error": "Ohmic H2 reference record missing; cannot verify symmetric-bath invariance",
        }
    raw = h2_path.read_bytes()
    ref_sha = hashlib.sha256(raw).hexdigest()
    h2_data = json.loads(raw.decode("utf-8"))
    ohmic_runs = h2_data["reported"]["controls_and_sensitivity"]["value"]["primary_runs"]
    ohmic_ref = {k: float(ohmic_runs[k]["wound_current_uA_cm2"]) for k in sym_keys}
    sym_diffs = {
        k: abs(results[k]["wound_current_uA_cm2"] / ohmic_ref[k] - 1.0) * 100.0 for k in sym_keys
    }
    max_sym_diff = max(sym_diffs.values())
    return max_sym_diff <= tol_pct, {
        "reference_available": True,
        "reference_path": str(h2_path),
        "reference_sha256": ref_sha,
        "max_diff_pct": round(max_sym_diff, 6),
        "per_run_diff_pct": sym_diffs,
    }


def _run_case_worker(case: tuple[str, str]) -> tuple[str, dict[str, Any]]:
    key, payload = case
    cfg = RunConfig.model_validate_json(payload)
    tissue = build_tissue(cfg)
    model = Epithelium(cfg, tissue)
    frames, _ = model.run()
    return key, measure_cornea_observables(model, frames)


def _sha256_cfg(cfg: RunConfig) -> str:
    return hashlib.sha256(cfg.model_dump_json().encode("utf-8")).hexdigest()


def _check_interval(val: float, lo: float | None, hi: float | None) -> bool:
    if lo is not None and val < lo:
        return False
    if hi is not None and val > hi:
        return False
    return True


def run_cornea_study(
    runs_dir: Path,
    work_root: Path,
    config_out: Path | None = None,
    workers: int = 6,
) -> Path:
    """Execute the preregistered rat corneal multi-drug held-out study (H2)."""
    rec = Record("cornea", runs_dir)
    rec.data["note"] = NOTE

    # 1. Baseline-only calibration on intact normal cornea (zero wound or drug data).
    baseline = calibrate_intact_baseline(rt_ohm_cm2=CORNEA_RT_OHM_CM2)
    normal_spec = InterventionSpec(id="normal", label="Normal ATS control", short_label="Control")
    normal_state = equilibrate_intact_column(baseline, normal_spec)

    # 2. Equilibrate intact column and build every resolved RunConfig BEFORE running 3D sims.
    cases: dict[str, RunConfig] = {}
    equilibrated: dict[str, dict[str, Any]] = {}

    cases["normal"] = build_cornea_config("cornea-rat", baseline, normal_state, normal_spec)
    equilibrated["normal"] = asdict(normal_state)

    for spec in (*PRIMARY_INTERVENTIONS, *CONTROL_INTERVENTIONS):
        st = equilibrate_intact_column(baseline, spec)
        equilibrated[spec.id] = asdict(st)
        cases[spec.id] = build_cornea_config(f"cornea-rat-{spec.id}", baseline, st, spec)

    # Sensitivity: deep apical tear immersion bath (1000 um apical, 200 um stroma).
    cases["deep_normal"] = build_cornea_config(
        "cornea-rat-deep-normal", baseline, normal_state, normal_spec, apical_bath_um=1000.0
    )
    for spec in PRIMARY_INTERVENTIONS:
        st = EquilibratedState(**equilibrated[spec.id])
        cases[f"deep_{spec.id}"] = build_cornea_config(
            f"cornea-rat-deep-{spec.id}", baseline, st, spec, apical_bath_um=1000.0
        )

    # Sensitivity: paracellular resistance R_t = 1000 and 4000 ohm*cm^2 (recalibrated intact-only).
    rt_baselines: dict[str, CorneaBaseline] = {}
    for rt_val in (1000.0, 4000.0):
        tag = f"rt{int(rt_val)}"
        bl_rt = calibrate_intact_baseline(rt_ohm_cm2=rt_val)
        rt_baselines[tag] = bl_rt
        st0 = equilibrate_intact_column(bl_rt, normal_spec)
        cases[f"{tag}_normal"] = build_cornea_config(f"cornea-rat-{tag}-normal", bl_rt, st0)
        for spec in PRIMARY_INTERVENTIONS:
            st = equilibrate_intact_column(bl_rt, spec)
            cases[f"{tag}_{spec.id}"] = build_cornea_config(
                f"cornea-rat-{tag}-{spec.id}", bl_rt, st, spec
            )

    # 3. Freeze & persist every resolved configuration SHA-256 BEFORE any 3D simulation runs!
    hashes = {k: _sha256_cfg(cfg) for k, cfg in cases.items()}
    rec.data["baseline_calibration"] = asdict(baseline)
    rec.data["frozen_config_sha256"] = hashes
    rec.data["preincubation_s"] = CORNEA_PREINCUBATE_S
    rec.data["equilibrated_intact_states"] = equilibrated
    rec.save()

    # Write standalone calibrated baseline YAML so `episolver run configs/cornea-rat.yaml` works.
    if config_out is not None:
        config_out.parent.mkdir(parents=True, exist_ok=True)
        cfg_dict = cases["normal"].model_dump(mode="json")
        header = (
            "# Rat corneal epithelium baseline (H2; docs/cornea.md).\n"
            "# Generated purely from intact normal-ATS steady-state calibration\n"
            "# (TEP = 30.0 mV, [Cl-]i = 35.0 mM, 50/50 Na+/Cl- split; zero wound/drug fit).\n"
        )
        config_out.write_text(header + yaml.safe_dump(cfg_dict, sort_keys=False), encoding="utf-8")

    # 4. Run baseline in-process to export & validate the 3D corneal .tbundle.
    base_cfg = cases["normal"]
    base_tissue = build_tissue(base_cfg)
    base_model = Epithelium(base_cfg, base_tissue)
    base_frames, _ = base_model.run()
    results: dict[str, dict[str, Any]] = {"normal": _measure_cornea_model(base_model, base_frames)}

    bundle_out = work_root / "cornea-rat" / "cornea-rat.tbundle"
    export_bundle(
        base_model,
        base_frames,
        bundle_out,
        str(config_out) if config_out else None,
        hashes["normal"],
        overwrite=True,
    )
    bundle_errors = validate_bundle(bundle_out)
    if bundle_errors:
        raise RuntimeError(f"Exported corneal bundle failed validation: {bundle_errors}")

    # 5. Run all remaining 3D corneal simulations in parallel.
    remaining = [(k, cfg.model_dump_json()) for k, cfg in cases.items() if k != "normal"]
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    with ProcessPoolExecutor(min(workers, len(remaining))) as pool:
        for k, res in pool.map(_run_case_worker, remaining):
            results[k] = res

    # 6. Evaluate pre-registered checks (COR1, COR2, and the 6 held-out H2 interventions).
    primary_keys = ["normal", *(s.id for s in PRIMARY_INTERVENTIONS)]
    all_kcl = max(results[k]["max_kcl_residual"] for k in results)
    all_charge = max(results[k]["max_charge_error"] for k in results)
    rec.check(
        "COR1",
        all_kcl <= 1e-9 and all_charge <= 1e-6,
        {"max_kcl_residual": all_kcl, "max_charge_error": all_charge, "runs": len(results)},
        "KCL <= 1e-9, charge <= 1e-6",
        "Exact Kirchhoff and charge conservation across all corneal runs",
    )

    base_res = results["normal"]
    tep_err = abs(base_res["intact_tep_mV"] - CORNEA_TARGET_TEP_MV)
    cl_err = abs(base_res["conc_final_mM"]["cl"] - CORNEA_TARGET_CL_MM)
    na_frac_err = abs(baseline.na_current_fraction - CORNEA_TARGET_NA_FRAC) * 100.0
    rec.check(
        "COR2",
        tep_err <= 0.5 and cl_err <= 0.5 and na_frac_err <= 2.0,
        {
            "intact_tep_mV": base_res["intact_tep_mV"],
            "cl_i_mM": base_res["conc_final_mM"]["cl"],
            "na_current_pct": baseline.na_current_fraction * 100.0,
            "vmem_apical_mV": base_res["intact_vmem_apical_mV"],
            "vmem_basolateral_mV": base_res["intact_vmem_basolateral_mV"],
        },
        "TEP 30 +- 0.5 mV, [Cl-]i 35 +- 0.5 mM, Na+ split 50 +- 2%",
        "Intact normal-ATS baseline calibration verified in 3D sheet (zero wound/drug fit)",
    )

    base_j = base_res["wound_current_uA_cm2"]
    base_tep = base_res["intact_tep_mV"]
    predictions_list: list[dict[str, Any]] = []
    for spec in PRIMARY_INTERVENTIONS:
        r = results[spec.id]
        pct = (r["wound_current_uA_cm2"] / base_j - 1.0) * 100.0
        tep_pct = (r["intact_tep_mV"] / base_tep - 1.0) * 100.0
        base_rad = base_res["wound_edge_radial_uA_cm2"]
        rad_pct = (r["wound_edge_radial_uA_cm2"] / base_rad - 1.0) * 100.0
        passed = _check_interval(pct, spec.pass_lo, spec.pass_hi)
        rec.check(
            spec.id,
            passed,
            {
                "predicted_pct": round(pct, 2),
                "measured_pct": spec.measured_pct,
                "wound_current_uA_cm2": round(r["wound_current_uA_cm2"], 3),
                "radial_ring_change_pct": round(rad_pct, 2),
                "intact_tep_mV": round(r["intact_tep_mV"], 2),
                "intact_tep_change_pct": round(tep_pct, 2),
                "conc_final_mM": {k: round(v, 2) for k, v in r["conc_final_mM"].items()},
            },
            spec.tolerance_text,
            spec.detail,
        )
        predictions_list.append(
            {
                "id": spec.id,
                "label": spec.label,
                "short_label": spec.short_label,
                "predicted_pct": round(pct, 2),
                "measured_pct": float(spec.measured_pct or 0.0),
                "measured_sem": float(spec.measured_sem),
                "predicted_uA_cm2": round(r["wound_current_uA_cm2"], 3),
                "radial_ring_change_pct": round(rad_pct, 2),
                "intact_tep_mV": round(r["intact_tep_mV"], 2),
                "intact_tep_change_pct": round(tep_pct, 2),
                "source": spec.source,
            }
        )

    # 7. Populate reported sections (including schema consumed by scripts/build_dashboard.py).
    rec.report(
        "baseline",
        {
            "tep_mV": base_res["intact_tep_mV"],
            "wound_current_uA_cm2": base_res["wound_current_uA_cm2"],
            "wound_edge_radial_uA_cm2": base_res["wound_edge_radial_uA_cm2"],
            "wound_edge_efield_mV_per_mm": base_res["wound_edge_efield_mV_per_mm"],
            "vmem_apical_mV": base_res["intact_vmem_apical_mV"],
            "vmem_basolateral_mV": base_res["intact_vmem_basolateral_mV"],
            "na_i_mM": baseline.na_i_mm,
            "k_i_mM": baseline.k_i_mm,
            "cl_i_mM": baseline.cl_i_mm,
            "na_current_fraction": baseline.na_current_fraction,
            "d_na_apical_m2_s": baseline.d_na_ap,
            "d_cl_apical_m2_s": baseline.d_cl_ap,
            "nkcc_alpha_mol_m2_s": baseline.nkcc_alpha,
            "bundle_path": str(bundle_out),
        },
        "Calibrated intact baseline and untreated corneal wound metrics",
    )
    rec.report(
        "conservation",
        {"max_kcl": all_kcl, "max_charge": all_charge},
        "Maximum Kirchhoff residual and charge error across all corneal simulations",
    )
    rec.report(
        "predictions",
        predictions_list,
        "Frozen held-out pharmacological predictions vs. Reid 2005 / Vieira 2011",
    )

    controls_out = {}
    for spec in CONTROL_INTERVENTIONS:
        r = results[spec.id]
        controls_out[spec.id] = {
            "label": spec.label,
            "predicted_pct": round((r["wound_current_uA_cm2"] / base_j - 1.0) * 100.0, 2),
            "wound_current_uA_cm2": round(r["wound_current_uA_cm2"], 3),
            "intact_tep_mV": round(r["intact_tep_mV"], 2),
            "intact_tep_change_pct": round((r["intact_tep_mV"] / base_tep - 1.0) * 100.0, 2),
            "conc_final_mM": {k: round(v, 2) for k, v in r["conc_final_mM"].items()},
        }

    def _sens_deltas(prefix: str) -> dict[str, Any]:
        b = results[f"{prefix}_normal"]
        bj = b["wound_current_uA_cm2"]
        return {
            "baseline_wound_uA_cm2": round(bj, 3),
            "baseline_tep_mV": round(b["intact_tep_mV"], 2),
            "deltas_pct": {
                s.id: round(
                    (results[f"{prefix}_{s.id}"]["wound_current_uA_cm2"] / bj - 1.0) * 100.0,
                    2,
                )
                for s in PRIMARY_INTERVENTIONS
            },
        }

    rec.report(
        "controls_and_sensitivity",
        {
            "controls": controls_out,
            "deep_tear_bath_1000um": _sens_deltas("deep"),
            "rt_1000_ohm_cm2": _sens_deltas("rt1000"),
            "rt_4000_ohm_cm2": _sens_deltas("rt4000"),
            "primary_runs": {k: results[k] for k in primary_keys},
        },
        "Negative control (basolateral ouabain), aminophylline fold sensitivity (2x, 5x), "
        "apical bath depth (1000 um), and tight-junction resistance (1000, 4000 ohm*cm^2) "
        "sensitivities; reported, not judged",
    )
    return rec.save()


def run_cornea_electrodiffusive_study(
    runs_dir: Path,
    workers: int = 6,
) -> Path:
    """Execute preregistered follow-up H2b: ion-resolved GHK electrodiffusive shunts."""
    rec = Record("cornea-electrodiffusive", runs_dir)
    rec.data["note"] = H2B_NOTE

    baseline = calibrate_intact_baseline(rt_ohm_cm2=CORNEA_RT_OHM_CM2)
    normal_spec = InterventionSpec(id="normal", label="Normal ATS control", short_label="Control")
    high_k_spec = InterventionSpec(
        id="high_k_20mM",
        label="High-K+ apical ATS (20 mM K+, 138.2 mM Na+)",
        short_label="High-K+ 20mM",
        apical_bath="high_k",
        source="Vieira 2011 PMC3045448 Fig 4C (K+ efflux reverses to influx in 20 mM K+)",
    )
    na_free_spec = next(s for s in PRIMARY_INTERVENTIONS if s.id == "H2_na_free")
    cl_free_spec = next(s for s in PRIMARY_INTERVENTIONS if s.id == "H2_cl_free")

    # 1. Build all primary H2b electrodiffusive cases (free-solution mobilities, 0 free params).
    cases: dict[str, RunConfig] = {}
    equilibrated: dict[str, dict[str, Any]] = {}

    for spec in (normal_spec, *PRIMARY_INTERVENTIONS, high_k_spec):
        st = equilibrate_intact_column(baseline, spec, electrodiffusive=True)
        equilibrated[spec.id] = asdict(st)
        cases[spec.id] = build_cornea_config(
            f"cornea-h2b-{spec.id}",
            baseline,
            st,
            spec,
            electrodiffusive=True,
        )

    # 2. Reported mechanistic diagnostics (not judged):
    #    (a) anion-selective (10:1) & cation-selective (1:10) tight junctions on asymmetric baths,
    #    (b) acute bath switch (preincubate_s = 0) before [Cl-]i depletes.
    anion_w = {"na": 0.1, "k": 0.1, "ch": 0.1, "cl": 1.0, "m": 1.0, "p": 1.0}
    cation_w = {"na": 1.0, "k": 1.0, "ch": 1.0, "cl": 0.1, "m": 0.1, "p": 0.1}
    for tag, weights in (("tj_anion_10x", anion_w), ("tj_cation_10x", cation_w)):
        for spec in (na_free_spec, cl_free_spec):
            st = equilibrate_intact_column(
                baseline, spec, electrodiffusive=True, tj_ion_weights=weights
            )
            key = f"{tag}_{spec.id}"
            equilibrated[key] = asdict(st)
            cases[key] = build_cornea_config(
                f"cornea-h2b-{key}",
                baseline,
                st,
                spec,
                electrodiffusive=True,
                tj_ion_weights=weights,
            )

    for spec in (na_free_spec, cl_free_spec):
        st = equilibrate_intact_column(baseline, spec, preincubate_s=0.0, electrodiffusive=True)
        key = f"acute0s_{spec.id}"
        equilibrated[key] = asdict(st)
        cases[key] = build_cornea_config(
            f"cornea-h2b-{key}",
            baseline,
            st,
            spec,
            electrodiffusive=True,
        )

    # 3. Freeze & persist every SHA-256 config hash BEFORE running any 3D simulation.
    rec.data["baseline_calibration"] = asdict(baseline)
    rec.data["frozen_config_sha256"] = {k: _sha256_cfg(cfg) for k, cfg in cases.items()}
    rec.data["equilibrated_intact_states"] = equilibrated
    rec.save()

    # 4. Run all 3D simulations in parallel.
    payload = [(k, cfg.model_dump_json()) for k, cfg in cases.items()]
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    results: dict[str, dict[str, Any]] = {}
    with ProcessPoolExecutor(min(workers, len(payload))) as pool:
        for k, res in pool.map(_run_case_worker, payload):
            results[k] = res

    # 5. Evaluate all 6 preregistered H2b checks.
    all_kcl = max(r["max_kcl_residual"] for r in results.values())
    all_charge = max(r["max_charge_error"] for r in results.values())
    rec.check(
        "H2b_conservation",
        all_kcl <= 1e-9 and all_charge <= 1e-6,
        {"max_kcl_residual": all_kcl, "max_charge_error": all_charge, "runs": len(results)},
        "KCL <= 1e-9, charge <= 1e-6",
        "Exact Kirchhoff and charge conservation across all electrodiffusive corneal runs",
    )

    # Compare symmetric-bath runs against frozen Ohmic H2 record (never self-compare!).
    sym_ok, sym_payload = evaluate_symmetric_invariance(results, runs_dir)
    rec.check(
        "H2b_symmetric_invariance",
        sym_ok,
        sym_payload,
        "every symmetric-bath wound current within +-0.1% of Ohmic H2 (reference required)",
        "Analytical Ohmic limit of ion-resolved GHK shunts on symmetric baths",
    )

    base_res = results["normal"]
    base_j = base_res["wound_current_uA_cm2"]
    na_pct = (results["H2_na_free"]["wound_current_uA_cm2"] / base_j - 1.0) * 100.0
    cl_pct = (results["H2_cl_free"]["wound_current_uA_cm2"] / base_j - 1.0) * 100.0

    rec.check(
        "H2b_na_free",
        -85.0 <= na_pct <= -35.0,
        {
            "predicted_pct": round(na_pct, 2),
            "measured_pct": -60.5,
            "wound_current_uA_cm2": round(results["H2_na_free"]["wound_current_uA_cm2"], 3),
            "wound_center_uA_cm2": round(results["H2_na_free"]["wound_center_uA_cm2"], 3),
            "wound_edge_shunt_uA_cm2": round(results["H2_na_free"]["wound_edge_shunt_uA_cm2"], 3),
            "intact_tep_mV": round(results["H2_na_free"]["intact_tep_mV"], 2),
        },
        "-85% to -35% (measured -60.5%)",
        "Na+-free apical ATS with ion-resolved GHK tight junctions and wound shunt",
    )
    rec.check(
        "H2b_cl_free",
        cl_pct >= 40.0,
        {
            "predicted_pct": round(cl_pct, 2),
            "measured_pct": 137.0,
            "wound_current_uA_cm2": round(results["H2_cl_free"]["wound_current_uA_cm2"], 3),
            "wound_center_uA_cm2": round(results["H2_cl_free"]["wound_center_uA_cm2"], 3),
            "wound_edge_shunt_uA_cm2": round(results["H2_cl_free"]["wound_edge_shunt_uA_cm2"], 3),
            "wound_edge_efield_mV_per_mm": round(
                results["H2_cl_free"]["wound_edge_efield_mV_per_mm"], 3
            ),
            "intact_tep_mV": round(results["H2_cl_free"]["intact_tep_mV"], 2),
        },
        ">= +40% (measured +137%)",
        "Cl--free apical ATS with ion-resolved GHK shunts (zero free parameters)",
    )

    cl_flux_norm = base_res["wound_ion_flux_nmol_cm2_s"]["cl"]
    cl_share_norm = base_res["wound_ion_current_share"]["cl"]
    na_share_norm = base_res["wound_ion_current_share"]["na"]
    rec.check(
        "H2b_cl_influx",
        cl_flux_norm < 0.0 and cl_share_norm > 0.50 and cl_share_norm > na_share_norm,
        {
            "cl_outward_flux_nmol_cm2_s": round(cl_flux_norm, 3),
            "na_outward_flux_nmol_cm2_s": round(base_res["wound_ion_flux_nmol_cm2_s"]["na"], 3),
            "k_outward_flux_nmol_cm2_s": round(base_res["wound_ion_flux_nmol_cm2_s"]["k"], 3),
            "cl_current_share": round(cl_share_norm, 4),
            "na_current_share": round(na_share_norm, 4),
        },
        "inward Cl- flux (< 0 outward) carrying > 50% of outward wound current",
        "Untouched Vieira 2011 (Fig 6, 7B) ion-specific wound flux direction & Cl- dominance",
    )

    k_flux_norm = base_res["wound_ion_flux_nmol_cm2_s"]["k"]
    k_flux_highk = results["high_k_20mM"]["wound_ion_flux_nmol_cm2_s"]["k"]
    rec.check(
        "H2b_high_k_reversal",
        k_flux_norm > 0.0 and k_flux_highk < 0.0,
        {
            "normal_5mM_k_outward_nmol_cm2_s": round(k_flux_norm, 3),
            "high_k_20mM_k_outward_nmol_cm2_s": round(k_flux_highk, 3),
            "high_k_wound_current_pct": round(
                (results["high_k_20mM"]["wound_current_uA_cm2"] / base_j - 1.0) * 100.0, 2
            ),
        },
        "normal 5.1 mM K+ flux outward (> 0) reversing to inward (< 0) in 20 mM K+ ATS",
        "Untouched Vieira 2011 (Fig 4C) high-K+ wound flux reversal test (zero free parameters)",
    )

    # 6. Reported mechanistic diagnostics (selectivity bracket & acute switch).
    def _delta(key: str) -> dict[str, Any]:
        r = results[key]
        return {
            "predicted_pct": round((r["wound_current_uA_cm2"] / base_j - 1.0) * 100.0, 2),
            "wound_current_uA_cm2": round(r["wound_current_uA_cm2"], 3),
            "wound_center_uA_cm2": round(r["wound_center_uA_cm2"], 3),
            "wound_edge_shunt_uA_cm2": round(r["wound_edge_shunt_uA_cm2"], 3),
            "intact_tep_mV": round(r["intact_tep_mV"], 2),
            "cl_i_mM": round(r["conc_final_mM"]["cl"], 2),
        }

    rec.report(
        "diagnostics",
        {
            "free_solution": {
                "normal": _delta("normal"),
                "H2_na_free": _delta("H2_na_free"),
                "H2_cl_free": _delta("H2_cl_free"),
                "high_k_20mM": _delta("high_k_20mM"),
            },
            "tj_anion_10x": {
                "H2_na_free": _delta("tj_anion_10x_H2_na_free"),
                "H2_cl_free": _delta("tj_anion_10x_H2_cl_free"),
            },
            "tj_cation_10x": {
                "H2_na_free": _delta("tj_cation_10x_H2_na_free"),
                "H2_cl_free": _delta("tj_cation_10x_H2_cl_free"),
            },
            "acute_0s_switch": {
                "H2_na_free": _delta("acute0s_H2_na_free"),
                "H2_cl_free": _delta("acute0s_H2_cl_free"),
            },
            "normal_ion_fluxes_nmol_cm2_s": base_res["wound_ion_flux_nmol_cm2_s"],
            "normal_ion_current_share": base_res["wound_ion_current_share"],
            "high_k_ion_fluxes_nmol_cm2_s": results["high_k_20mM"]["wound_ion_flux_nmol_cm2_s"],
        },
        "Mechanistic diagnostics: TJ selectivity bracket (10:1 anion vs cation), acute vs 30-min "
        "bath switch, and ion-resolved wound fluxes; reported, not judged",
    )
    return rec.save()


PROBE_NOTE = (
    "VP1-VP3 tolerances were fixed in docs/plan.md (Corneal vibrating-probe 3D forward model) "
    "before implementing or running. Prior H2/H2b/C3-C4 records untouched."
)
PROBE_GEOMETRIES: tuple[tuple[str, float, float], ...] = (
    ("s25_h50", 25.0, 50.0),
    ("s50_h50", 50.0, 50.0),
    ("s100_h50", 100.0, 50.0),
    ("s50_h25", 50.0, 25.0),
    ("s50_h100", 50.0, 100.0),
)


def _run_probe_case_worker(case: tuple[str, str]) -> tuple[str, dict[str, Any]]:
    from episolver.instrument import (
        VibratingProbeSpec,
        cornea_vibrating_probe,
        lift_bath_potential_3d,
    )

    key, payload = case
    cfg = RunConfig.model_validate_json(payload)
    tissue = build_tissue(cfg)
    model = Epithelium(cfg, tissue)
    frames, _ = model.run()
    obs = measure_cornea_observables(model, frames)
    phi_ap = frames[-1].data["phi_bath_apical"]
    probes: dict[str, Any] = {}
    for gname, standoff, height in PROBE_GEOMETRIES:
        probes[gname] = cornea_vibrating_probe(
            model,
            phi_ap,
            VibratingProbeSpec(standoff_um=standoff, height_um=height, excursion_um=30.0),
        )
    obs["vibrating_probe"] = probes

    # Exact depth-average consistency audit via 32-point Gauss-Legendre quadrature over (0, H].
    if key == "normal":
        depth = float(cfg.baths.apical_thickness_um)
        nodes, weights = np.polynomial.legendre.leggauss(32)
        zs = 0.5 * depth * (nodes + 1.0)
        ws = 0.5 * weights
        accum = np.zeros_like(phi_ap)
        for z_val, w_val in zip(zs, ws, strict=True):
            phi_z, _ = lift_bath_potential_3d(
                phi_ap, float(model.grid.spacing_um), depth, float(z_val)
            )
            accum += float(w_val) * phi_z
        denom = max(float(np.max(np.abs(phi_ap))), 1e-30)
        obs["laplace_depth_avg_rel_err"] = float(np.max(np.abs(accum - phi_ap)) / denom)
    return key, obs


def run_cornea_probe_study(
    runs_dir: Path,
    workers: int = 6,
    c3_fmax: float = 3.2538,
    c4_fmax: float = 7.0778,
) -> Path:
    """Preregistered corneal 3D vibrating-probe forward-model study (VP1-VP3)."""
    rec = Record("cornea-probe-forward", runs_dir)
    rec.data["note"] = PROBE_NOTE

    baseline = calibrate_intact_baseline(rt_ohm_cm2=CORNEA_RT_OHM_CM2)
    normal_spec = InterventionSpec(id="normal", label="Normal ATS control", short_label="Control")
    cases: dict[str, RunConfig] = {}

    def _add(
        key: str,
        spec: InterventionSpec,
        *,
        ext_cl_fmax: float = 1.0,
        ext_na_fmax: float = 1.0,
    ) -> None:
        st = equilibrate_intact_column(
            baseline,
            spec,
            electrodiffusive=True,
            ext_cl_fmax=ext_cl_fmax,
            ext_na_fmax=ext_na_fmax,
        )
        cases[key] = build_cornea_config(
            f"cornea-vp-{key}",
            baseline,
            st,
            spec,
            electrodiffusive=True,
            ext_cl_fmax=ext_cl_fmax,
            ext_na_fmax=ext_na_fmax,
        )

    _add("normal", normal_spec)
    for spec in PRIMARY_INTERVENTIONS:
        _add(spec.id, spec)

    combo_specs = (
        InterventionSpec(
            id="cl_free",
            label="Cl--free ATS",
            short_label="Cl--free",
            apical_bath="cl_free",
        ),
        InterventionSpec(
            id="cl_free_dids",
            label="Cl--free ATS + 200 uM DIDS",
            short_label="Cl--free+DIDS",
            apical_bath="cl_free",
            d_cl_scale=0.0,
        ),
        InterventionSpec(
            id="cl_free_furo",
            label="Cl--free ATS + 20 uM furosemide",
            short_label="Cl--free+Furo",
            apical_bath="cl_free",
            nkcc_scale=0.0,
        ),
        InterventionSpec(
            id="cl_free_amil",
            label="Cl--free ATS + apical ENaC block",
            short_label="Cl--free+Amil",
            apical_bath="cl_free",
            d_na_scale=0.0,
        ),
    )
    for spec in combo_specs:
        _add(f"C3_{spec.id}", spec, ext_cl_fmax=c3_fmax)
        _add(f"C4_{spec.id}", spec, ext_na_fmax=c4_fmax)

    rec.data["frozen_config_sha256"] = {k: _sha256_cfg(c) for k, c in cases.items()}
    rec.save()

    payload = [(k, cfg.model_dump_json()) for k, cfg in cases.items()]
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    with ProcessPoolExecutor(max_workers=min(workers, len(payload))) as pool:
        results = dict(pool.map(_run_probe_case_worker, payload))

    max_kcl = max(r["max_kcl_residual"] for r in results.values())
    max_chg = max(r["max_charge_error"] for r in results.values())
    depth_err = float(results["normal"]["laplace_depth_avg_rel_err"])
    ok_vp1 = depth_err <= 1e-12 and max_kcl <= 1e-9 and max_chg <= 1e-6
    rec.check(
        "VP1_laplace_invariance",
        ok_vp1,
        {
            "laplace_depth_avg_rel_err": depth_err,
            "max_kcl_residual": max_kcl,
            "max_charge_error": max_chg,
            "runs": len(results),
            "normal_s50_h50_j_3d_uA_cm2": round(
                results["normal"]["vibrating_probe"]["s50_h50"]["j_radial_3d_uA_cm2"], 3
            ),
            "normal_s50_h50_j_2d_uA_cm2": round(
                results["normal"]["vibrating_probe"]["s50_h50"]["j_radial_2d_uA_cm2"], 3
            ),
            "normal_shunt_uA_cm2": round(results["normal"]["wound_current_uA_cm2"], 3),
        },
        "depth-avg Laplace error <= 1e-12, KCL <= 1e-9, charge <= 1e-6",
        "Exact 3D finite-depth Laplace lifting consistency and solver conservation",
    )

    def _pct_probe(key: str, gname: str = "s50_h50", mode: str = "j_radial_3d_uA_cm2") -> float:
        base = float(results["normal"]["vibrating_probe"][gname][mode])
        val = float(results[key]["vibrating_probe"][gname][mode])
        return (val / base - 1.0) * 100.0

    def _pct_shunt(key: str) -> float:
        base = float(results["normal"]["wound_current_uA_cm2"])
        return (float(results[key]["wound_current_uA_cm2"]) / base - 1.0) * 100.0

    h2b_rows = []
    passing_5_ok = True
    for spec in PRIMARY_INTERVENTIONS:
        p3d = _pct_probe(spec.id, "s50_h50", "j_radial_3d_uA_cm2")
        p2d = _pct_probe(spec.id, "s50_h50", "j_radial_2d_uA_cm2")
        shunt = _pct_shunt(spec.id)
        tep = (
            results[spec.id]["intact_tep_mV"] / results["normal"]["intact_tep_mV"] - 1.0
        ) * 100.0
        in_bounds = _check_interval(p3d, spec.pass_lo, spec.pass_hi)
        if spec.id != "H2_cl_free" and not in_bounds:
            passing_5_ok = False
        h2b_rows.append(
            {
                "id": spec.id,
                "label": spec.label,
                "measured_pct": spec.measured_pct,
                "tep_0d_pct": round(tep, 2),
                "shunt_pct": round(shunt, 2),
                "probe_2d_s50_pct": round(p2d, 2),
                "probe_3d_s50_h50_pct": round(p3d, 2),
                "probe_3d_s25_h50_pct": round(_pct_probe(spec.id, "s25_h50"), 2),
                "probe_3d_s100_h50_pct": round(_pct_probe(spec.id, "s100_h50"), 2),
                "probe_3d_s50_h25_pct": round(_pct_probe(spec.id, "s50_h25"), 2),
                "probe_3d_s50_h100_pct": round(_pct_probe(spec.id, "s50_h100"), 2),
                "in_h2_bounds": in_bounds,
                "sigma_ap_ratio": round(
                    results[spec.id]["vibrating_probe"]["s50_h50"]["sigma_ap_S_per_m"]
                    / results["normal"]["vibrating_probe"]["s50_h50"]["sigma_ap_S_per_m"],
                    4,
                ),
            }
        )
    cl_free_probe_pct = _pct_probe("H2_cl_free", "s50_h50")
    ok_vp2 = passing_5_ok and cl_free_probe_pct < 40.0
    rec.check(
        "VP2_h2b_probe_robustness",
        ok_vp2,
        {
            "passing_5_all_inside_bounds": passing_5_ok,
            "cl_free_probe_3d_s50_h50_pct": round(cl_free_probe_pct, 2),
            "cl_free_shunt_pct": round(_pct_shunt("H2_cl_free"), 2),
            "aminophylline_probe_3d_s50_h50_pct": round(
                _pct_probe("H2_aminophylline", "s50_h50"), 2
            ),
            "aminophylline_0d_tep_pct": round(
                (
                    results["H2_aminophylline"]["intact_tep_mV"]
                    / results["normal"]["intact_tep_mV"]
                    - 1.0
                )
                * 100.0,
                2,
            ),
        },
        "all 5 passing H2 drugs stay in bounds under 3D probe; passive Cl--free < +40%",
        "Verifies H2b verdicts are robust to 3D fluid probe standoff and height",
    )

    c3c4_probe: dict[str, Any] = {}
    ok_vp3 = True
    for assay in ("cl_free_dids", "cl_free_furo", "cl_free_amil"):
        per_standoff = {}
        for gname in ("s25_h50", "s50_h50", "s100_h50"):
            v_c3 = _pct_probe(f"C3_{assay}", gname)
            v_c4 = _pct_probe(f"C4_{assay}", gname)
            sep = abs(v_c3 - v_c4)
            opp_sign = (v_c3 * v_c4) < 0.0
            if not (opp_sign and sep >= 100.0):
                ok_vp3 = False
            per_standoff[gname] = {
                "C3_pct": round(v_c3, 2),
                "C4_pct": round(v_c4, 2),
                "separation_pp": round(sep, 2),
                "opposite_sign": opp_sign,
            }
        c3c4_probe[assay] = per_standoff
    rec.check(
        "VP3_c3c4_probe_separation",
        ok_vp3,
        {
            "c3_fmax": c3_fmax,
            "c4_fmax": c4_fmax,
            "C3_cl_free_probe_s50_h50_pct": round(_pct_probe("C3_cl_free", "s50_h50"), 2),
            "C4_cl_free_probe_s50_h50_pct": round(_pct_probe("C4_cl_free", "s50_h50"), 2),
            "assays": c3c4_probe,
        },
        "opposite sign and >= 100 pp C3 vs C4 separation on DIDS/furo/amil at 25-100 um",
        "Confirms 3D vibrating-probe readout preserves decisive C3 vs C4 discrimination",
    )

    rec.report(
        "h2b_probe_comparison",
        h2b_rows,
        "H2b comparison across 0D intact TEP, whole-wound shunt, 2D probe, and 3D lifted probe",
    )
    rec.report(
        "standoff_profile_normal",
        {
            gname: {
                "standoff_um": s,
                "height_um": h,
                "j_radial_3d_uA_cm2": round(
                    results["normal"]["vibrating_probe"][gname]["j_radial_3d_uA_cm2"], 3
                ),
                "j_radial_2d_uA_cm2": round(
                    results["normal"]["vibrating_probe"][gname]["j_radial_2d_uA_cm2"], 3
                ),
                "j_vertical_3d_uA_cm2": round(
                    results["normal"]["vibrating_probe"][gname]["j_vertical_3d_uA_cm2"], 3
                ),
                "e_radial_3d_mV_per_mm": round(
                    results["normal"]["vibrating_probe"][gname]["e_radial_3d_mV_per_mm"], 3
                ),
            }
            for gname, s, h in PROBE_GEOMETRIES
        },
        "Normal ATS vibrating-probe apparent current across radial standoffs & bath heights",
    )
    return rec.save()
