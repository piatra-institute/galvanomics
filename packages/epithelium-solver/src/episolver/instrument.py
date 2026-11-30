"""Forward models that turn solver output into instrument observables.

The implemented field-imager model is deliberately narrow: it is the one-dimensional,
subsurface-potential boxcar surrogate described in ``docs/plan.md``. It averages potential in
x before differentiation; it does not average the already-computed electric field. The current
80 um-wide mouse domain cannot represent the imager's 700 um transverse footprint, and the ECS
mesh does not include the 150 um air standoff. Those two effects are therefore not claimed here.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

from episolver.skin_physics import EPIDERMIS

if TYPE_CHECKING:
    from episolver.skin_physics import Frame, SkinModel

IMAGER_PROBE_WIDTH_UM = 320.0
IMAGER_SCAN_X_UM = np.arange(20.0, 401.0, 20.0)
IMAGER_BANDS_UM = ((20.0, 100.0), (200.0, 400.0))
BFI_SOURCE = "Nuccitelli et al. 2008, PMC3086402, Materials and Methods"
BFI_MODEL = "rectangular_kelvin_probe_surface_average"
BFI_Y_ASSUMPTION = (
    "The simulated incision and anatomy are statistically homogeneous along y. The collapsed "
    "x profile is extended uniformly over the 700 um transverse footprint rather than tiling "
    "the 80 um computational domain. Transverse anatomical fluctuations are not represented."
)
BFI_STANDOFF_ASSUMPTION = (
    "Ideal Kelvin-null surface-potential detection at the reported operating point. The 150 um "
    "closest approach and 180 um vibration are acquisition metadata, not an electrostatic "
    "low-pass correction. Nuccitelli 2008 reports effective surface-potential detection with "
    "90 um vibration amplitude at this gap; sensitivity, film and work-function artifacts are "
    "not modelled."
)


@dataclass(frozen=True)
class BfiSpec:
    """Flat vibrating Kelvin probe used by Nuccitelli et al. 2008."""

    width_x_um: float = 320.0
    width_y_um: float = 700.0
    closest_approach_um: float = 150.0
    displacement_um: float = 180.0
    frequency_hz: float = 70.0

    def __post_init__(self) -> None:
        for name in ("width_x_um", "width_y_um", "closest_approach_um", "displacement_um"):
            value = getattr(self, name)
            if not np.isfinite(value) or value <= 0:
                raise ValueError(f"{name} must be positive and finite")
        if not np.isfinite(self.frequency_hz) or self.frequency_hz <= 0:
            raise ValueError("frequency_hz must be positive and finite")


BFI = BfiSpec()
SUBSURFACE_BOXCAR_MODEL = "1d_subsurface_potential_boxcar"
SUBSURFACE_BOXCAR_LIMITATIONS = (
    "Potential is averaged over the simulated epidermal y/z nodes beneath the corneum and "
    "over a rectangular x footprint, mirrored at the wound centre. The 700 um transverse "
    "footprint, 150 um standoff, and experimental scan spacing are not modelled. Scan points "
    "are analysis positions, not a recovered 2008 acquisition grid."
)


def _axis(values: np.ndarray, name: str) -> np.ndarray:
    axis = np.asarray(values, dtype=float)
    if axis.ndim != 1 or len(axis) < 2 or not np.all(np.isfinite(axis)):
        raise ValueError(f"{name} must be a finite one-dimensional array with at least 2 nodes")
    if not np.all(np.diff(axis) > 0):
        raise ValueError(f"{name} must be strictly increasing")
    return axis


def dual_weights(nodes_um: np.ndarray) -> np.ndarray:
    """Physical widths of the dual cells around nodes on a nonuniform one-dimensional grid."""
    nodes_um = _axis(nodes_um, "nodes_um")
    mids = 0.5 * (nodes_um[1:] + nodes_um[:-1])
    return np.diff(np.concatenate(([nodes_um[0]], mids, [nodes_um[-1]])))


def _primitive(xs: np.ndarray, values: np.ndarray, points: np.ndarray) -> np.ndarray:
    """Antiderivative of a piecewise-linear sampled function, evaluated at ``points``."""
    dx = np.diff(xs)
    slopes = np.diff(values) / dx
    cumulative = np.concatenate(([0.0], np.cumsum(0.5 * (values[:-1] + values[1:]) * dx)))
    indices = np.clip(np.searchsorted(xs, points, side="right") - 1, 0, len(xs) - 2)
    delta = points - xs[indices]
    return cumulative[indices] + values[indices] * delta + 0.5 * slopes[indices] * delta**2


def _interval_mean(
    xs: np.ndarray, values: np.ndarray, lo: np.ndarray | float, hi: np.ndarray | float
) -> np.ndarray:
    lo, hi = np.broadcast_arrays(np.asarray(lo, dtype=float), np.asarray(hi, dtype=float))
    if np.any(hi <= lo):
        raise ValueError("integration intervals must have positive width")
    result = (_primitive(xs, values, hi) - _primitive(xs, values, lo)) / (hi - lo)
    outside = (lo < xs[0]) | (hi > xs[-1])
    return np.where(outside, np.nan, result)


def boxcar_potential(
    xs_um: np.ndarray,
    potential: np.ndarray,
    scan_x_um: np.ndarray,
    width_um: float,
    mirror_x_um: float | None = None,
) -> np.ndarray:
    """Average potential over an x-directed boxcar using physical-coordinate quadrature.

    Potential is interpolated linearly between nodes, so linear fields are integrated exactly
    even on a graded grid. A footprint extending beyond an unmirrored boundary returns NaN
    instead of being silently truncated and renormalized. Mirroring is supported at either end
    of the axis and represents even symmetry about that boundary.
    """
    xs_um = _axis(xs_um, "xs_um")
    potential = np.asarray(potential, dtype=float)
    if potential.shape != xs_um.shape or not np.all(np.isfinite(potential)):
        raise ValueError("potential must be finite and have the same shape as xs_um")
    scan_x_um = np.asarray(scan_x_um, dtype=float)
    if scan_x_um.ndim != 1 or not np.all(np.isfinite(scan_x_um)):
        raise ValueError("scan_x_um must be a finite one-dimensional array")
    if not np.isfinite(width_um) or width_um <= 0:
        raise ValueError("width_um must be positive and finite")

    if mirror_x_um is not None:
        if not np.isfinite(mirror_x_um):
            raise ValueError("mirror_x_um must be finite")
        if np.isclose(xs_um[0], mirror_x_um):
            xs_um = np.concatenate((2 * mirror_x_um - xs_um[:0:-1], xs_um))
            potential = np.concatenate((potential[:0:-1], potential))
        elif np.isclose(xs_um[-1], mirror_x_um):
            xs_um = np.concatenate((xs_um, 2 * mirror_x_um - xs_um[-2::-1]))
            potential = np.concatenate((potential, potential[-2::-1]))
        else:
            raise ValueError("mirror_x_um must coincide with either end of xs_um")

    half = 0.5 * width_um
    return _interval_mean(xs_um, potential, scan_x_um - half, scan_x_um + half)


def rectangular_probe_potential(
    xs_um: np.ndarray,
    ys_um: np.ndarray,
    potential: np.ndarray,
    scan_x_um: np.ndarray,
    scan_y_um: np.ndarray,
    spec: BfiSpec = BFI,
    mirror_x_um: float | None = None,
) -> np.ndarray:
    """Area-average a surface potential over the rectangular probe at each scan position.

    The sampled surface uses bilinear interpolation. Integration is separable, exact for
    bilinear patches, and uses physical coordinates on both axes. Returned shape is
    ``(len(scan_y_um), len(scan_x_um))``. Any footprint crossing an unmirrored boundary is an
    error rather than a partially sampled measurement.
    """
    xs_um, ys_um = _axis(xs_um, "xs_um"), _axis(ys_um, "ys_um")
    potential = np.asarray(potential, dtype=float)
    if potential.shape != (len(ys_um), len(xs_um)) or not np.all(np.isfinite(potential)):
        raise ValueError("potential must be finite with shape (len(ys_um), len(xs_um))")
    scan_x_um = np.asarray(scan_x_um, dtype=float)
    scan_y_um = np.asarray(scan_y_um, dtype=float)
    if scan_x_um.ndim != 1 or scan_y_um.ndim != 1:
        raise ValueError("scan coordinates must be one-dimensional")
    if not np.all(np.isfinite(scan_x_um)) or not np.all(np.isfinite(scan_y_um)):
        raise ValueError("scan coordinates must be finite")

    along_x = np.stack(
        [
            boxcar_potential(xs_um, row, scan_x_um, spec.width_x_um, mirror_x_um=mirror_x_um)
            for row in potential
        ]
    )
    if not np.all(np.isfinite(along_x)):
        raise ValueError("an x footprint crosses an unmirrored boundary")
    result = np.stack(
        [
            boxcar_potential(ys_um, along_x[:, i], scan_y_um, spec.width_y_um)
            for i in range(len(scan_x_um))
        ],
        axis=1,
    )
    if not np.all(np.isfinite(result)):
        raise ValueError("a y footprint crosses the domain boundary")
    return result


@dataclass(frozen=True)
class ProbeScan:
    """A potential-first probe scan; field units V/m and mV/mm are numerically identical."""

    x_um: np.ndarray
    potential_mV: np.ndarray
    field_x_mV_per_mm: np.ndarray
    toward_wound_mV_per_mm: np.ndarray
    wound_x_um: float

    def band_mean(self, lo_um: float, hi_um: float) -> float:
        """Mean signed toward-wound field over a scan band, integrated on the scan grid."""
        if not np.all(np.isfinite(self.toward_wound_mV_per_mm)):
            raise ValueError("cannot reduce a scan with an incomplete probe footprint")
        value = _interval_mean(self.x_um, self.toward_wound_mV_per_mm, float(lo_um), float(hi_um))
        return float(value)


def potential_first_scan(
    xs_um: np.ndarray,
    potential_v: np.ndarray,
    scan_x_um: np.ndarray,
    width_um: float,
    wound_x_um: float,
    mirror_at_wound: bool = False,
) -> ProbeScan:
    """Average extracellular potential, then differentiate to obtain the reported field."""
    scan_x_um = _axis(scan_x_um, "scan_x_um")
    averaged_v = boxcar_potential(
        xs_um,
        potential_v,
        scan_x_um,
        width_um,
        mirror_x_um=wound_x_um if mirror_at_wound else None,
    )
    potential_mv = averaged_v * 1e3
    # mV / um * 1000 um/mm = mV/mm; E_x = -grad(phi).
    field_x = -np.gradient(potential_mv, scan_x_um) * 1e3
    if mirror_at_wound:
        # Even potential has odd E_x; a one-sided np.gradient at the mirror would miss this.
        field_x[np.isclose(scan_x_um, wound_x_um)] = 0.0
    toward = -field_x * np.sign(scan_x_um - wound_x_um)
    return ProbeScan(scan_x_um, potential_mv, field_x, toward, float(wound_x_um))


def beneath_corneum_profile(
    phi_v: np.ndarray,
    region: np.ndarray,
    xs_um: np.ndarray,
    ys_um: np.ndarray,
    zs_um: np.ndarray,
    tight_junction_z_um: float,
) -> np.ndarray:
    """Volume-weighted epidermal potential beneath the corneum, collapsed to one value per x."""
    xs_um, ys_um, zs_um = (
        _axis(a, name) for a, name in ((xs_um, "xs_um"), (ys_um, "ys_um"), (zs_um, "zs_um"))
    )
    phi_v = np.asarray(phi_v, dtype=float)
    region = np.asarray(region)
    shape = (len(zs_um), len(ys_um), len(xs_um))
    if phi_v.shape != shape or region.shape != shape:
        raise ValueError(f"phi_v and region must both have shape {shape}")
    if not np.all(np.isfinite(phi_v)):
        raise ValueError("phi_v must be finite")

    z = zs_um[:, None, None]
    selected = (region == EPIDERMIS) & (z > tight_junction_z_um + 0.1)
    weights = (
        dual_weights(zs_um)[:, None, None]
        * dual_weights(ys_um)[None, :, None]
        * dual_weights(xs_um)[None, None, :]
    )
    weights = weights * selected
    denominator = weights.sum(axis=(0, 1))
    if np.any(denominator <= 0):
        raise ValueError("every x node needs epidermal potential beneath the corneum")
    return (phi_v * weights).sum(axis=(0, 1)) / denominator


def skin_boxcar_scan(
    model: SkinModel,
    frame: Frame,
    scan_x_um: np.ndarray = IMAGER_SCAN_X_UM,
    width_um: float = IMAGER_PROBE_WIDTH_UM,
    region_frame: Frame | None = None,
) -> ProbeScan:
    """Apply the documented 1D imager surrogate to a skin frame at runtime.

    Pass the intact frame as ``region_frame`` when evaluating a wounded frame. The cut changes
    region labels to wound fluid, but the imager surrogate still samples the same subsurface
    spatial band before and after wounding.
    """
    profile = beneath_corneum_profile(
        frame.data["phi_ecs"],
        (region_frame or frame).data["region"],
        model.grid.xs,
        model.grid.ys,
        model.grid.zs,
        model.tj_z,
    )
    wound_x = model.config.skin.wound.x_um
    return potential_first_scan(
        model.grid.xs,
        profile,
        scan_x_um,
        width_um,
        wound_x,
        mirror_at_wound=True,
    )


def _summary(scan: ProbeScan, bands: dict[str, tuple[float, float]] | None = None) -> dict:
    bands = bands or {
        "field_20_100": (20.0, 100.0),
        "field_200_400": (200.0, 400.0),
    }
    return {
        "scan_x_um": scan.x_um,
        "potential_mV": scan.potential_mV,
        "field_x_mV_per_mm": scan.field_x_mV_per_mm,
        "toward_wound_mV_per_mm": scan.toward_wound_mV_per_mm,
    } | {name: scan.band_mean(lo, hi) for name, (lo, hi) in bands.items()}


def bfi_scan_summary(
    scan: ProbeScan,
    spec: BfiSpec = BFI,
    bands: dict[str, tuple[float, float]] | None = None,
) -> dict:
    """Attach the instrument definition and assumptions to a computed BFI scan."""
    return {
        "model": BFI_MODEL,
        "source": BFI_SOURCE,
        "probe_width_x_um": spec.width_x_um,
        "probe_width_y_um": spec.width_y_um,
        "closest_approach_um": spec.closest_approach_um,
        "vibration_displacement_um": spec.displacement_um,
        "vibration_frequency_hz": spec.frequency_hz,
        "y_assumption": BFI_Y_ASSUMPTION,
        "standoff_assumption": BFI_STANDOFF_ASSUMPTION,
        "scan_spacing_note": "Analysis positions, not a recovered 2008 acquisition grid.",
    } | _summary(scan, bands)


def skin_boxcar_summary(model: SkinModel, frame: Frame, region_frame: Frame) -> dict:
    """JSON-compatible 1D surrogate output for the existing H1/R1 near and far bands."""
    scan = skin_boxcar_scan(model, frame, region_frame=region_frame)
    return {
        "model": SUBSURFACE_BOXCAR_MODEL,
        "limitations": SUBSURFACE_BOXCAR_LIMITATIONS,
        "probe_width_x_um": IMAGER_PROBE_WIDTH_UM,
    } | _summary(scan)


def skin_bfi_summary(
    model: SkinModel,
    frame: Frame,
    region_frame: Frame,
    scan_x_um: np.ndarray = IMAGER_SCAN_X_UM,
    spec: BfiSpec = BFI,
) -> dict:
    """Forward-model the rectangular BFI on the outer epidermal conductive surface.

    A y-invariant surface makes the normalized 700 um transverse integral drop out. Use
    ``rectangular_probe_potential`` directly for a genuinely two-dimensional surface and a
    domain large enough to contain the complete footprint.
    """
    scan = skin_boxcar_scan(
        model,
        frame,
        scan_x_um=scan_x_um,
        width_um=spec.width_x_um,
        region_frame=region_frame,
    )
    return bfi_scan_summary(scan, spec)
