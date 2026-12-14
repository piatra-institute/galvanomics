"""Unit tests for the 3D finite-depth Laplace corneal vibrating-probe forward operator."""

from __future__ import annotations

import numpy as np
import pytest

from episolver.cornea import (
    CORNEA_RT_OHM_CM2,
    InterventionSpec,
    build_cornea_config,
    calibrate_intact_baseline,
    equilibrate_intact_column,
)
from episolver.geometry import build_tissue
from episolver.instrument import (
    VibratingProbeSpec,
    cornea_vibrating_probe,
    lift_bath_potential_3d,
)
from episolver.params import TimeSpec
from episolver.solver import Epithelium


def test_laplace_lifting_exact_single_mode_depth_average_and_top_neumann() -> None:
    ny, nx = 21, 25
    spacing_um = 20.0
    depth_um = 200.0
    m_mode, n_mode = 2, 3

    jj = np.arange(ny, dtype=float)[:, None]
    ii = np.arange(nx, dtype=float)[None, :]
    phi_2d = np.sin(np.pi * m_mode * jj / (ny - 1)) * np.sin(np.pi * n_mode * ii / (nx - 1))
    # Exact discrete Laplacian eigenvalue for DST-I mode (m_mode, n_mode).
    ky = (2.0 / spacing_um) * np.sin(np.pi * m_mode / (2.0 * (ny - 1)))
    kx = (2.0 / spacing_um) * np.sin(np.pi * n_mode / (2.0 * (nx - 1)))
    u = float(np.hypot(kx, ky) * depth_um)

    # 1. Exact single-mode analytical match at z = 50 um.
    z_um = 50.0
    phi_3d, neg_dz = lift_bath_potential_3d(phi_2d, spacing_um, depth_um, z_um)
    expected_mult = u * np.cosh(u * (1.0 - z_um / depth_um)) / np.sinh(u)
    assert np.allclose(phi_3d, phi_2d * expected_mult, atol=1e-13, rtol=1e-13)

    # 2. Insulating air-tear top surface (z = depth_um): vertical derivative is identically zero.
    _, neg_dz_top = lift_bath_potential_3d(phi_2d, spacing_um, depth_um, depth_um)
    assert float(np.max(np.abs(neg_dz_top))) <= 1e-12

    # 3. Exact depth-average consistency over (0, depth_um] via 32-pt Gauss-Legendre quadrature.
    nodes, weights = np.polynomial.legendre.leggauss(32)
    zs = 0.5 * depth_um * (nodes + 1.0)
    ws = 0.5 * weights
    avg = np.zeros_like(phi_2d)
    for z_val, w_val in zip(zs, ws, strict=True):
        pz, _ = lift_bath_potential_3d(phi_2d, spacing_um, depth_um, float(z_val))
        avg += float(w_val) * pz
    assert np.allclose(avg, phi_2d, atol=1e-12, rtol=1e-12)
    assert np.max(np.abs(neg_dz)) > 0.0


def test_cornea_vibrating_probe_monotonic_standoff_and_height_decay() -> None:
    baseline = calibrate_intact_baseline(rt_ohm_cm2=CORNEA_RT_OHM_CM2)
    spec = InterventionSpec(id="normal", label="Normal", short_label="Ctrl")
    st = equilibrate_intact_column(baseline, spec, electrodiffusive=True)
    cfg = build_cornea_config(
        "probe-test",
        baseline,
        st,
        spec,
        cols=14,
        rows=14,
        wound_radius_um=90.0,
        time_spec=TimeSpec(init_dt_s=0.02, init_s=0.1, dt_s=0.02, sim_s=0.2, sample_s=0.1),
        electrodiffusive=True,
    )
    model = Epithelium(cfg, build_tissue(cfg))
    frames, _ = model.run()
    phi_ap = frames[-1].data["phi_bath_apical"]

    p25 = cornea_vibrating_probe(
        model, phi_ap, VibratingProbeSpec(standoff_um=25.0, height_um=50.0)
    )
    p50 = cornea_vibrating_probe(
        model, phi_ap, VibratingProbeSpec(standoff_um=50.0, height_um=50.0)
    )
    p100 = cornea_vibrating_probe(
        model, phi_ap, VibratingProbeSpec(standoff_um=100.0, height_um=50.0)
    )
    assert p25["j_radial_3d_uA_cm2"] > p50["j_radial_3d_uA_cm2"] > p100["j_radial_3d_uA_cm2"] > 0.0
    assert p50["j_radial_2d_uA_cm2"] > 0.0
    assert p50["sigma_ap_S_per_m"] > 1.0

    # Lifting closer to the air interface attenuates high-k radial edge gradients.
    ph25 = cornea_vibrating_probe(
        model, phi_ap, VibratingProbeSpec(standoff_um=50.0, height_um=25.0)
    )
    ph100 = cornea_vibrating_probe(
        model, phi_ap, VibratingProbeSpec(standoff_um=50.0, height_um=100.0)
    )
    assert (
        ph25["j_radial_3d_uA_cm2"]
        > p50["j_radial_3d_uA_cm2"]
        > ph100["j_radial_3d_uA_cm2"]
        > 0.0
    )

    with pytest.raises(ValueError, match="outside the apical bath grid"):
        cornea_vibrating_probe(
            model, phi_ap, VibratingProbeSpec(standoff_um=5000.0, height_um=50.0)
        )
