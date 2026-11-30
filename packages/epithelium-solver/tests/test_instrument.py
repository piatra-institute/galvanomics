from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest

from episolver.instrument import (
    BFI,
    BfiSpec,
    beneath_corneum_profile,
    boxcar_potential,
    potential_first_scan,
    rectangular_probe_potential,
    skin_boxcar_scan,
)
from episolver.skin_physics import CORNEUM, EPIDERMIS


def test_boxcar_preserves_constant_potential_on_a_graded_grid() -> None:
    xs = np.array([0.0, 1.0, 4.0, 9.0, 16.0])
    actual = boxcar_potential(xs, np.full_like(xs, 3.5), np.array([4.5, 8.0]), 5.0)
    np.testing.assert_allclose(actual, 3.5, rtol=0, atol=1e-14)


def test_potential_first_scan_is_exact_for_a_linear_potential() -> None:
    xs = np.array([0.0, 1.0, 3.0, 6.0, 10.0])
    scan_x = np.array([2.0, 4.0, 7.0])
    phi = 0.2 + 0.01 * xs  # V; gradient is 0.01 V/um.
    scan = potential_first_scan(xs, phi, scan_x, width_um=2.0, wound_x_um=0.0)
    np.testing.assert_allclose(scan.potential_mV, (0.2 + 0.01 * scan_x) * 1e3)
    np.testing.assert_allclose(scan.field_x_mV_per_mm, -10_000.0, atol=1e-10)
    np.testing.assert_allclose(scan.toward_wound_mV_per_mm, 10_000.0, atol=1e-10)


def test_boxcar_mirrors_potential_at_the_wound() -> None:
    xs = np.array([0.0, 1.0, 2.0, 4.0])
    phi = xs**2
    actual = boxcar_potential(xs, phi, np.array([0.0, 1.0]), width_um=2.0, mirror_x_um=0.0)
    # Piecewise-linear interpolation of x^2 has value 0.5 throughout [-1, 1].
    np.testing.assert_allclose(actual[0], 0.5, atol=1e-14)
    # A symmetric potential has no field at the mirror plane.
    scan = potential_first_scan(xs, phi, np.array([0.0, 1.0, 2.0]), 2.0, 0.0, True)
    assert scan.field_x_mV_per_mm[0] == pytest.approx(0.0, abs=1e-10)


def test_incomplete_far_footprint_is_not_truncated_and_renormalized() -> None:
    xs = np.array([0.0, 1.0, 2.0])
    actual = boxcar_potential(xs, xs, np.array([1.5]), width_um=2.0)
    assert np.isnan(actual[0])


def test_band_mean_integrates_linear_scan_values_on_a_nonuniform_grid() -> None:
    xs = np.array([0.0, 1.0, 3.0, 6.0])
    scan = potential_first_scan(xs, 0.01 * xs, np.array([1.0, 3.0, 5.0]), 1.0, 0.0)
    assert scan.band_mean(1.0, 5.0) == pytest.approx(10_000.0)


def test_rectangular_probe_integrates_bilinear_surface_in_physical_coordinates() -> None:
    xs = np.array([0.0, 100.0, 350.0, 700.0, 1000.0])
    ys = np.array([-400.0, -100.0, 200.0, 500.0])
    scan_x = np.array([300.0, 600.0])
    scan_y = np.array([50.0])
    spec = BfiSpec(width_x_um=200.0, width_y_um=300.0)
    xx, yy = np.meshgrid(xs, ys)
    phi = 0.1 + 0.002 * xx - 0.003 * yy
    actual = rectangular_probe_potential(xs, ys, phi, scan_x, scan_y, spec)
    expected = 0.1 + 0.002 * scan_x - 0.003 * scan_y[0]
    np.testing.assert_allclose(actual[0], expected, atol=1e-12)
    assert BFI.width_y_um == 700.0 and BFI.displacement_um == 180.0


def test_rectangular_probe_rejects_a_partial_y_footprint() -> None:
    xs = np.array([0.0, 100.0, 200.0])
    ys = np.array([0.0, 80.0])
    phi = np.zeros((2, 3))
    spec = BfiSpec(width_x_um=100.0)
    with pytest.raises(ValueError, match="y footprint"):
        rectangular_probe_potential(xs, ys, phi, np.array([100.0]), np.array([40.0]), spec)


def test_beneath_corneum_profile_uses_region_and_dual_volume_weights() -> None:
    xs = np.array([0.0, 2.0, 5.0])
    ys = np.array([0.0, 1.0, 4.0])
    zs = np.array([0.0, 2.0, 5.0])
    shape = (len(zs), len(ys), len(xs))
    region = np.full(shape, EPIDERMIS)
    region[0] = CORNEUM
    phi = np.broadcast_to(xs[None, None, :] * 0.001, shape).copy()
    phi += np.broadcast_to(ys[None, :, None] * 0.01, shape)
    phi[0] = 100.0  # Excluded by both region and height.
    profile = beneath_corneum_profile(phi, region, xs, ys, zs, tight_junction_z_um=-1.0)
    np.testing.assert_allclose(profile, xs * 0.001 + 0.02)


def test_skin_boxcar_scan_uses_potential_not_precomputed_field() -> None:
    xs = np.array([0.0, 10.0, 20.0, 30.0])
    ys = np.array([0.0, 10.0])
    zs = np.array([0.0, 10.0])
    shape = (2, 2, 4)
    phi = np.broadcast_to(xs[None, None, :] * 0.001, shape).copy()
    model = SimpleNamespace(
        grid=SimpleNamespace(xs=xs, ys=ys, zs=zs),
        tj_z=-1.0,
        config=SimpleNamespace(skin=SimpleNamespace(wound=SimpleNamespace(x_um=0.0))),
    )
    frame = SimpleNamespace(
        data={
            "phi_ecs": phi,
            "region": np.full(shape, EPIDERMIS),
            # A conflicting point field must have no effect on the imager observable.
            "efield_x": np.full(shape, 999.0),
        }
    )
    scan = skin_boxcar_scan(model, frame, np.array([5.0, 15.0, 25.0]), width_um=10.0)
    np.testing.assert_allclose(scan.field_x_mV_per_mm, -1000.0, atol=1e-10)
    np.testing.assert_allclose(scan.toward_wound_mV_per_mm, 1000.0, atol=1e-10)

    wounded = SimpleNamespace(data=frame.data | {"region": np.zeros(shape)})
    scan = skin_boxcar_scan(
        model,
        wounded,
        np.array([5.0, 15.0, 25.0]),
        width_um=10.0,
        region_frame=frame,
    )
    np.testing.assert_allclose(scan.potential_mV, np.array([5.0, 15.0, 25.0]))
