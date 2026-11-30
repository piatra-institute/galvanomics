from __future__ import annotations

import pytest

from episolver.instrument import BFI
from episolver.skin_width import WIDTHS_UM, edge_scan_x_um, width_config


def test_width_config_changes_only_the_preregistered_wound_width() -> None:
    base = width_config("unblocked", 40.0)
    wide = width_config("unblocked", 240.0)
    assert base.skin.wound.top_width_um == 40.0
    assert base.skin.wound.bottom_width_um == 16.0
    assert wide.skin.wound.top_width_um == 240.0
    assert wide.skin.wound.bottom_width_um == 96.0
    assert wide.physics == base.physics
    assert wide.skin.model_copy(update={"wound": base.skin.wound}) == base.skin


def test_every_preregistered_scan_keeps_its_footprint_inside_the_wide_block() -> None:
    for width in WIDTHS_UM:
        scan = edge_scan_x_um(width)
        assert scan[0] == width / 2
        assert scan[-1] + BFI.width_x_um / 2 <= width_config("unblocked", width).skin.width_x_um


def test_width_sweep_does_not_accept_an_unregistered_width_or_variant() -> None:
    with pytest.raises(ValueError, match="preregistered"):
        width_config("primary", 177.0)
    with pytest.raises(ValueError, match="unknown variant"):
        width_config("tuned", 40.0)
