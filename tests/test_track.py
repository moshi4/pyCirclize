from __future__ import annotations

import math

import matplotlib as mpl
import numpy as np
import pytest
from matplotlib.colors import Normalize, TwoSlopeNorm

from pycirclize.sector import Sector
from pycirclize.track import Track


@pytest.fixture
def track() -> Track:
    """Track fixture"""
    sector = Sector(
        name="A",
        size=1000,
        rad_lim=(0, math.pi),
    )
    track = Track(
        name="Track01",
        r_lim=(90, 100),
        r_pad_ratio=0.1,
        parent_sector=sector,
    )
    return track


def test_track_property(track: Track) -> None:
    """Test track property"""
    assert track.name == "Track01"
    assert track.size == 1000
    assert track.start == 0
    assert track.end == 1000
    assert track.center == 500
    assert track.r_size == 10
    assert track.r_lim == (90, 100)
    assert track.r_center == 95
    assert track.r_plot_size == 9
    assert track.r_plot_lim == (90.5, 99.5)
    assert track.rad_size == math.pi
    assert track.rad_lim == (0, math.pi)
    assert track.deg_size == 180
    assert track.deg_lim == (0, 180)


def test_heatmap_centered_norm(track: Track) -> None:
    """Scale a diverging colormap over the whole array before coloring cells."""
    norm = TwoSlopeNorm(vcenter=0)
    track.heatmap(np.array([[-2, 0], [2, 8]]), norm=norm)
    colors = [patch.get_facecolor() for patch in track.patches]
    assert colors == [mpl.colormaps["bwr"](v) for v in (0.0, 0.5, 0.625, 1.0)]


def test_heatmap_norm_ignores_missing_cells(track: Track) -> None:
    """Missing cells must not make the entire scale invalid."""
    norm = Normalize()
    track.heatmap([1.0, np.nan, 3.0], norm=norm)
    assert (norm.vmin, norm.vmax) == (1.0, 3.0)
    assert track.patches[1].get_facecolor() == pytest.approx(
        mpl.colormaps["bwr"].get_bad()
    )


def test_heatmap_clipped_norm(track: Track) -> None:
    """Explicit normalization can clip values outside the color range."""
    track.heatmap([-1, 2], norm=Normalize(0, 1, clip=True))
    assert track.patches[0].get_facecolor() == mpl.colormaps["bwr"](0.0)
    assert track.patches[1].get_facecolor() == mpl.colormaps["bwr"](1.0)
    with pytest.raises(ValueError, match="norm"):
        track.heatmap([0, 1], norm=Normalize(), vmin=0)
    with pytest.raises(ValueError, match="valid range"):
        track.heatmap([-1, 2], vmin=0, vmax=1)
