from __future__ import annotations

import matplotlib.pyplot as plt
import pytest
from matplotlib.colors import Normalize, TwoSlopeNorm

from pycirclize import Circos


def test_circos_init() -> None:
    """Test circos initialization"""
    circos = Circos({"A": 10, "B": 20, "C": 15})
    assert [s.name for s in circos.sectors] == ["A", "B", "C"]
    assert [s.size for s in circos.sectors] == [10, 20, 15]

    circos = Circos(dict(D=10, E=(10, 20), F=(30, 50), G=100))
    assert [s.name for s in circos.sectors] == ["D", "E", "F", "G"]
    assert [s.size for s in circos.sectors] == [10, 10, 20, 100]


@pytest.mark.parametrize(
    "start, end",
    [
        (-10, 360),  # End - Start > 360
        (0, -90),  # Start > End
        (-400, -200),  # Start < -360
        (200, 400),  # End > 360
    ],
)
def test_circos_init_range_error(start: float, end: float) -> None:
    """Test circos initialization range error"""
    with pytest.raises(ValueError):
        Circos({s: 10 for s in "ABC"}, start=start, end=end)


@pytest.mark.parametrize(
    "space, endspace, success",
    [
        # If `sector num = 3` and `endspace = True`
        # List of space length must be 3
        ([5], True, False),
        ([5, 10], True, False),
        ([5, 10, 15], True, True),
        ([5, 10, 15, 20], True, False),
        # If `sector num = 3` and `endspace = False`
        # List of space length must be 2
        ([5], False, False),
        ([5, 10], False, True),
        ([5, 10, 15], False, False),
    ],
)
def test_circos_init_space_list(
    space: list[float], endspace: bool, success: bool
) -> None:
    """Test circos initialization space list length error"""
    sectors = {s: 10 for s in "ABC"}
    if success:
        Circos(sectors, space=space, endspace=endspace)
    else:
        with pytest.raises(ValueError):
            Circos({s: 10 for s in "ABC"}, space=space, endspace=endspace)


def test_get_sector() -> None:
    """Test `get_sector()`"""
    sectors = {"A": 10, "B": 20, "C": 15}
    circos = Circos(sectors)
    # Case1: Successfully get sector
    for sector_name in sectors:
        circos.get_sector(sector_name)
    # Case2: Failed to get sector
    with pytest.raises(ValueError):
        circos.get_sector("error")


def test_get_group_sectors_deg_lim() -> None:
    """Test `get_group_sectors_deg_lim()`"""
    sectors = dict(A=10, B=10, C=10, D=10, E=10, F=10, G=10, H=10)

    group1 = list("BCD")
    circos = Circos(sectors)
    group1_deg_lim = circos.get_group_sectors_deg_lim(group1)
    assert tuple(map(round, group1_deg_lim)) == (45, 180)

    group2 = list("HEF")
    circos = Circos(sectors, start=20, end=340)
    group2_deg_lim = circos.get_group_sectors_deg_lim(group2)
    assert tuple(map(round, group2_deg_lim)) == (180, 340)


def test_ax_property() -> None:
    """Test `circos.ax` property"""
    sectors = {"A": 10, "B": 20, "C": 15}
    circos = Circos(sectors)
    # Raise error before calling `circos.plotfig()` method
    with pytest.raises(ValueError):
        assert circos.ax
    circos.plotfig()
    assert circos.ax


def test_colorbar_shares_heatmap_norm() -> None:
    """Use the heatmap's centered scale on the inset colorbar."""
    circos = Circos({"A": 3})
    norm = TwoSlopeNorm(vcenter=0)
    circos.sectors[0].add_track((80, 90)).heatmap([-2, 0, 8], norm=norm)
    circos.colorbar(norm=norm)
    fig = circos.plotfig()
    try:
        bar = fig.axes[0].child_axes[0]
        assert bar.get_ylim() == pytest.approx((-2, 8))
        assert any(collection.norm is norm for collection in bar.collections)
    finally:
        plt.close(fig)
    with pytest.raises(ValueError, match="norm"):
        circos.colorbar(norm=norm, vmax=10)


@pytest.mark.parametrize("value", [-4.0, 0.0, 4.0])
def test_constant_heatmap_matches_colorbar(value: float) -> None:
    """Drawing the colorbar must not invalidate already assigned cell colors."""
    circos = Circos({"A": 2})
    track = circos.sectors[0].add_track((80, 90))
    norm = Normalize()
    track.heatmap([value, value], norm=norm, cmap="viridis")
    circos.colorbar(norm=norm, cmap="viridis")
    fig = circos.plotfig()
    try:
        expected = plt.get_cmap("viridis")(norm(value))
        assert track.patches[0].get_facecolor() == pytest.approx(expected)
    finally:
        plt.close(fig)
