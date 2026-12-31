"""Tests for the pH window of the folding profile output."""
from types import SimpleNamespace

import pytest

from propka.lib import make_grid
from propka.output import get_folding_profile_section


class ProfileStub:
    """Stand-in for a molecular container with a linear folding profile."""

    def __init__(self, grid):
        self.options = SimpleNamespace(grid=grid)

    def get_folding_profile(self, conformation, reference, grid):
        profile = [(ph, -ph) for ph in make_grid(*grid)]
        return profile, (None, None), (None, None), (None, None)


def shown_ph_values(window, grid=(0.0, 14.0, 0.1)):
    section = get_folding_profile_section(ProfileStub(grid), window=window)
    rows = [line.split() for line in section.splitlines()]
    return [float(row[0]) for row in rows
            if len(row) == 2 and row[0].replace(".", "").isdigit()]


@pytest.mark.parametrize("window, grid, expected", [
    ((0.0, 14.0, 1.0), (0.0, 14.0, 0.1), [float(ph) for ph in range(15)]),
    ((0.0, 14.0, 2.0), (0.0, 14.0, 0.1), [float(ph) for ph in range(0, 15, 2)]),
    ((1.0, 7.0, 2.0), (0.0, 14.0, 0.1), [1.0, 3.0, 5.0, 7.0]),
    ((6.0, 8.0, 0.5), (0.0, 14.0, 0.1), [6.0, 6.5, 7.0, 7.5, 8.0]),
    ((0.1, 0.4, 0.1), (0.0, 14.0, 0.1), [0.1, 0.2, 0.3, 0.4]),
    ((4.0, 5.0, 0.25), (0.0, 14.0, 0.1), [4.0, 4.3, 4.5, 4.8, 5.0]),
    ((5.0, 7.0, 1.0), (0.0, 14.0, 0.01), [5.0, 6.0, 7.0]),
    ((5.0, 6.0, 0.1), (0.0, 14.0, 0.5), [5.0, 5.5, 6.0]),
    # The second step is outside the window
    ((0.0, 1.0, 1.04), (0.0, 14.0, 0.1), [0.0]),
    # Only grid points inside the window are shown
    ((4.04, 5.0, 0.5), (0.0, 14.0, 0.1), [4.1, 4.5]),
    # Steps outside the grid are skipped
    ((0.0, 14.0, 1.0), (5.3, 7.0, 0.1), [6.0, 7.0]),
    ((4.01, 4.09, 0.01), (0.0, 14.0, 0.1), []),
])
def test_folding_profile_window(window, grid, expected):
    """One row is shown for each step of the window."""
    assert shown_ph_values(window, grid) == expected


def test_folding_profile_window_step_is_not_rounded():
    """Each row is the grid point nearest to the exact step of the window."""
    shown = shown_ph_values((0.0, 14.0, 0.3333), (0.0, 14.0, 0.01))
    assert shown == [round(0.3333 * i, 2) for i in range(43)]
    assert 10.33 in shown


@pytest.mark.parametrize("step", [0.0, -1.0])
def test_folding_profile_window_invalid_step(step):
    with pytest.raises(ValueError, match="step"):
        shown_ph_values((0.0, 14.0, step))
