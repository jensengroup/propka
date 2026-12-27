import pytest

from propka.lib import make_grid


def test_grid_step():
    for step in (0, -1):
        with pytest.raises(ValueError):
            next(make_grid(0, 2, step))
    assert list(make_grid(0, 2, 1)) == [0, 1, 2]
