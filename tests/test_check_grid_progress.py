from itertools import islice
from unittest import TestCase

from propka.lib import make_grid


def test_grid_progress():
    check = TestCase()
    with check.assertRaisesRegex(ValueError, "too small"):
        list(islice(make_grid(7.0, 8.0, 1e-16), 2))
    start = float(2**53 - 1)
    with check.assertRaisesRegex(ValueError, "too small"):
        list(islice(make_grid(start, start + 4, 1.0), 3))
    assert list(make_grid(0, 2, 1)) == [0, 1, 2]
    assert list(islice(make_grid(7.0, 7.0, 1e-16), 2)) == [7.0]
