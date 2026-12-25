from types import SimpleNamespace

from propka.calculations import get_smallest_distance


def test_smallest_distance_with_filtered_atom_iterators():
    first = [SimpleNamespace(x=x, y=0., z=0.) for x in (0., 10.)]
    second = [SimpleNamespace(x=x, y=0., z=0.) for x in (8., 11.)]
    expected = (first[1], 1., second[1])
    assert get_smallest_distance(first, second) == expected
    assert get_smallest_distance(iter(first), (a for a in second if a.x > 0)) == expected
