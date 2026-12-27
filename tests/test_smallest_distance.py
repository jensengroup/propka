from types import SimpleNamespace

from propka.calculations import get_smallest_distance


def test_smallest_distance_with_filtered_atom_iterators():
    first = [SimpleNamespace(x=x, y=0., z=0.) for x in (0., 10.)]
    second = [SimpleNamespace(x=x, y=0., z=0.) for x in (8., 11.)]
    expected = (first[1], 1., second[1])
    assert get_smallest_distance(first, second) == expected
    assert get_smallest_distance(iter(first), (a for a in second if a.x > 0)) == expected


def test_empty_first_group_leaves_second_iterator_untouched():
    atom = SimpleNamespace(x=0., y=0., z=0.)
    second = iter([atom])
    assert get_smallest_distance(iter(()), second) == (None, 1000.0, None)
    assert next(second) is atom
