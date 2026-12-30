from types import SimpleNamespace

from propka.determinants import set_determinants


def make_group(name, x):
    return SimpleNamespace(name=name, type='COO', x=x, y=0., z=0.,
                           covalently_coupled_groups=[])


class RecordingVersion:
    """Minimal version that records the group pairs that are looked at."""

    def __init__(self):
        self.pairs = []
        self.parameters = SimpleNamespace(
            coulomb_cutoff2=10.,
            interaction_matrix=SimpleNamespace(get_value=lambda t1, t2: 'N'))

    def hydrogen_bond_interaction(self, group1, group2):
        self.pairs.append((group1.name, group2.name))
        return None

    def electrostatic_interaction(self, group1, group2, distance):
        return None


def test_coupled_group_does_not_hide_the_pairs_behind_it():
    coupled = make_group('coupled', 0.)
    other = make_group('other', 1.)
    group = make_group('group', 2.)
    group.covalently_coupled_groups = [coupled]
    version = RecordingVersion()
    set_determinants([coupled, other, group], version)
    assert version.pairs == [('other', 'coupled'), ('group', 'other')]
