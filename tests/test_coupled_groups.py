import logging
from types import SimpleNamespace

import pytest

from propka.atom import Atom
from propka.coupled_groups import NonCovalentlyCoupledGroups
from propka.determinant import Determinant
from propka.group import Group
from propka.parameters import Parameters


@pytest.mark.parametrize('level', [logging.INFO, logging.WARNING])
def test_swap_report_preserves_swap_order(monkeypatch, caplog, level):
    reporter = NonCovalentlyCoupledGroups()
    # Large sections exercise several batches with just three groups.
    groups = [SimpleNamespace(label=name, get_determinant_string=lambda: 'x' * 8192)
              for name in 'ABC']
    conformation = SimpleNamespace(calculate_folding_energy=None)
    swaps = []

    def record_swap(left, right):
        swaps.append(left[0].label + right[0].label)

    monkeypatch.setattr(reporter, 'is_coupled_protonation_state_probability',
                        lambda *args, **kwargs: {})
    monkeypatch.setattr(reporter, 'make_data_to_string', lambda *args: '')
    monkeypatch.setattr(reporter, 'swap_interactions', record_swap)
    with caplog.at_level(level, logger='propka.coupled_groups'):
        reporter.print_system(conformation, groups)

    batches = [m for m in caplog.messages if 'Swapping' in m]
    if level == logging.INFO:
        assert swaps == ['AB', 'AC', 'BC', 'AB', 'AC', 'AB', 'BC',
                         'AB', 'AC', 'BC', 'AC', 'BC']
        assert len(batches) > 1
        assert sum(m.count('Swapping') for m in batches) == 7
    else:
        assert not swaps
        assert not batches


@pytest.mark.parametrize('labels', ['AB', 'ABC', 'ABB'])
def test_logging_does_not_change_final_determinants(labels, caplog):
    reporter = NonCovalentlyCoupledGroups()
    reporter.parameters = Parameters()
    conformation = SimpleNamespace(calculate_folding_energy=lambda **kw: 0.)

    def result(level):
        groups = [Group(Atom()) for _ in labels]
        for group, label in zip(groups, labels):
            group.label = label
            group.intrinsic_pka = 4.
        for i, group in enumerate(groups):
            group.determinants['coulomb'] = [
                Determinant(other, i + 0.1 * j)
                for j, other in enumerate(groups) if i != j]
            group.calculate_total_pka()
        with caplog.at_level(level, logger='propka.coupled_groups'):
            reporter.print_system(conformation, groups)
        return [(g.pka_value, g.get_determinant_string()) for g in groups]

    assert result(logging.WARNING) == result(logging.INFO)
