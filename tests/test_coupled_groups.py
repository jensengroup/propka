import logging
from types import SimpleNamespace

import pytest

from propka.coupled_groups import NonCovalentlyCoupledGroups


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

    assert swaps == ['AB', 'AC', 'BC', 'AB', 'AC', 'AB', 'BC',
                     'AB', 'AC', 'BC', 'AC', 'BC']
    batches = [m for m in caplog.messages if 'Swapping' in m]
    if level == logging.INFO:
        assert len(batches) > 1
        assert sum(m.count('Swapping') for m in batches) == 7
    else:
        assert not batches
