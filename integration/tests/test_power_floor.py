"""The power floor is the claim the rest of the synthesis rests on.

If min_attainable_p is wrong, a design that cannot produce a significant
result gets reported as having produced a null one. These check the
arithmetic against values worked out by hand.
"""

import pytest

from integration.power import min_attainable_p, units_needed


def test_floor_is_two_over_two_to_the_n():
    # Every discordant pair falling the same way is the extreme outcome;
    # two-sided doubles its probability.
    assert min_attainable_p(1) == 1.0
    assert min_attainable_p(2) == 0.5
    assert min_attainable_p(3) == 0.25
    assert min_attainable_p(4) == 0.125
    assert min_attainable_p(5) == 0.0625
    assert min_attainable_p(6) == 0.03125


def test_a_probability_never_exceeds_one():
    assert min_attainable_p(1) == 1.0


def test_zero_units_is_not_a_test():
    with pytest.raises(ValueError):
        min_attainable_p(0)


def test_six_paired_units_are_needed_for_alpha_005():
    assert units_needed(0.05) == 6
    assert min_attainable_p(units_needed(0.05)) < 0.05
    assert min_attainable_p(units_needed(0.05) - 1) >= 0.05


def test_three_units_cannot_reach_significance():
    # PXD066995 carries three cultures. Its "0 peptides at q<0.05" is a
    # statement about that number, not about SMG1 inhibition.
    assert min_attainable_p(3) > 0.05
