"""
upgrade('edm') reports options it does not know (molass-library#464); describe() starts with the result (#467).
"""
import warnings
import pytest
from molass.SEC.Models.EDM import KNOWN_OPTIONS, _warn_unknown_options


def test_known_options_are_silent():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        _warn_unknown_options({'fronting': 'allow', 'proportions_tolerance': 0.03, 'debug': False, 'shared_column': True})


def test_misspelt_options_are_named_with_a_suggestion():
    with pytest.warns(UserWarning) as rec:
        _warn_unknown_options({'proportions_tolerence': 0.03, 'fronting_mode': 'allow'})
    text = str(rec[0].message)
    assert "'proportions_tolerence' (did you mean 'proportions_tolerance'?)" in text
    assert "'fronting_mode'" in text and "Known options:" in text


def test_the_options_of_the_session_are_known():
    for name in ('proportions_weight', 'proportions_target', 'proportions_tolerance', 'fronting', 'tailing_b', 'cinj_min', 'refine_per_component'):
        assert name in KNOWN_OPTIONS
