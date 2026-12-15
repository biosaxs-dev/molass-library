"""
The option tables of upgrade(model, ...) match what the model code reads (molass-library#464).
"""
import ast
import os
import re
import warnings
import pytest
import molass.SEC.Models as models_pkg
from molass.SEC.Models.KnownOptions import known_options, warn_unknown_options, OPTIONS, INTERNAL

BASE = os.path.dirname(models_pkg.__file__)
PATTERN = re.compile(r"""kwargs(?:\.get|\.pop|\.setdefault)\(\s*['"]([A-Za-z_0-9]+)['"]|kwargs\[\s*['"]([A-Za-z_0-9]+)['"]\s*\]|['"]([A-Za-z_0-9]+)['"]\s+(?:not\s+)?in\s+kwargs""")
FILES = {
    'edm': ["EDM.py", "EdmEstimator.py", "EdmEstimatorImpl.py", "EdmOptimizer.py", "UvOptimizer.py"],
    'sdm': ["SDM.py", "SdmEstimator.py", "SdmOptimizer.py", "UvOptimizer.py"],
    'lkm': ["LKM.py", "LkmEstimator.py", "LkmOptimizer.py", "UvOptimizer.py"],
    'grm': ["GRM.py", "GrmEstimator.py", "GrmOptimizer.py", "UvOptimizer.py"],
}


def names_read(fname):
    path = os.path.join(BASE, fname)
    if not os.path.exists(path):
        return set()
    text = open(path, encoding="utf-8").read()
    names = {m.group(1) or m.group(2) or m.group(3) for m in PATTERN.finditer(text)}
    for node in ast.walk(ast.parse(text)):
        if isinstance(node, ast.FunctionDef) and node.args.kwarg is not None and node.name.startswith(("estimate_", "optimize_", "adjust_")):
            defaults = node.args.defaults
            with_default = node.args.args[len(node.args.args) - len(defaults):] if defaults else []
            names |= {a.arg for a in with_default}
    return names


@pytest.mark.parametrize("model", sorted(FILES))
def test_every_option_read_by_the_model_code_is_listed(model):
    read = set()
    for f in FILES[model]:
        read |= names_read(f)
    missing = sorted(read - known_options(model))
    assert not missing, f"{model}: options read in the code but not in KnownOptions.OPTIONS: {missing}"


def test_known_options_are_silent_and_unknown_ones_named():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        warn_unknown_options('sdm', {'pore_dist': 'lognormal', 'N0': 1000.0, 'debug': False})
        warn_unknown_options('grm', {'R_p': 0.0035, 'match_curves': True})
        warn_unknown_options('lkm', {'match_curves': True})
    with pytest.warns(UserWarning, match=r"'pore_dst' \(did you mean 'pore_dist'\?\)"):
        warn_unknown_options('sdm', {'pore_dst': 'lognormal'})
    with pytest.warns(UserWarning, match="upgrade\\('lkm'\\) received unrecognized options") as rec:
        warn_unknown_options('lkm', {'R_p': 1.0})
    assert "Known options: t_inj" in str(rec[0].message)


def test_internal_options_are_not_offered_in_the_message():
    with pytest.warns(UserWarning) as rec:
        warn_unknown_options('sdm', {'typo': 1})
    text = str(rec[0].message)
    assert not any(name in text.split("Known options:")[1] for name in INTERNAL)
    assert set(OPTIONS) == {'edm', 'sdm', 'lkm', 'grm'}
