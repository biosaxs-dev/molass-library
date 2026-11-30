"""
The EDM estimators must not print on their own (molass-library#429): informational output goes to logging (DEBUG).
"""
import json
import logging
import os

import numpy as np

from molass.SEC.Models.EdmEstimatorImpl import guess

with open(os.path.join(os.path.dirname(__file__), "data_oagi_edm_426.json"), encoding="utf-8") as _f:
    DATA = json.load(_f)
X = np.asarray(DATA["x"], dtype=float)
Y = np.asarray(DATA["y"], dtype=float)


def test_edm_guess_prints_nothing_and_logs_at_debug(capsys, caplog):
    with caplog.at_level(logging.DEBUG):
        guess(X, Y)
    captured = capsys.readouterr()
    assert captured.out == "" and captured.err == ""
    messages = [r.getMessage() for r in caplog.records]
    assert any(m.startswith("guess_init_params: M2=") for m in messages)
    assert any(m.startswith("area ratio=") for m in messages)
