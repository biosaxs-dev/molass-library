"""
    plot_compact on data without UV (molass-library#428): the XR panels are drawn instead of an AttributeError.
"""
from molass import get_version
get_version(toml_only=True)     # to ensure that the current repository is used
from molass_data import SAMPLE1

import pytest
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from molass.DataObjects import SecSaxsData as SSD

pytestmark = pytest.mark.fast


@pytest.fixture(scope="module")
def xr_only_trimmed():
    ssd = SSD(SAMPLE1, xr_only=True)
    assert ssd.uv is None
    return ssd.trimmed_copy()


@pytest.mark.parametrize("baseline", [False, True])
def test_plot_compact_draws_the_xr_panels(xr_only_trimmed, baseline):
    result = xr_only_trimmed.plot_compact(baseline=baseline, moment_lines=True)
    try:
        assert result.axes[0] is not None and result.axes[2] is not None
        assert result.axes[1] is None                    # the UV spectrum panel is left out
        assert result.uv_ax is None and result.uv_curve is None and result.mapping is None
        assert len(result.xr_curve.x) == xr_only_trimmed.xr.M.shape[1]
        assert len(result.axes[0].lines) >= 1
    finally:
        plt.close(result.fig)
