"""molass-library#459: the Rg axis of the elution plot follows the model Rg and the confident data points, not the noisy off-peak ones."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from molass.DataObjects.Curve import Curve
from molass.PlotUtils.DecompositionPlot import rg_axis_top, plot_elution_curve


class Rg:
    def __init__(self, frames, rgvalues, scores):
        self.frames, self.rgvalues, self.scores = np.asarray(frames), np.asarray(rgvalues, dtype=float), np.asarray(scores, dtype=float)


def make_rg():
    frames = np.arange(100)
    rg = np.full(100, 100.0)            # noisy off-peak points at the cap of the estimator
    rg[40:60] = 11.5
    scores = np.full(100, 0.1)
    scores[40:60] = 0.9
    return Rg(frames, rg, scores)


def test_top_ignores_low_score_points():
    rg = make_rg()
    assert rg_axis_top(rg.rgvalues, rg.scores) == 1.5 * 11.5
    assert rg_axis_top(rg.rgvalues, rg.scores, model_rg=[11.0, 12.0, np.nan]) == 1.5 * 12.0


def test_top_is_none_when_too_few_points_are_relevant():
    assert rg_axis_top([50.0, 60.0], [0.9, 0.2]) is None


def draw(**kwargs):
    x = np.arange(100.0)
    curve = Curve(x, np.exp(-0.5 * ((x - 50) / 5) ** 2), type='i')
    rg = make_rg()
    fig, ax = plt.subplots()
    axt = plot_elution_curve(ax, curve, [curve], rgcurve=rg, **kwargs)
    top = axt.get_ylim()[1]
    plt.close(fig)
    return top


def test_plot_uses_the_confident_points_and_rg_ylim_overrides():
    assert draw() < 20
    assert draw(rg_ylim=(0, 30)) == 30
