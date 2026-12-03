"""
    LowRank.GuinierExtensibility.py

    ``Decomposition.plot_guinier_extensibility()`` (molass-library#439): the lower-q bend of the Guinier plot of each component, at rank 1 and with the rank-2 correction, side by side.
    The Guinier line is fitted only in q Rg 0.7-1.2 and extended down to the lowest q; the points below q Rg 0.7 are coloured by their departure from it, and ``D`` (the mean departure of
    ln I, negative: the plot bends down as a repulsive interparticle effect does) and the Rg are annotated. The numbers are those of :func:`molass.LowRank.RecommendRanks.guinier_depth`
    and of the ``extensibility`` entry of ``rank2_report()`` (molass-researcher experiment 70).
"""
import numpy as np

from molass.LowRank.RecommendRanks import guinier_depth_details, REF_LO, REF_HI
from molass.PlotUtils.PlotResult import PlotResult


def plot_guinier_extensibility(decomp, component=None, ranks=(1, 2), fig=None):
    """Draw the lower-q Guinier plot of the components at the given ranks (see ``Decomposition.plot_guinier_extensibility``)."""
    import matplotlib.pyplot as plt

    n = decomp.num_components
    comps = list(range(n)) if component is None else ([component] if np.isscalar(component) else list(component))
    for k in comps:
        if not 0 <= int(k) < n:
            raise ValueError(f"component {k} is not in 0..{n - 1}")
    ranks = tuple(int(r) for r in ranks)
    if not ranks or any(r not in (1, 2) for r in ranks):
        raise ValueError("ranks must be a non-empty sequence of 1 and 2")

    q = np.asarray(decomp.xr.qv, dtype=float)
    stats = {}
    for k in comps:
        stats[k] = {}
        for r in ranks:
            vector = [1] * n
            vector[k] = r
            with np.errstate(all='ignore'):
                P = decomp.get_xr_matrices(ranks=vector)[2]
            stats[k][r] = guinier_depth_details(q, P[:, k])

    if fig is None:
        fig = plt.figure(figsize=(4.4 * len(ranks), 3.6 * len(comps)))
    axes = fig.subplots(len(comps), len(ranks), squeeze=False)
    for i, k in enumerate(comps):
        shared = [np.max(np.abs((d['lnI'] - d['intercept'] - d['slope'] * d['q'] ** 2)[d['low']])) for d in stats[k].values() if d is not None]
        lim = max(max(shared, default=0.0), 0.02)                      # one colour scale per component, so that the ranks can be compared
        for j, r in enumerate(ranks):
            ax, d = axes[i, j], stats[k][r]
            ax.set_title(f"component {k + 1}, rank {r}", fontsize=10)
            ax.set_xlabel("$Q^2$")
            ax.set_ylabel("ln I - intercept of the line")
            if d is None:
                ax.text(0.5, 0.5, "no readable Guinier region\n(fewer than 5 points below q Rg 0.7\nor no reference line)", ha='center', va='center', transform=ax.transAxes, fontsize=9)
                continue
            x2, rg = d['q'] ** 2, d['Rg']
            y = d['lnI'] - d['intercept']
            line = d['slope'] * x2
            show = d['q'] * rg <= 1.6
            ref, low = d['ref'], d['low']
            ax.axvspan(x2[ref].min(), x2[ref].max(), color='0.9', zorder=0, label=f"q Rg {REF_LO}-{REF_HI}")
            ax.scatter(x2[show & ~low], y[show & ~low], s=6, color='0.55', zorder=2)
            sc = ax.scatter(x2[low], y[low], s=10, c=(y - line)[low], cmap='coolwarm', vmin=-lim, vmax=lim, zorder=3)
            xs = np.linspace(0.0, x2[show].max(), 50)
            xr = np.linspace(x2[ref].min(), x2[ref].max(), 20)
            ax.plot(xs, d['slope'] * xs, '--', color='C0', lw=1, zorder=4)
            ax.plot(xr, d['slope'] * xr, '-', color='C0', lw=2, zorder=4)
            ax.set_xlim(0, x2[show].max() * 1.02)
            ax.set_ylim(min(y[show].min(), line[show].min()) - 0.02, y[show].max() + 0.05)
            ax.text(0.97, 0.95, f"D = {d['D'] * 100:+.1f} %\nRg = {rg:.1f} Å", ha='right', va='top', transform=ax.transAxes, fontsize=9,
                    bbox=dict(boxstyle='round', fc='white', ec='0.7'))
            fig.colorbar(sc, ax=ax, label="departure from the line", pad=0.02)
    fig.tight_layout()
    result = {k: {r: None if d is None else dict(Rg=d['Rg'], D=d['D']) for r, d in by_rank.items()} for k, by_rank in stats.items()}
    return PlotResult(fig, axes, stats=result)
