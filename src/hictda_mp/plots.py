# SPDX-License-Identifier: Apache-2.0
import matplotlib.pyplot as plt
import numpy as np

from . import core


def _barcode(ax, r, dgms, status, title):
    log_axis, y = r.config.mode in core.LOG_MODES, 0
    for p, color in zip(range(3 if status == "ok" else 2), ("tab:blue", "tab:orange", "tab:green")):
        value, log = r.cutoff(p)
        L = core.bar_lengths(dgms[p], r.thresh, log)
        for i in np.argsort(-L):
            b, d = dgms[p][i]
            if log_axis:
                b = max(b, r.deltas[0])
            ax.hlines(y, b, min(d, r.thresh), color=color, alpha=1 if L[i] >= value else 0.3)
            y += 1
        ax.plot([], [], color=color, label=f"H{p}")
        y += 2
    if log_axis:
        ax.set_xscale("log")
    ax.set(title=title, xlabel="delta", yticks=[])
    ax.legend(fontsize=8, loc="lower right")


def figure(r):
    """Six-panel overview of a Result."""
    fig, ax = plt.subplots(2, 3, figsize=(17, 10))
    idx, rho, dgms, status = r.selected
    i = r.info
    x0, res, n = i["start_bin"] * i["resolution_bp"] / 1e6, i["resolution_bp"] / 1e6, i["bins"]
    image = np.full((n, n), np.nan)
    image[np.ix_(r.bins[idx], r.bins[idx])] = np.log1p(r.contacts[np.ix_(idx, idx)])
    cmap = plt.get_cmap("Reds").copy()
    cmap.set_bad("lightgrey")
    end = x0 + n * res
    ax[0, 0].imshow(image, cmap=cmap, extent=[x0, end, end, x0], interpolation="nearest")
    ax[0, 0].set(title="A. Contacts (grey = not used)", xlabel="Mb")
    pos = x0 + r.bins * res
    ax[0, 1].scatter(pos, r.codensity, s=6, c=np.where(r.codensity <= rho, "tab:green", "grey"))
    ax[0, 1].axhline(rho, color="k", ls="--")
    ax[0, 1].set(title="B. Codensity (low = crowded)", xlabel="Mb", yscale="log")
    log = r.config.mode in core.LOG_MODES
    if not log:
        ax[0, 1].set_yscale("linear")
    im = ax[0, 2].pcolormesh(r.deltas, r.fracs, r.surface[1], shading="nearest", cmap="magma")
    fig.colorbar(im, ax=ax[0, 2])
    ff = np.linspace(r.fracs[0], 1, 200)
    xs = np.quantile(r.codensity, ff)
    inside = (xs >= r.deltas[0]) & (xs <= r.thresh)
    ax[0, 2].plot(xs[inside], ff[inside], color="lime", label="Degree-Rips path")
    ax[0, 2].axhline(r.config.keep, color="cyan", ls="--")
    ax[0, 2].set(title="C. H1 Hilbert surface", xlabel="delta", ylabel="keep")
    _barcode(ax[1, 0], r, dgms, status, "D. Barcode, chosen keep")
    for d, label in ((r.by_keep[-1][0], "all bins"), (dgms, "chosen keep"), (r.degree[1], "Degree-Rips")):
        ax[1, 1].plot(r.deltas, core.betti_curve(d[1], r.deltas), label=label)
    ax[1, 1].set(title="E. H1 features present", xlabel="delta")
    ax[1, 1].legend(fontsize=8)
    if log:
        ax[0, 2].set_xscale("log")
        ax[1, 1].set_xscale("log")
    _barcode(ax[1, 2], r, r.degree[1], r.degree[2], "F. Degree-Rips barcode")
    fig.tight_layout()
    return fig
