"""Where a third star hides tides: forced eccentricity over inner and outer period for a typical triple, and for every measured triple (paper/data/regime_grid.npz and regime_points.csv, from research/heldout4b/regime_grid.py). Contours: regime_kde.npz, from regime_kde.py, smoothed over the errors of each system."""
import matplotlib.pyplot as plt, numpy as np, pandas as pd, style
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
style.apply(); G = np.load(style.ROOT / "paper/data/regime_grid.npz"); K2 = np.load(style.ROOT / "paper/data/regime_kde.npz"); D = pd.read_csv(style.ROOT / "paper/data/regime_points.csv")
fig, (a, b) = plt.subplots(1, 2, figsize=(style.PAGE, 0.52 * style.PAGE)); L = [2.1e-5, 1e-4, 1e-3, 1]; GRAY = ["#e4e4e4", "#c6c6c6", "#a3a3a3"]; C = style.PALETTE
kw = dict(fontsize=style.LABEL_SIZE, ha="center", va="center")
PTS = ((~D.det, "white", C[1], "not detected"), (D.det, C[0], "white", "detected"))
a.contourf(G["P"], G["P3"], G["ref"], L, colors=GRAY); a.contour(G["P"], G["P3"], G["ref"], L[:1], colors=style.INK, linewidths=1.2)
VAR = (("e70", "-.", C[3], r"black line if $e_3=0.7$"), ("q95", "--", C[2], r"black line if $m_2/m_1=0.95$"))
for n, ls, c, _ in VAR: a.contour(G["P"], G["P3"], G[n], L[:1], colors=c, linestyles=ls, linewidths=0.8)
a.fill_between([1, 10], [10, 100], 1, facecolor="white", edgecolor=style.MUTED, hatch="////", lw=0, zorder=2)
a.set(xscale="log", yscale="log", xlim=(1, 10), ylim=(10, 2e4), xlabel="Period of the close pair, $P$ (d)", ylabel="Period of the third star, $P_3$ (d)"); a.set_xticks([1, 2, 3, 5, 10], ["1", "2", "3", "5", "10"]); a.xaxis.set_minor_formatter("")
a.legend(handles=[Line2D([], [], color=c, ls=ls, lw=0.8, label=t) for _, ls, c, t in VAR] + [Patch(facecolor="white", edgecolor=style.MUTED, hatch="//////", lw=0, label=r"$P_3<10\,P$, not in our sample")], loc="lower right", **style.LEGEND).set_zorder(5)
x, y = np.geomspace(1e-4, 3e2, 300), np.geomspace(5e-6, 1e-1, 300); X, Y = np.meshgrid(x, y); E = Y * X / (1 + X)
b.contourf(X, Y, E, L, colors=GRAY); b.contour(X, Y, E, L[:1], colors=style.INK, linewidths=1.2); b.axvline(1, color=style.MUTED, lw=0.7, ls="--")
for ax, u, v in ((a, D.P, D.P3), (b, D.x, D.y)):
    for k, f, e, _ in PTS: ax.scatter(u[k], v[k], s=7, facecolor=f, edgecolor=e if f == "white" else f, lw=0.5, zorder=3)
for ax, n in ((a, "a"), (b, "b")):
    for g, c in (("0", C[1]), ("1", C[0])):
        for l, o in ((0.8, 0.08), (0.5, 0.10)): ax.contourf(K2[n + "x"], K2[n + "y"], K2[n + g], [-1, l], colors=[c], alpha=o, zorder=2.5)
        ax.contour(K2[n + "x"], K2[n + "y"], K2[n + g], [0.5, 0.8], colors=c, linewidths=[1.8, 0.8], zorder=4)
b.text(0.8, 9e-6, "tides set the precession", fontsize=style.LABEL_SIZE, ha="right", va="center"); b.text(1.25, 9e-6, "third star does", fontsize=style.LABEL_SIZE, va="center")
b.set(xscale="log", yscale="log", xlim=(1e-4, 3e2), ylim=(5e-6, 1e-1), xlabel="Precession from the third star / from tides, rotation and relativity", ylabel="Forced eccentricity if the third star dominates")
a.text(0.03, 0.965, "(a)", transform=a.transAxes, va="top"); b.text(0.97, 0.965, "(b)", transform=b.transAxes, ha="right", va="top")
H = [Patch(facecolor="white", edgecolor=style.MUTED, lw=0.5, label=r"below $2\times10^{-5}$")] + [Patch(facecolor=g, label=t) for g, t in zip(GRAY, (r"$2\times10^{-5}$ to $10^{-4}$", r"$10^{-4}$ to $10^{-3}$", r"above $10^{-3}$"))]
M = [Line2D([], [], ls="", marker="o", ms=4, mfc=f, mec=e if f == "white" else f, mew=0.6, label=t) for _, f, e, t in PTS[::-1]] + [Line2D([], [], color=style.MUTED, lw=w, label=t) for w, t in ((1.8, "50%"), (0.8, "80% of group"))]
fig.tight_layout(pad=0.4, w_pad=1.5, rect=(0, 0, 1, 0.925)); K = dict(frameon=False, fontsize=style.LABEL_SIZE, borderaxespad=0, handletextpad=0.5, columnspacing=1.0)
fig.legend(handles=H, title="Forced eccentricity:", title_fontsize=style.LABEL_SIZE, ncols=4, loc="upper left", bbox_to_anchor=(0.06, 1.0), alignment="left", handlelength=1.6, **K); fig.legend(handles=M, title="Eccentricity of measured triples:", title_fontsize=style.LABEL_SIZE, ncols=4, loc="upper left", bbox_to_anchor=(0.575, 1.0), alignment="left", handlelength=1.6, **K)
style.save(fig, "regime")
