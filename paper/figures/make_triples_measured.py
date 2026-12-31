"""Forced e cos(omega) against the measured value: (a) the 136 triples of the second sample (paper/data/triples_measured.csv, from research/heldout4b/pred6.py) and the first 20 (paper/data/thirdstars_tracks.csv, already in units of 1e-5); (b) the 188 new triples (paper/data/triples_new.csv, from research/heldout8/run8.py)."""
import matplotlib.pyplot as plt, numpy as np, pandas as pd, style
style.apply(); T = pd.read_csv(style.ROOT / "paper/data/triples_measured.csv")
fig, (ax, bx) = plt.subplots(1, 2, figsize=(style.PAGE, 0.47 * style.PAGE), sharey=True); lim = (3e-3, 6e3); U = 1e5
g = lambda v: np.clip(v * U, lim[0] * 1.15, None)


def points(ax, T):
    d = T[T.det]; o = T[~T.det]; up = o.e + 2 * o.ee
    ax.scatter(g(o.f50), up * U, marker="v", s=11, facecolor="white", edgecolor=style.UNDETECTED, lw=0.6, label="95% limit", zorder=2)
    ax.errorbar(g(d.f50), d.e * U, yerr=d.ee * U, xerr=[g(d.f50) - g(d.f16), g(d.f84) - g(d.f50)], fmt="o", ms=3.2, color=style.DETECTED, lw=0.5, alpha=0.85, label=r"detected above $3\sigma$", zorder=3)


points(ax, T); N8 = pd.read_csv(style.ROOT / "paper/data/triples_new.csv"); points(bx, N8); print("new:", len(N8), "detected", int(N8.det.sum()))
F = pd.read_csv(style.ROOT / "paper/data/thirdstars_tracks.csv"); F["y"] = F.ec.abs(); k = F.y > 3 * F.ee; c = lambda v: np.clip(v, lim[0] * 1.15, None); kw = dict(mec=style.INK, mew=0.7, ls="", zorder=5)
ax.plot(c(F.pc[~k]), (F.y + 2 * F.ee)[~k], "v", ms=4, mfc=style.UNDETECTED, label="95% limit, first 20", **kw)
ax.errorbar(c(F.pc[k]), F.y[k], yerr=F.ee[k], xerr=[c(F.pc[k]) - c(F.lo[k]), F.hi[k] - c(F.pc[k])], fmt="D", ms=4.5, mfc=style.DETECTED, mec=style.INK, mew=0.7, ecolor=style.INK, lw=0.6, label="detected, first 20", zorder=6)
print("first 20: detected", int(k.sum()), "of", len(F), "; at the left edge", int((F.pc < lim[0] * 1.15).sum()))
t = np.array([1e-1, 6e3])
for a, l in ((ax, "(a) First two samples"), (bx, "(b) New triples")):
    a.plot(t, t, color=style.INK, lw=0.9, label="equal", zorder=4); a.text(0.03, 0.96, l, transform=a.transAxes, va="top", fontsize=7)
    a.set(xscale="log", yscale="log", xlim=lim, ylim=(1, 1e5), xlabel=r"Predicted forced $|e\cos\omega|$ ($10^{-5}$)")
r = T[T.TIC == 170740143].iloc[0]; ax.annotate("KIC 5039441", (r.f50 * U, r.e * U), xytext=(-40, 22), textcoords="offset points", fontsize=6, ha="right", arrowprops=dict(arrowstyle="-", lw=0.5, color=style.MUTED))
ax.set(ylabel=r"Measured $|e\cos\omega|$ ($10^{-5}$)")
H = dict(zip(*ax.get_legend_handles_labels()[::-1])); N = [r"detected above $3\sigma$", "95% limit", "detected, first 20", "95% limit, first 20", "equal"]
fig.tight_layout(pad=0.3, rect=(0, 0, 1, 0.94)); fig.legend([H[n] for n in N], N, loc="upper center", ncols=5, columnspacing=1.4, handletextpad=0.4, handlelength=1.6, borderaxespad=0.2, **style.LEGEND); style.save(fig, "triples_measured")
