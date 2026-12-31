"""Forced e cos(omega) against the measured value for the 136 triples of the larger sample (paper/data/triples_measured.csv, from research/heldout4b/pred6.py) and the first 20 (paper/data/thirdstars_tracks.csv, already in units of 1e-5)."""
import matplotlib.pyplot as plt, numpy as np, pandas as pd, style
style.apply(); T = pd.read_csv(style.ROOT / "paper/data/triples_measured.csv")
fig, ax = plt.subplots(figsize=(style.COLUMN, 0.95 * style.COLUMN)); lim = (3e-3, 6e3); U = 1e5
d = T[T.det]; o = T[~T.det]; g = lambda v: np.clip(v * U, lim[0] * 1.15, None)
up = o.e + 2 * o.ee
ax.scatter(g(o.f50), up * U, marker="v", s=11, facecolor="white", edgecolor=style.UNDETECTED, lw=0.6, label="95% limit", zorder=2)
ax.errorbar(g(d.f50), d.e * U, yerr=d.ee * U, xerr=[g(d.f50) - g(d.f16), g(d.f84) - g(d.f50)], fmt="o", ms=3.2, color=style.DETECTED, lw=0.5, alpha=0.85, label=r"detected above $3\sigma$", zorder=3)
F = pd.read_csv(style.ROOT / "paper/data/thirdstars_tracks.csv"); F["y"] = F.ec.abs(); k = F.y > 3 * F.ee; c = lambda v: np.clip(v, lim[0] * 1.15, None); kw = dict(mec=style.INK, mew=0.7, ls="", zorder=5)
ax.plot(c(F.pc[~k]), (F.y + 2 * F.ee)[~k], "v", ms=4, mfc=style.UNDETECTED, label="95% limit, first 20", **kw)
ax.errorbar(c(F.pc[k]), F.y[k], yerr=F.ee[k], xerr=[c(F.pc[k]) - c(F.lo[k]), F.hi[k] - c(F.pc[k])], fmt="D", ms=4.5, mfc=style.DETECTED, mec=style.INK, mew=0.7, ecolor=style.INK, lw=0.6, label="detected, first 20", zorder=6)
print("first 20: detected", int(k.sum()), "of", len(F), "; at the left edge", int((F.pc < lim[0] * 1.15).sum()))
t = np.array([1e-1, 6e3]); ax.plot(t, t, color=style.INK, lw=0.9, label="equal", zorder=4)
r = T[T.TIC == 170740143].iloc[0]; ax.annotate("KIC 5039441", (r.f50 * U, r.e * U), xytext=(-40, 22), textcoords="offset points", fontsize=6, ha="right", arrowprops=dict(arrowstyle="-", lw=0.5, color=style.MUTED))
ax.set(xscale="log", yscale="log", xlim=lim, ylim=(1, 1e5), xlabel=r"Predicted forced $|e\cos\omega|$ ($10^{-5}$)", ylabel=r"Measured $|e\cos\omega|$ ($10^{-5}$)")
H = dict(zip(*ax.get_legend_handles_labels()[::-1])); N = [r"detected above $3\sigma$", "95% limit", "detected, first 20", "95% limit, first 20", "equal"]
ax.legend([H[n] for n in N], N, loc="lower left", bbox_to_anchor=(0, 1.0), ncols=3, columnspacing=1.0, handletextpad=0.4, handlelength=1.6, borderaxespad=0.2, **style.LEGEND); fig.tight_layout(pad=0.3); style.save(fig, "triples_measured")
