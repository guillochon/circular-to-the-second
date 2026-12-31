"""Measured secondary-eclipse offset against the light-travel prediction (paper/data/pop_dr4.csv, budget8.csv)."""
import matplotlib.pyplot as plt, numpy as np, pandas as pd, style
style.apply(); D = style.ROOT / "paper/data"
A = pd.read_csv(D / "pop_dr4.csv"); b = pd.read_csv(D / "budget8.csv")
fig, ax = plt.subplots(figsize=(style.COLUMN, 0.95 * style.COLUMN))
near = A[(A.x - A.p).abs() < 40]
near = near[~near.sys.isin(b.sys)]
for s, c, l, m in (("D", style.SAMPLES[0], "DEBCat", "o"), ("H", style.SAMPLES[1], "held-out", "s")):
    u = near[near.samp == s]
    ax.errorbar(u.p, u.x, u.e, u.pe, fmt=m, ms=2.5, lw=0.5, color=c, label=l, alpha=0.8)
ax.errorbar(b.pred, b.x, b.err, fmt="D", ms=4, lw=1, color=style.SAMPLES[2], label="eight well-timed pairs", zorder=5)
t = np.array([-6, 25]); ax.plot(t, t, color=style.INK, lw=0.9, label="light travel, circular orbit"); ax.axhline(0, color=style.MUTED, lw=0.7, ls="--")
ax.set(xlim=(-6, 24), ylim=(-25, 38), xlabel="Predicted light-travel offset (s)", ylabel="Measured offset $x$ (s)")
ax.legend(loc="upper left", **style.LEGEND); fig.tight_layout(pad=0.3); style.save(fig, "delay_dr4")
