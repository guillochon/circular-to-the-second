"""Circularization e-folds from the zero-age main sequence to the age of each binary, against R1/a (paper/data/tide_tracks.csv)."""
import matplotlib.pyplot as plt, numpy as np, pandas as pd, style
style.apply(); O = pd.read_csv(style.ROOT / "paper/data/tide_tracks.csv")
fig, ax = plt.subplots(figsize=(style.COLUMN, 0.85 * style.COLUMN)); LOW = 1e-8
for cool, c, n in ((False, style.HOT, "radiative"), (True, style.COOL, "convective")):
    for e, mk in ((False, "o"), (True, "x")):
        u = O[(O.cool == cool) & (O.ecc == e)]; lo = np.clip(u.nlo, LOW, None); y = np.clip(u.n, LOW, None)
        ax.vlines(u.r1a, lo, u.nhi, color=c, lw=0.5, alpha=0.5)
        ax.scatter(u.r1a, y, marker=mk, s=14, lw=0.8, color=c, zorder=3, label=f"{n}, {'eccentric' if e else 'circular'}")
ax.axhline(1, color=style.INK, lw=0.7); ax.axhline(8, color=style.MUTED, lw=0.7, ls="--")
ax.set(yscale="log", ylim=(LOW, 1e4), xlabel=r"$R_1/a$", ylabel=r"Circularization $e$-foldings to date")
ax.legend(loc="lower right", **style.LEGEND); fig.tight_layout(pad=0.3); style.save(fig, "tide_tracks")
