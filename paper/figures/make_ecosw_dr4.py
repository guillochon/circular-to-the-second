"""e cos(omega) after the light-travel correction, against period (paper/data/pop_dr4.csv)."""
import matplotlib.pyplot as plt, numpy as np, pandas as pd, style
style.apply(); A = pd.read_csv(style.ROOT / "paper/data/pop_dr4.csv")
fig, ax = plt.subplots(figsize=(style.COLUMN, 0.95 * style.COLUMN))
s = A.ec.abs() > 4 * A.ee; m = A[["m1", "m2"]].max(axis=1); hot = m >= 1.3
for h, c, l in ((hot, style.HOT, r"$M\geq1.3\,M_\odot$"), (~hot, style.COOL, r"$M<1.3\,M_\odot$")):
    u = A[s & h]; ax.errorbar(u.P, u.ec.abs(), u.ee, fmt="o", ms=3, lw=0.6, color=c, label=l + ", detected")
    u = A[~s & h]; ax.scatter(u.P, u.ec.abs() + 2 * u.ee, marker="v", s=12, facecolors="none", edgecolors=c, lw=0.7, label=l + ", 95% limit")
ax.axhspan(1e-6, 2.1e-5, color=style.MUTED, alpha=0.25, lw=0); ax.text(9.5, 8e-6, "circular group\n(95% limit)", fontsize=6, ha="center")
ax.set(xscale="log", yscale="log", ylim=(4e-6, 5), xlim=(1, 15), xlabel="Orbital period (d)", ylabel=r"$|e\cos\omega|$")
ax.set_xticks([1, 2, 3, 5, 10]); ax.set_xticklabels(["1", "2", "3", "5", "10"]); ax.minorticks_off()
ax.legend(loc="upper left", **style.LEGEND); fig.tight_layout(pad=0.3); style.save(fig, "ecosw_dr4")
