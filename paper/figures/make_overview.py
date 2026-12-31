"""Figure 1: sketch of the triple, not to scale."""
import matplotlib.pyplot as plt, numpy as np, style
style.apply()
fig, a = plt.subplots(figsize=(style.COLUMN, 0.47 * style.COLUMN))
t = np.linspace(0, 2 * np.pi, 300)
a.set_aspect("equal"); a.axis("off")
E3, A3 = 0.5, 3.4  # outer orbit, focus at the pair's center of mass
a.plot(A3 * (np.cos(t) + E3), A3 * np.sqrt(1 - E3**2) * np.sin(t) * 0.62, color=style.MUTED, lw=0.8)
u = 0.95; a.plot(A3 * (np.cos(u) + E3), A3 * np.sqrt(1 - E3**2) * np.sin(u) * 0.62, "o", ms=6, color=style.INK)
a.annotate("third star", (A3 * (np.cos(u) + E3), A3 * np.sqrt(1 - E3**2) * np.sin(u) * 0.62), xytext=(6, 4), textcoords="offset points", fontsize=style.LABEL_SIZE)
r = 0.95; a.plot(r * np.cos(t), r * np.sin(t), "--", color=style.MUTED, lw=0.8); a.plot(r * np.cos(t) + 0.22, r * np.sin(t), color=style.INK, lw=1.2)
a.plot(0, 0, "+", color=style.INK, ms=6); a.plot(0.22, 0, ".", color=style.INK, ms=5)
a.annotate("tides alone", (r * np.cos(2.5), r * np.sin(2.5)), xytext=(-10, 14), textcoords="offset points", fontsize=style.LABEL_SIZE, ha="right", color=style.INK, arrowprops=dict(arrowstyle="-", lw=0.5, color=style.MUTED))
a.annotate("with the third star", (r * np.cos(-0.9) + 0.22, r * np.sin(-0.9)), xytext=(18, -7), textcoords="offset points", fontsize=style.LABEL_SIZE, arrowprops=dict(arrowstyle="-", lw=0.5, color=style.INK))
a.set(xlim=(-3.4, 6.4), ylim=(-2.1, 2.1))
fig.tight_layout(pad=0.4); style.save(fig, "overview")
