# Held-out test protocol (written before any light curve of these stars was downloaded or measured)

**Sample.** Double-lined orbits from Gaia DR3 (SB2, SB2C) and SB9, matched on the sky and in period (1%, allowing half/double) to the
TESS eclipsing-binary catalogue (Prsa+2022) or IJspeert+2024. Every star in sample D or the Kepler sample is removed by TIC number, as is TIC 339570153.
Cuts, all from catalogue values: 1 < P < 15 d; catalogue e < 0.05; predicted-delay error < 3 s; Tmag < 12; q > 0.5 (drops most Algols);
catalogue primary eclipse width <= 0.14 of the orbit; primary depth >= 0.01 (where listed); not evolved-and-cool (not both BP-RP > 0.75 and M_G < 3.3).
The list is `heldout_sample.csv` (69 systems). Nobody has seen their delays here. Catalogue eclipse phases were NOT looked at or used.

**Prediction.** x_pred = P |K2-K1| / (pi c), always positive: the heavier star is assumed hotter, so the primary (deeper) eclipse is the heavier star
being hidden, and the secondary comes late. beta = 1.

**Measurement.** `timing.measure`, unchanged, on 120-s SAP flux, background order 2, at most 10 sectors evenly picked.
Eclipse half width = P x 1.34 x (catalogue full width) / 2 (1.34 is the median calibration on the OLD sample); if no width is listed, rsum = 0.3.
Primary = deeper eclipse as measured; if d2 > d1 the sign of x is flipped.

**Ambiguous systems dropped (same rule as sample D):** measured d_shallow/d_deep > 0.955 and x_pred > 3 s.
**Error:** sqrt((1.2 x_err)^2 + 1.5^2) s: 1.2 from injections, 1.5 s for flux and model choice. Keep systems with final error < 10 s.

**Statistic.** `gridstat.run`, unchanged (narrow core + 0.02-wide part, beta free, error on prediction included), 2000 bootstraps, 2000 permutations.
**PASS** needs all three: permutation p < 0.05; bootstrap 95% range of beta excludes 0; the same range includes 1.
Simulated power 0.86 before measuring; expected 68% range of beta 0.8-1.2.
**Secondary checks, reported whatever they show, never used to rescue a fail:** final error < 5 s; Gaia only; SB9 only; excluded systems (q < 0.5, wide, evolved).
No other cut, sign rule or fitting change is allowed after measuring; failures to measure are counted and listed.
