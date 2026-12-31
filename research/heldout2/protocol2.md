# Held-out test 2: binaries from Chen+2026 not measured before
Written before any TESS light curve of these stars was downloaded. Known in advance: Chen's fitted e for each star (their e < 0.05 is a cut below).

Sample (`sample2.csv`, 50 stars): in Chen+2026 Table 2, not in the DEBCat list or the first held-out list; 1 < P < 15 d; e < 0.05; flag = 0;
(R1+R2)/a < 0.4; filling factors < 0.8; q > 0.5; no star with R > 2.5 Rsun and Teff < 5500 K; at least one 2-min SPOC file.
Prediction: p = P (K2 - K1)/(pi c), star 1 = star eclipsed at the deeper minimum (Chen's label), Gaia DR3 velocities, quoted Gaia errors times 3.
Measurement: `timing.py` unchanged, SAP flux, at most 10 sectors, x = secondary - primary - P/2 with the deeper eclipse as primary.
Error = sqrt((1.2 xe)^2 + 1.5^2) s. Drop: no fit; error >= 10 s; depth ratio > 0.955 with |p| > 3 s.
Expected losses: about half (first test kept 53%). Simulated power at p < 0.05 with those losses: 0.69. A null result is therefore not evidence against light travel.

Primary: `gridstat.run`, one-sided permutation p < 0.05 (2000 shuffles).
Secondary, all reported whatever they show:
 a. beta and 95% range for this sample, and for both held-out samples together.
 b. Locking: among kept stars with max mass < 1.3 Msun and P > 3 d (P0 = 6 d), and >= 1.3 Msun and P > 5 d (P0 = 10 d), the number with
    |e cos w| + 2 sigma < 1e-4, against the number allowed if e = min(0.4 (P/P0)^(31/6), 0.05) and w is random (0.05 is the selection cut, so this favours locking).
 c. Width s of the circular group with these stars added.
