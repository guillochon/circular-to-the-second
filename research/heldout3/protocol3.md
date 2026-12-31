# Held-out test 3: double-lined eclipsing binaries from Gaia DR4 not measured before
Written before any TESS light curve of these stars was downloaded or measured (Mon Dec 28 09:13:42 PST 2026).

Sample (`sample3.csv`, 77 stars). Gaia DR4 nss_two_body_orbit, types SB2, AstroSpectroSB2, SB2ScanAngle* (K1, K2) and EclipsingSpectroSB2 (K1 and mass ratio, K2 = K1/q),
matched within 4 arcsec and to 1% in period (half and double allowed) to the TESS eclipsing-binary catalogs of Prsa+2022 and IJspeert+2024.
Same cuts as test 1: 1 < P < 15 d; e < 0.05; predicted-delay error < 3 s; Tmag < 12; q > 0.5; catalog primary width <= 0.14; depth >= 0.01 where listed; not (BP-RP > 0.75 and M_G < 3.3), DR4 photometry and parallax.
Removed: every star in the DEBCat or Kepler samples and in held-out tests 1 and 2, whether or not it gave a result.
Prediction, measurement, sign rule, ambiguity rule and errors: unchanged from test 1 (heavier star assumed hotter, so p = P |K2-K1|/(pi c) > 0; half width 1.34 x catalog width / 2, or rsum 0.3 if none;
SAP flux, at most 10 sectors; error = sqrt((1.2 xe)^2 + 1.5^2) s; drop error >= 10 s and depth ratio > 0.955 with p > 3 s).
No star is added or removed after measurement for any other reason.

Primary: gridstat.run, 2000 bootstraps, 2000 permutations. PASS needs all three: permutation p < 0.05; bootstrap 95% range of beta excludes 0; the range includes 1. Simulated power (p < 0.05) 0.97.
Secondary, reported whatever they show: error < 5 s only; SB2 orbits only; all DR4-based held-out stars together (tests 1, 2 and 3 with DR4 velocities);
test 1 repeated with DR4 velocities, with and without the stars that have no DR4 double-lined orbit; width s of the circular group with all of them.
