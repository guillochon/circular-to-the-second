# Protocol, fixed before any measured offset was looked at (2026-12-27)

Already known from the literature when this was written: KIC 6131659 (total 67.2 s, light travel 23.1 s, Bass+2012) and KIC 5738698 (total ~94-99 s, predicted 1.5-2 s, Matson+2016). Neither may be used as evidence for the effect.

Quantity: x = T_sec - T_pri - P/2, folded to (-P/2, P/2]; T_sec is compared with the mean of the two neighbouring primaries, which removes slow third-body and drift terms to first order.
Prediction: p = P (K2 - K1) / (pi c) (= (a sin i / c)(1-q)/(1+q)). "1" is the star eclipsed at the deeper minimum. If the velocity primary is not the star eclipsed at primary minimum the sign of p flips: check with temperatures, never with x.

Sample K: all systems with K1 and K2 in Matson+2017 (J/AJ/154/216, table35) and both eclipse types in Gies+2015 (J/AJ/150/178). Times are published, not mine. Excluded before looking: published e > 0.02. KIC 5738698 kept in the fit but reported with and without.
Sample D: DEBCat, V<13, 1<P<15 d, (R1+R2)/a<0.45, logg>3 for both, 120-s SPOC light curves; my own timing.
Main analysis: K. D is a second, independent test.

Main test: x_i = beta p_i + noise; noise is a two-part mixture: narrow core, width sqrt(timing^2 + (2P s/pi)^2) with one common s = rms of e cos w, plus a broad part with s = 0.02 for eccentric systems. Free: beta, s, narrow fraction. beta = 1 is the light-travel prediction.
Success: beta within 2 sigma of 1 AND beta = 0 excluded at >3 sigma. Significance also from 10,000 permutations of p among systems.
Error on beta: bootstrap over systems.
Controls: |p| < 3 s systems must average zero; their scatter is the empirical floor.
Robustness, decided now: drop semi-detached (q<0.3); drop each system in turn; use simple median of x/p for p>10 s.
Dead if: beta error >0.5, or the floor in the controls exceeds 30 s, or beta is inconsistent with 1 for reasons traced to asymmetric eclipses.
Injection: shift secondaries in light curves by known amounts and recover (sample D pipeline and Kepler checks).
Sun Dec 27 18:06:54 PST 2026

## Addendum for sample D, written before any TESS offset was measured (sample K result already seen)
- Sample K, seen: beta 2.0 (95% 0.9 to 3.1); unstable, spotted systems run late. So sample D adds one pre-set quality cut: error on x (sector-to-sector) < 5 s. Both cut and uncut results are reported.
- "Primary" = deeper eclipse = hotter star behind. Sign of p from catalogue temperatures: if star 2 is hotter, p flips. Systems with missing temperatures, or |dlogT|<0.005 and |p|>3 s, are dropped.
- Midpoint = best symmetric template (generalised Mikulasek profile) on SAP flux with a local quadratic background; PDCSAP is the cross-check.
- Same mixture test, same success rule. |x|>0.02P goes in the broad part as before.
- Kepler sample stars with TESS data are measured the same way as a cross-check of the published times, not as new evidence.

## Corrections made AFTER seeing sample D results
1. The bracketed equivalence "(= (a sin i / c)(1-q)/(1+q))" above is wrong by a factor 2: P(K2-K1)/(pi c) = 2 (a sin i/c)(1-q)/(1+q). The sample D code used the wrong form, and the first run gave beta = 1.90 (all) and 2.10 (error < 5 s). The error was found because of that result, then proved by a direct ray-timing calculation. Sample K always used the K1, K2 form.
2. The first code run took the first-found dip as primary even when it was the shallower one (20 systems). Fixed to "primary = deeper", as written in the protocol.
