# Held-out test 7: the final mass and radius procedure on new triples
Fixed 2026-12-31 before any light curve of these stars was downloaded. Reason: a referee noted that the agreement in size (alpha=0.84, 0.64-0.99) was found
after the masses and radii had been revised on the same 136 triples. Files hashed in protocol7.sha256.

Sample: `sample7.csv` (`sel7.py`): the 63 triples of the candidate list of test 4 (DR4 outer orbit, significance>10, P3>20 d, two-minute TESS data) that were never
timed in this project, with 5<P<15 d and P3/P>10. Test 4 left them out only because it was limited to P<5 d.
Timing: `local.py`, SAP flux, up to 5 sectors, unchanged from test 4. Kept: measured; both depths above 0.001; period within 1% of the catalog; error of x below 30 s;
light-curve fit (`lcg.py`) returned a result. No star is repaired or dropped for another reason.
Prediction: `lcg.py`, `iso.py`, `pred6.py` exactly as for the 136 triples (seed 6), with DR4 inner velocities where the period matches within 1%.
Test: `ftest.py`, seed 1, 2000 permutations within three equal period groups.

Primary criteria:
1. p<0.01 for alpha>0 against alpha=0.
2. The 95% range of alpha overlaps 0.64-0.99 (the published range).
3. Among stars whose predicted 16th percentile is above 5 times the error, at most 10% lie below the 2.5% point of their own prediction.
Passes only if all hold. Also reported: whether the range excludes 3.2 (the scale with the original masses), detections above and below a prediction of 1e-4,
pairs with the third star above/below 20% of the precession, pairs that fit the tracks (chi<6), |e cos w|<0.01, and the joint fit with the 136.

Simulated power (`pw7.py`, 10 trials, 30 stars, old predictions, circular share 0.6): p<0.01 in 9 of 10 for alpha=1 and 0 of 10 for alpha=0; median 95% range 0.4-1.4.
With alpha=3.2, 2 of 10 ranges overlap 0.64-0.99.
Known limits: tides are weaker at P>5 d, so more pairs keep an eccentricity of their own, which lowers the sensitivity. Astrometry gives no sign. Coplanar orbits are assumed.
