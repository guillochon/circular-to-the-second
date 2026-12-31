# Held-out test 8: the final mass and radius procedure on a second, larger set of new triples
Fixed 2026-12-31 before any light curve of these 275 stars was downloaded. Files hashed in protocol8.sha256.
Why: a referee noted that the size agreement (scale 0.84, 0.64-0.99) was found after the masses and radii were revised on the same 136 triples.
Test 7 (63 stars with P=5-15 d) came first and FAILED its criteria for lack of data: only 8 stars passed the cuts (p=0.27, scale 0.10-8.79). It is reported together with this test whatever this one shows.

Sample: `sample8.csv` (`sel8.py`): all Gaia DR4 eclipsing binaries with a DR4 outer orbit (same solution types, significance>10, P3>20 d, 1<P<5 d, P3/P>10 as in test 4)
that no earlier test, candidate list or sample of this project contains, and that have 200 s full-frame light curves from TESS-SPOC (sectors 56 on).
They were left out before because they have no two-minute data.
Timing: `local.py` unchanged except for the exposure time (200 s for 120 s), SAP flux, up to 5 sectors evenly spaced. Checked beforehand on 40 of the 136 published triples (val8b.csv, resval.json):
39 within the error limit, no difference above 3 sigma, median difference 0.7 s.
Kept: measured; both depths above 0.001; period within 1% of the Gaia period; error of x below 30 s; light-curve fit returned a result. No star is repaired, and none is dropped for another reason.
Prediction: `lcg.py`, `iso.py`, `pred6.py` exactly as for the 136 (seed 6), with DR4 inner velocities where the period matches within 1%.
Test: `ftest.py`, seed 1, 2000 permutations within three equal period groups.

Criteria. The prediction passes only if all hold:
1. p<0.01 for scale>0 against scale=0.
2. The 95% range of the scale overlaps the published 0.64-0.99 and excludes 3.2, the scale found with the original masses.
3. The share detected above 3 sigma is higher for predictions above 1e-4 than below (Fisher p<0.01).
4. Among stars whose predicted 16th percentile is above 5 times the error, at most 10% lie below the 2.5% point of their own prediction.
Also reported: third star above/below 20% of the precession; chi<6; |e cos w|<0.01; with velocities; P3<1500 d; error<10 s; joint fit with the 136.

Simulated power (`pw8.py`, 8 trials each, 100 stars, 7 s errors): criterion 1 met in 88% for scale 0.84, 1 and 3.2 and in none for 0. Criterion 2 met in all trials at 0.84 and 1, and in about one in ten at 3.2.
Known limits: orbits are taken as coplanar; Gaia eclipse depths and periods select the sample; 200 s data and larger pixels let in more light of neighbors, which lcg.py fits as third light.
