# Held-out test 4: forced eccentricity in Gaia DR4 eclipsing triples
Fixed 2026-12-28 before any light curve of these stars was downloaded. Files hashed in protocol4.sha256.

Sample: `sample4.csv`. Eclipsing binaries (Gaia DR4 vari_eclipsing_binary, TESS-EBs, or the IJspeert catalog) with a DR4 outer orbit
(Orbital, AstroSpectroSB1 or OrbitalAlternative; P3>20 d; significance>10), two-minute TESS data, 1<P<5 d, P3/P>10, not timed before in this project.
Prediction: `predict.py` (coplanar secular forced eccentricity; masses from absolute G; mass difference from the eclipse depth ratio through the relation
fitted to the 130 calibration binaries, or from DR4 double-lined velocities when present; third-star mass from the photocentre orbit; 1000 draws).
Timing: `local.py`, SAP flux, up to 5 sectors evenly spaced through the available list, separate period in every sector.
The TESS depth ratio replaces the catalog one in the prediction. The depth ratio does not depend on the offset. Nothing else is changed after timing.
Kept: at least one sector measured; error of x below 30 s; both depths above 0.001; measured period within 1% of the catalog period.
If the catalog period is wrong by a factor 2, or no second eclipse is found, the star is dropped, not repaired.

Primary test (`ftest.py`, seed 1, 2000 permutations of the predictions inside three equal period groups), |e cos w| = pi|x|/(2P):
1. p<0.01 for scale alpha>0 against alpha=0;
2. the 95% range of alpha overlaps 0.5-2 (masses, tilts and the coplanar formula are not better than that);
3. among stars whose predicted 16th percentile is above 5 times the error, at most 10% lie below the 2.5% point of their own predicted distribution
   (tides cannot remove the forced part, so a star that is too circular counts against the model).
The prediction passes only if all three hold.
Reported whatever they show: P<3 d; P3<1500 d; tilt-independent subsets by catalog; Spearman coefficient; list of stars too circular.
Simulated power (16 trials each): 1.00 for alpha=1 with circular share 0.7 or 0.4; 0 of 16 false detections at p<0.05 for alpha=0.
Known limits: outer periastron has a 180 degree ambiguity from astrometry, so only |e cos w| is tested. The eclipsing pair is assumed to be the brighter part of the
astrometric source. A tight third star may also leave free eccentricity through tilted-orbit cycles, which can mimic part of the correlation.
