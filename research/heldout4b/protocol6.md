# Second analysis of the 136 triples: measured masses and radii
Fixed 2026-12-31 after iso.py was tuned and checked on DEBCat stars only, before it was applied to any triple.
Not blind: the timing of the 136 triples is known, and an earlier recipe (uni.py) had already shown that better inputs remove most of the threefold excess.
1. Inputs. Radii, radius ratio, surface-brightness ratio and third light from `lcg.py`; masses from `iso.py` (both stars the same age on Claret tracks, absolute G, and DR4 K1 where it exists: 70% right to 4%, 30% too low from blending). Solar composition. Star 1 is the star of the deeper eclipse; m2 > m1 is allowed.
2. Third-star mass, outer orbit and errors as in protocol 4 (`predict.py`). Precession from the fitted radii and the apsidal constants of the tracks. No star is dropped.
3. Statistic: `ftest.py` unchanged (seed 1, 2000 permutations in three period groups), same timing.
4. Reported whatever they show: alpha for all; third star > 20% and <= 20% of the precession with the new shares; flat (outer orbit within 15 deg of edge-on) and tilted; error with 2 x lopsided-light delay added; good fits only (chi < 6); detections above and below 1e-4; exchanges of e3 and of outer orbits; protocol 4 criteria 1-3.
5. Sign test: rules of protocol 5 with the new light-travel term, predicted sizes and heavier star (needs > 90% certainty of which star is heavier).
Correction, 2026-12-31, after the first run: the G-band corrections of iso.py had been entered from memory and were wrong by up to 0.7 mag below 4500 K. They and the low-mass sequence now come from the Pecaut & Mamajek table. Everything was rerun; the first results are kept in v1/ (alpha 0.83, 0.64-0.99).
