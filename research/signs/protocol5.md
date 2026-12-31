# Sign test: does the third star predict whether the secondary eclipse is early or late?
Fixed 2026-12-31 after the outer directions were measured (wfit.csv) and validated on nine systems with Gaia velocities, and before any comparison with the sign of e cos w.
Not blind to: the sizes and signs of x (known since test 4), the excess at small precession share, and the sign match of TIC 63192395 (excluded from the count).
1. Direction s (sel.py `dir`): >= 2 sectors; likelihood ratio of the two directions > 100; fitted amplitude has the same sign, > 3 sigma, > 0.5 of Gaia's value, and below the physical limit.
2. Sample: the 136 triples of test 4 with e cos w detected above light travel at 3 sigma, |e cos w| < 0.01, predicted size > 1e-5, direction known, and sign of cos w sure at > 90%.
3. Predicted sign = s * sign(cos w_Gaia) for a coplanar, prograde outer orbit, with the star of the deeper eclipse the heavier one. Measured sign = sign of (offset - light travel).
4. Primary result: number of matches against 20000 random reassignments of the predicted signs within the sample (one-sided), which allows for an excess of positive offsets. Support if p < 0.05. Matches below one half would count against forced eccentricity.
5. Secondary, reported whatever they give: the pairs where the third star causes > 20% of the precession; predictions > 1e-4; TIC 255802749 and Gaia 6439 of the first sample; depth ratio < 0.9.
6. All numbers are reported, also if the test fails.
