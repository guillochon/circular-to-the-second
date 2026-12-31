"""Counts quoted in the paper for held-out test 4. A detection is |e cos w| above the light-travel term by 3 sigma."""
from pathlib import Path
import numpy as np, pandas as pd
R = Path(__file__).resolve().parents[2]; T = pd.read_csv(Path(__file__).with_name("tab4.csv"))
T["det"] = (T.e - T["lt"]) > 3 * np.hypot(T.ee, T.slt); s = T.f50 > 1e-4; close = T.m3 * T.P / T.P3; close = close > close.median(); un = T.dr < 0.8
n = lambda k: f"{(T.det & k).sum()} of {k.sum()}"
print("strong", n(s), "| other", n(~s), "| ratio of detected strong (16,50,84)", np.percentile((T.e / T.f50)[T.det & s], [16, 50, 84]).round(1))
print("close unequal", n(close & un), "| close equal", n(close & ~un), "| distant unequal", n(~close & un), "| distant equal", n(~close & ~un))
print("strong unequal", n(s & un), "strong equal", n(s & ~un), "P3 range", T.P3.min().round(), T.P3.max().round(), "median error", T.ee.median())
T[["TIC", "src", "P", "P3", "e3", "x", "xe", "e", "ee", "lt", "slt", "f16", "f50", "f84", "det", "cdf"]].to_csv(R / "paper/data/triples.csv", index=False)
