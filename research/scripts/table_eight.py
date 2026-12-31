"""Rows of Table 1 from paper/data/budget8.csv."""
import pandas as pd, numpy as np, json, pathlib
D=pathlib.Path(__file__).resolve().parents[2]/'paper/data'; T=pd.read_csv(D/'budget8.csv').sort_values('pred',ascending=False); K=json.load(open(D/'k8.json'))
for r in T.itertuples():
    P=K[r.sys]['P']; f=np.pi/2/P/86400*1e5
    print(f"{r.sys.replace(' ','~')} & {P:.2f} & {r.pred:.1f} & ${r.x:.1f}\\pm{r.err:.1f}$ & ${(r.x-r.pred)*f+0:.1f}\\pm{r.err*f:.1f}$ \\\\")
