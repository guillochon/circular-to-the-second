"""Sample of held-out test 7: triples of cand.csv (research/heldout4/build.py) never timed, 5<P<15 d."""
import pandas as pd,glob
D=pd.read_csv('../trip/cand.csv',dtype={'src':str}); S=pd.read_csv('../trip/sample4.csv'); k=(~D.TIC.isin(S.TIC))&~D.used&D.P.between(5,15)&(D.P3/D.P>10); N=D[k].drop(columns=['used','pc','p16','p84','p','pe','m3'])
O=pd.concat([pd.read_csv(f,dtype={'source_id':str}) for f in glob.glob('../trip/tap/n[0-3].csv')]).rename(columns={'period':'per'}); O=O[O.source_id.isin(N.src)&O.semi_amplitude_primary.notna()].merge(N[['src','P']],left_on='source_id',right_on='src'); O=O[abs(O.per/O.P-1)<.01]
O.drop(columns=['src','P']).to_csv('inner7.csv',index=False); N.to_csv('sample7.csv',index=False); print(len(N),'inner velocities',O.source_id.nunique(),O.solution_type.value_counts().to_dict())
