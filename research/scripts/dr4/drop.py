import sys; sys.path.insert(0,'dr4'); from gridfit import *
Z=sets()['all'][0]
# remove systems with known DR4 orbits from the group, and compare
s=pd.read_csv('ast/seen.csv').set_index('sys'); o=Z.sys.map(s.orb|s.acc|s.wide); fit('no DR4 companion',Z[~o]); fit('DR4 companion',Z[o])
