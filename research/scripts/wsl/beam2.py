import re
s=open('asym.py').read(); s=re.sub(r"stars=dict\(.*\)\n","stars=dict(V788=(4.966,2.02,1.592,2.67,1.60,7820,7410),V1229=(2.461,2.22,1.557,1.84,1.44,10200,7670))\n",s); i=s.index("    # A:"); j=s.index("    # B:"); exec(s[:i]+s[j:],{'__name__':'__main__'})
