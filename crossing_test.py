# Test of the plane-curve argument: a genus-1 geodesic B^1_v (d>=2) must cross type-B mirrors only orthogonally,
# i.e. no type-B w (norm 1, all coordinates odd) with 0 < |H(v,w)|^2 < d.  Search w with entries |re|,|im|<=R.
import sys, itertools, re
R=int(sys.argv[2])
vals=[(a,b) for a in range(-R,R+1) for b in range(-R,R+1)]
def n(z): return z[0]*z[0]+z[1]*z[1]
odd=[z for z in vals if (z[0]+z[1])%2]
W=[w for w in itertools.product(odd,repeat=3) if n(w[0])+n(w[1])-n(w[2])==1]
def H(v,w): # sum v_k conj(w_k) h_k
    s=[0,0]
    for k,h in zip(range(3),(1,1,-1)):
        a,b=v[k]; c,d=w[k]; s[0]+=h*(a*c+b*d); s[1]+=h*(b*c-a*d)
    return s
rows=[]
for line in open(sys.argv[1]):
    m=re.match(r"d=\s*(\d+) v=(\(\(.*?\)\))\s+(index>192|index=(\d+).*genus=(\d+))",line)
    if not m: continue
    d=int(m.group(1)); v=eval(m.group(2)); g=m.group(5)
    wit=any(0<n(H(v,w))<d for w in W)
    rows.append((d,g,wit))
from collections import Counter
print("type-B search vectors:",len(W))
for k,c in sorted(Counter((d,g,wit) for d,g,wit in rows).items(), key=lambda t:(t[0][0],str(t[0][1]))):
    print(f"d={k[0]:2d} genus={k[1] or '(N>16)':6s} non-orthogonal crossing found={k[2]}: {c}")
