# For each primitive v given as a:b,c:d,e:f and subgroup S in {K4,F} of G4:
# count elements g of S with g v = lambda v (mod 4) and det(lambda^{-1} g) = +-i (mod 4). Expect 0.
import sys,pickle
exec(open('checks_lib.py').read())
D=pickle.load(open(sys.argv[1],'rb')); S=D[sys.argv[2]]
def det(A):
    a=lambda i,j:A[3*i+j]; d=(0,0)
    for p,sg in [((0,1,2),1),((1,2,0),1),((2,0,1),1),((0,2,1),-1),((2,1,0),-1),((1,0,2),-1)]:
        t=gm(gm(a(0,p[0]),a(1,p[1])),a(2,p[2])); d=ga(d,(sg*t[0],sg*t[1]))
    return md(d,4)
for spec in sys.argv[3:]:
    w=[tuple(int(t) for t in c.split(':')) for c in spec.split(',')]
    stab=bad=0
    for g in S:
        gw=[md(ga(ga(gm(g[3*i],w[0]),gm(g[3*i+1],w[1])),gm(g[3*i+2],w[2])),4) for i in range(3)]
        for lam in U:
            if gw==[md(gm(lam,x),4) for x in w]:
                stab+=1
                if det(tuple(gm(gc(lam),x) for x in g)) in [(0,1),(0,3)]: bad+=1
                break
    print(f"{sys.argv[2]} v={spec:22s} line stabiliser mod 4: {stab:4d}  normalised det +-i: {bad}")
