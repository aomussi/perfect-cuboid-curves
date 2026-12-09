# Falsification sweep: all primitive v (small entries) with H(v,v)=d, split d (v^perp isotropic), d<=D.
# Cap coset enumeration at 192 (N<=16 <=> index<=192). Report any v with index<=192.
import sys, itertools, math, pickle, time
import importlib.util, os
_spec=importlib.util.spec_from_file_location('geod',os.path.join(os.path.dirname(os.path.abspath(__file__)),'geod_fixed.py'))
geod=importlib.util.module_from_spec(_spec); sys.modules['geod']=geod; _spec.loader.exec_module(geod)
from geod import G, herm, setup, units, canon4, F
from fractions import Fraction as Fr
# fast integer membership
def gi(z): return (int(z.r),int(z.i))
def mul(a,b): return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def prep(P,Pi):
    # common denominator
    den=1
    for i in range(3):
        for j in range(3):
            den=den*Pi[i][j].r.denominator//math.gcd(den,Pi[i][j].r.denominator)
            den=den*Pi[i][j].i.denominator//math.gcd(den,Pi[i][j].i.denominator)
    Pz=[[gi(P[i][j]) for j in range(3)] for i in range(3)]
    Qz=[[(int(Pi[i][j].r*den),int(Pi[i][j].i*den)) for j in range(3)] for i in range(3)]
    return Pz,Qz,den
U=[(1,0),(0,1),(-1,0),(0,-1)]
def member_fast(A,Pz,Qz,den):
    for mu in U:
        blk=[[mul(mu,(A[0][0],0)),mul(mu,(A[0][1],0)),(0,0)],[mul(mu,(A[1][0],0)),mul(mu,(A[1][1],0)),(0,0)],[(0,0),(0,0),(1,0)]]
        PB=[[ (sum(mul(Pz[i][k],blk[k][j])[0] for k in range(3)), sum(mul(Pz[i][k],blk[k][j])[1] for k in range(3))) for j in range(3)] for i in range(3)]
        ok=True; g=[]
        for i in range(3):
            for j in range(3):
                re=sum(mul(PB[i][k],Qz[k][j])[0] for k in range(3)); im=sum(mul(PB[i][k],Qz[k][j])[1] for k in range(3))
                if re%den or im%den: ok=False; break
                g.append((re//den,im//den))
            if not ok: break
        if not ok: continue
        best=None
        for u in U:
            t=tuple(((mul(u,x)[0])%4,(mul(u,x)[1])%4) for x in g)
            if best is None or t<best: best=t
        if best in F: return True
    return False
from geod import m2,i2,S,T,invariants
def cosets(Pz,Qz,den,cap):
    reps=[[[1,0],[0,1]]]; perm={'S':{},'T':{}}; i=0
    while i<len(reps):
        for name,s in (('S',S),('T',T)):
            Y=m2(reps[i],s); found=None
            for j,Rj in enumerate(reps):
                if member_fast(m2(Y,i2(Rj)),Pz,Qz,den): found=j; break
            if found is None:
                reps.append(Y); found=len(reps)-1
                if len(reps)>cap: return None
            perm[name][i]=found
        i+=1
    return reps,perm
def is_split(d):
    # (-1,d)_Q split iff d is a sum of two squares
    m=d
    p=2
    while p*p<=m:
        e=0
        while m%p==0: m//=p; e+=1
        if p%4==3 and e%2: return False
        p+=1
    return not (m>1 and m%4==3)
def gprim(v):
    # primitive over Z[i]: gcd of entries is a unit
    from math import gcd
    g=(0,0)
    def ggcd(a,b):
        while b!=(0,0):
            # a mod b in Z[i]
            n=b[0]*b[0]+b[1]*b[1]
            q=mul(a,(b[0],-b[1]))
            q=(round(q[0]/n),round(q[1]/n))
            r=(a[0]-mul(q,b)[0],a[1]-mul(q,b)[1])
            a,b=b,r
        return a
    for z in v: g=ggcd(g,z)
    return g[0]*g[0]+g[1]*g[1]==1
if __name__=="__main__":
    Dmax=int(sys.argv[2]); R=int(sys.argv[3])
    vals=[(a,b) for a in range(-R,R+1) for b in range(-R,R+1)]
    seen_d={}
    cands=[]
    for v in itertools.product(vals,repeat=3):
        d=v[0][0]**2+v[0][1]**2+v[1][0]**2+v[1][1]**2-v[2][0]**2-v[2][1]**2
        if d<=1 or d>Dmax or not is_split(d) or not gprim(v): continue
        # normalize: up to coordinate units/permutation of first two & signs: keep a canonical representative
        key=(d,tuple(sorted([v[0][0]**2+v[0][1]**2,v[1][0]**2+v[1][1]**2])),v[2][0]**2+v[2][1]**2, tuple(sorted([(v[0][0]%2,v[0][1]%2),(v[1][0]%2,v[1][1]%2)])),(v[2][0]%2,v[2][1]%2))
        if key in seen_d: continue
        seen_d[key]=v; cands.append(v)
    print(len(cands),"candidate vectors",flush=True)
    for v in sorted(cands,key=lambda v:(v[0][0]**2+v[0][1]**2+v[1][0]**2+v[1][1]**2-v[2][0]**2-v[2][1]**2)):
        d=v[0][0]**2+v[0][1]**2+v[1][0]**2+v[1][1]**2-v[2][0]**2-v[2][1]**2
        t=time.time()
        try:
            P,Pi,_,_=setup(v)
        except Exception as e:
            print("setup fail",v,e,flush=True); continue
        Pz,Qz,den=prep(P,Pi)
        res=cosets(Pz,Qz,den,192)
        if res is None:
            print(f"d={d:3d} v={v}  index>192 (N>16) excluded  [{time.time()-t:.0f}s]",flush=True)
        else:
            reps,perm=res
            n,c,e2,e3,g=invariants(perm,len(reps))
            print(f"d={d:3d} v={v}  index={n} N={Fr(n,12)} cusps={c} e2={e2} e3={e3} genus={g}  <-- N<=16",flush=True)
