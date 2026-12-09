# For primitive v in Z[i]^3 with H(v,v)=d>0 and v^perp isotropic (split case),
# compute Gamma_v = Lambda ∩ Stab(v) acting on B^1_v as a subgroup of PSL2(Z), by coset enumeration.
import sys, pickle, itertools
from fractions import Fraction as Fr
D=pickle.load(open(sys.argv[1],'rb')); F=D['F']
H=(1,1,-1)
class G:
    __slots__=('r','i')
    def __init__(s,r,i=0): s.r=Fr(r); s.i=Fr(i)
    def __add__(s,o): o=o if isinstance(o,G) else G(o); return G(s.r+o.r,s.i+o.i)
    def __sub__(s,o): o=o if isinstance(o,G) else G(o); return G(s.r-o.r,s.i-o.i)
    def __mul__(s,o): o=o if isinstance(o,G) else G(o); return G(s.r*o.r-s.i*o.i,s.r*o.i+s.i*o.r)
    __rmul__=__mul__
    def conj(s): return G(s.r,-s.i)
    def norm(s): return s.r*s.r+s.i*s.i
    def inv(s): n=s.norm(); return G(s.r/n,-s.i/n)
    def isint(s): return s.r.denominator==1 and s.i.denominator==1
    def __repr__(s): return f"({s.r}+{s.i}i)"
def herm(x,y): 
    t=G(0)
    for k in range(3): t=t+H[k]*(x[k]*y[k].conj())
    return t
def det3(m):
    return (m[0][0]*(m[1][1]*m[2][2]-m[1][2]*m[2][1]) - m[0][1]*(m[1][0]*m[2][2]-m[1][2]*m[2][0]) + m[0][2]*(m[1][0]*m[2][1]-m[1][1]*m[2][0]))
def inv3(m):
    d=det3(m).inv()
    c=[[None]*3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            r=[x for x in range(3) if x!=j]; cc=[x for x in range(3) if x!=i]
            minor=m[r[0]][cc[0]]*m[r[1]][cc[1]]-m[r[0]][cc[1]]*m[r[1]][cc[0]]
            c[i][j]=minor*d if (i+j)%2==0 else G(0)-minor*d
    return c
def mm(a,b):
    return [[sum((a[i][k]*b[k][j] for k in range(3)),G(0)) for j in range(3)] for i in range(3)]
units=[G(1),G(0,1),G(-1),G(0,-1)]
def canon4(m):
    best=None
    for u in units:
        t=tuple((int((u*m[i][j]).r)%4,int((u*m[i][j]).i)%4) for i in range(3) for j in range(3))
        if best is None or t<best: best=t
    return best
def setup(v):
    v=[G(*z) for z in v]
    d=herm(v,v)
    R=4
    vals=[G(a,b) for a in range(-R,R+1) for b in range(-R,R+1)]
    iso=[]
    for x in itertools.product(vals,repeat=3):
        x=list(x)
        if all(t.norm()==0 for t in x): continue
        if herm(x,x).norm()==0 and herm(x,v).norm()==0: iso.append(x)
    # pick f1,f2 with H(f1,f2)!=0
    best=None
    for f1 in iso[:400]:
        for f2 in iso[:400]:
            k=herm(f1,f2)
            if k.norm()!=0:
                best=(f1,f2,k); break
        if best: break
    f1,f2,k=best
    lam=G(0,1)*k  # H(f1, lam f2) = k conj(lam) = -i|k|^2 : purely imaginary
    f2=[lam*t for t in f2]
    from math import gcd as _g
    def zprim(f):
        c=0
        for t in f: c=_g(c,_g(int(t.r),int(t.i)))
        return [G(t.r/c,t.i/c) for t in f]
    f1=zprim(f1); f2=zprim(f2)
    # saturate real span W=R f1+R f2 in Z[i]^3 = Z^6
    B=[[f1[k].r,f2[k].r] for k in range(3)]+[[f1[k].i,f2[k].i] for k in range(3)]
    # saturated lattice {(x,y) in Q^2 : B(x,y) in Z^6}, searched with denominators up to 64
    from math import gcd, lcm
    gens=[(Fr(1),Fr(0)),(Fr(0),Fr(1))]
    for den in range(2,65):
        for p in range(den):
            for q in range(den):
                x,y=Fr(p,den),Fr(q,den)
                if all((row[0]*x+row[1]*y).denominator==1 for row in B): gens.append((x,y))
    L=1
    for g in gens: L=lcm(L,g[0].denominator,g[1].denominator)
    vecs=[(int(g[0]*L),int(g[1]*L)) for g in gens]
    assert all(Fr(a,L)==g[0] and Fr(b,L)==g[1] for (a,b),g in zip(vecs,gens))
    # basis of the Z-span: u with first coordinate gcd, then (0,g2)
    def egcd(a,b):
        if b==0: return (abs(a),(1 if a>=0 else -1),0)
        g,x,y=egcd(b,a%b); return (g,y,x-(a//b)*y)
    u=(0,0)
    for vv in vecs:
        g,x,y=egcd(u[0],vv[0]); u=(g,x*u[1]+y*vv[1])
    g2=0
    for vv in vecs:
        if u[0]: kk=vv[0]//u[0]; g2=gcd(g2,vv[1]-kk*u[1])
        else: g2=gcd(g2,vv[1])
    g2=gcd(g2,0)
    b1,b2=u,(0,g2)
    e1=[f1[k]*Fr(b1[0],L)+f2[k]*Fr(b1[1],L) for k in range(3)]
    e2=[f1[k]*Fr(b2[0],L)+f2[k]*Fr(b2[1],L) for k in range(3)]
    assert all(t.isint() for t in e1+e2)
    cols=[[e1[k].r for k in range(3)]+[e1[k].i for k in range(3)],[e2[k].r for k in range(3)]+[e2[k].i for k in range(3)]]
    mg=0
    for p in range(6):
        for q in range(p+1,6): mg=_g(mg,int(cols[0][p]*cols[1][q]-cols[0][q]*cols[1][p]))
    assert mg==1, ("real lattice not saturated", mg)
    P=[[e1[i],e2[i],v[i]] for i in range(3)]
    return P,inv3(P),d,(e1,e2)
def member(A,P,Pi):
    for mu in units:
        blk=[[mu*A[0][0],mu*A[0][1],G(0)],[mu*A[1][0],mu*A[1][1],G(0)],[G(0),G(0),G(1)]]
        g=mm(mm(P,blk),Pi)
        if all(g[i][j].isint() for i in range(3) for j in range(3)):
            if canon4(g) in F: return True
    return False
def m2(a,b): return [[a[0][0]*b[0][0]+a[0][1]*b[1][0],a[0][0]*b[0][1]+a[0][1]*b[1][1]],[a[1][0]*b[0][0]+a[1][1]*b[1][0],a[1][0]*b[0][1]+a[1][1]*b[1][1]]]
def i2(a): return [[a[1][1],-a[0][1]],[-a[1][0],a[0][0]]]
S=[[0,-1],[1,0]]; T=[[1,1],[0,1]]
def enumerate_cosets(P,Pi,cap=3000):
    reps=[[[1,0],[0,1]]]; perm={'S':{},'T':{}}
    i=0
    while i<len(reps):
        for name,s in (('S',S),('T',T)):
            Y=m2(reps[i],s); found=None
            for j,Rj in enumerate(reps):
                if member(m2(Y,i2(Rj)),P,Pi): found=j; break
            if found is None:
                reps.append(Y); found=len(reps)-1
                if len(reps)>cap: return None
            perm[name][i]=found
        i+=1
    return reps,perm
def invariants(perm,n):
    Sp=perm['S']; Tp=perm['T']
    seen=set(); cusps=0
    for i in range(n):
        if i in seen: continue
        cusps+=1; j=i
        while j not in seen: seen.add(j); j=Tp[j]
    e2=sum(1 for i in range(n) if Sp[i]==i)
    e3=sum(1 for i in range(n) if Tp[Sp[i]]==i)  # coset·S·T
    g=1+Fr(n,12)-Fr(e2,4)-Fr(e3,3)-Fr(cusps,2)
    return n,cusps,e2,e3,g
if __name__=="__main__":
    for spec in sys.argv[2:]:
        v=[tuple(int(t) for t in c.split(':')) for c in spec.split(',')]
        P,Pi,d,_=setup(v)
        res=enumerate_cosets(P,Pi)
        if res is None: print(spec,"d=",d.r,"index > cap"); continue
        reps,perm=res; n=len(reps)
        n,c,e2,e3,g=invariants(perm,n)
        print(f"v={spec:28s} d={d.r}  [PSL2(Z):Γ]={n}  N={Fr(n,12)}  cusps={c}  e2={e2}  e3={e3}  genus={g}",flush=True)
