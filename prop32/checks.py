# Finite checks for Proposition 3.1(1) and Lemma 3.3 (structure of B^2/Gamma_P).
# Usage (from this directory): python3 checks.py ../out/run/g4.pkl
import sys, pickle, itertools
D=pickle.load(open(sys.argv[1],'rb')); G4=D['G4']; K4=D['K4']; F=D['F']
U=[(1,0),(0,1),(-1,0),(0,-1)]
def gm(a,b): return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])
def ga(a,b): return (a[0]+b[0],a[1]+b[1])
def gc(a): return (a[0],-a[1])
def md(x,m): return (x[0]%m,x[1]%m)
def mat_mul(A,B,m=None):
    C=[]
    for i in range(3):
        for j in range(3):
            s=(0,0)
            for k in range(3): s=ga(s,gm(A[3*i+k],B[3*k+j]))
            C.append(md(s,m) if m else s)
    return tuple(C)
def canon(A,m):
    return min(tuple(md(gm(u,x),m) for x in A) for u in U)
def red(A,m): return canon(tuple(md(x,m) for x in A),m)
h=[1,1,-1]
def herm(x,y): # sum x_k conj(y_k) h_k
    s=(0,0)
    for k in range(3): t=gm(x[k],gc(y[k])); s=ga(s,(t[0]*h[k],t[1]*h[k]))
    return s
def refl(w,zeta): # I + (zeta-1) w w^* H / H(w,w), H(w,w)=+-1
    n=herm(w,w)[0]; assert n in (1,-1) and herm(w,w)[1]==0
    c=ga(zeta,(-1,0)); c=(c[0]*n,c[1]*n)
    return tuple(ga((1,0) if i==j else (0,0), gm(c,gm(w[i],(gc(w[j])[0]*h[j],gc(w[j])[1]*h[j])))) for i in range(3) for j in range(3))
def unitary(A): # A^* H A == H
    cols=[tuple(A[3*i+j] for i in range(3)) for j in range(3)]
    return all(herm(cols[a],cols[b])==((h[a],0) if a==b else (0,0)) for a in range(3) for b in range(3))
I=tuple((1,0) if i==j else (0,0) for i in range(3) for j in range(3))
# ---- C1: G2, centre, z
G2={red(g,2) for g in G4}
def m2(a,b): return canon(mat_mul(a,b,2),2)
cen=[g for g in G2 if all(m2(g,x)==m2(x,g) for x in G2)]
S111=refl(((1,0),(1,0),(1,0)),(0,1)); assert unitary(S111)
z=red(S111,2)
print("C1 |G2|=",len(G2)," |Z(G2)|=",len(cen)," z central & nontrivial:",z in cen and z!=red(I,2))
print("C1 K4 mod 2 lies in {1,z}:",{red(g,2) for g in K4}<= {red(I,2),z}, " |K4|=",len(K4))
# ---- C2: characteristic polynomials mod 4
def cp(A,m=4): # (tr, e2, det) mod m
    a=lambda i,j:A[3*i+j]
    tr=ga(ga(a(0,0),a(1,1)),a(2,2))
    e2=(0,0)
    for (i,j) in [(0,1),(0,2),(1,2)]:
        e2=ga(e2,ga(gm(a(i,i),a(j,j)),gm((-1,0),gm(a(i,j),a(j,i)))))
    det=(0,0)
    for p,sg in [((0,1,2),1),((1,2,0),1),((2,0,1),1),((0,2,1),-1),((2,1,0),-1),((1,0,2),-1)]:
        t=gm(gm(a(0,p[0]),a(1,p[1])),a(2,p[2])); det=ga(det,(sg*t[0],sg*t[1]))
    return (md(tr,m),md(e2,m),md(det,m))
targets=set()
targets.add(((1,0),(1,0),(1,0)))                 # R1: (x-1)(x^2+1)
for a in U:
    for b in [(0,1),(0,-1)]:                      # R2: (x-a)(x^2-b)
        targets.add((md(a,4),md(gm((-1,0),b),4),md(gm((-1,0),gm(a,b)),4)))
def flagged(A): return any(cp(tuple(gm(c,x) for x in A)) in targets for c in U)
R1ctl=((1,0),(0,0),(0,0),(0,0),(0,1),(0,0),(0,0),(0,0),(0,-1))   # diag(1,i,-i)
R2ctl=((0,0),(1,0),(0,0),(0,1),(0,0),(0,0),(0,0),(0,0),(1,0))     # [[0,1],[i,0]]+1
assert unitary(R1ctl) and unitary(R2ctl)
print("C2 controls flagged (expect True True):",flagged(R1ctl),flagged(R2ctl),
      " controls in K4 (expect False False):",red(R1ctl,4) in K4,red(R2ctl,4) in K4)
bad=[g for g in K4 if flagged(g)]
print("C2 elements of K4 with R1/R2 char. poly mod 4:",len(bad))
# ---- C2b: stabilisers of e1 in K4 with normalised det +-i
e=[(1,0),(0,0),(0,0)]
def det_of(A): return cp(A)[2]
cnt=0
for g in K4:
    col=[g[0],g[3],g[6]]
    if col[1]!=(0,0) or col[2]!=(0,0): continue
    lam=col[0]; li=gc(lam)  # unit inverse
    d=det_of(tuple(gm(li,x) for x in g))
    if d in [(0,1),(0,3)]: cnt+=1
print("C2b elements of K4 fixing the line of e1 mod 4 with normalised det = +-i:",cnt)
pickle.dump({'F':K4},open('gp.pkl','wb'))
pickle.dump({'G2':G2,'z':z},open('g2.pkl','wb'))
