# Independent reconstruction: G_4 = image of U(2,1;Z[i]) mod 4 (mod scalars), G_2, K_4, F.
import itertools, sys, pickle
from collections import Counter
H=(1,1,-1)
units=[(1,0),(0,1),(-1,0),(0,-1)]
def gmul(a,b): return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])
def gadd(a,b): return (a[0]+b[0],a[1]+b[1])
def conj(a): return (a[0],-a[1])
def herm(x,y): # sum H_k x_k conj(y_k)
    s=(0,0)
    for k in range(3):
        t=gmul(x[k],conj(y[k])); s=(s[0]+H[k]*t[0], s[1]+H[k]*t[1])
    return s
R=1
vals=[(a,b) for a in range(-R,R+1) for b in range(-R,R+1)]
vecs=list(itertools.product(vals,repeat=3))
pos=[v for v in vecs if herm(v,v)==(1,0)]
neg=[v for v in vecs if herm(v,v)==(-1,0)]
print("norm+1 vecs",len(pos),"norm-1 vecs",len(neg))
negset=set(neg)
def cross(x,y):
    return (gadd(gmul(x[1],y[2]),gmul((-1,0),gmul(x[2],y[1]))), gadd(gmul(x[2],y[0]),gmul((-1,0),gmul(x[0],y[2]))), gadd(gmul(x[0],y[1]),gmul((-1,0),gmul(x[1],y[0]))))
mats=[]
import random
random.seed(1)
for c1 in pos:
    for c2 in pos:
        if herm(c1,c2)!=(0,0): continue
        w=cross(c1,c2); w=tuple(conj(t) for t in w); w=(w[0],w[1],(-w[2][0],-w[2][1]))
        for u in units:
            c3=tuple(gmul(u,t) for t in w)
            if herm(c3,c3)==(-1,0) and herm(c1,c3)==(0,0) and herm(c2,c3)==(0,0):
                mats.append((c1,c2,c3)); break
print("integral unitary matrices found",len(mats),flush=True)
M=4
def red(m,mod): # m as columns -> tuple row-major entries mod
    return tuple(((m[j][i][0])%mod,(m[j][i][1])%mod) for i in range(3) for j in range(3))
def mmul(A,B,mod):
    C=[]
    for i in range(3):
        for j in range(3):
            s=(0,0)
            for k in range(3):
                t=gmul(A[3*i+k],B[3*k+j]); s=(s[0]+t[0],s[1]+t[1])
            C.append((s[0]%mod,s[1]%mod))
    return tuple(C)
def canon(A,mod):
    best=None
    for u in units:
        B=tuple(((gmul(u,x)[0])%mod,(gmul(u,x)[1])%mod) for x in A)
        if best is None or B<best: best=B
    return best
def closure(gens,mod):
    I=canon(tuple(((1 if i==j else 0),0) for i in range(3) for j in range(3)),mod)
    seen={I}; frontier=[I]
    gens=[canon(g,mod) for g in gens]
    gens=list(set(gens))
    while frontier:
        nf=[]
        for x in frontier:
            for g in gens:
                y=canon(mmul(x,g,mod),mod)
                if y not in seen: seen.add(y); nf.append(y)
        frontier=nf
    return seen
allg4=list({canon(red(m,4),4) for m in mats})
random.shuffle(allg4)
G4=closure(allg4[:40],4)
print("all",len(allg4),"distinct generators lie in closure:",all(g in G4 for g in allg4),flush=True)
print("|G_4| (mod scalars) =",len(G4))
gens2=[red(m,2) for m in mats]
# mod 2 scalars: units mod 2 are {1,i}; canon over all 4 units still fine
G2=closure(gens2,2)
print("|G_2| (mod scalars) =",len(G2))
def r2(A): return canon(tuple((x[0]%2,x[1]%2) for x in A),2)
def mul4(a,b): return canon(mmul(a,b,4),4)
def mul2(a,b): return canon(mmul(a,b,2),2)
G2l=list(G2)
Z2=[z for z in G2l if all(mul2(z,g)==mul2(g,z) for g in G2l)]
print("|Z(G_2)| =",len(Z2))
I2=canon(tuple(((1 if i==j else 0),0) for i in range(3) for j in range(3)),2)
def ord2(x):
    y=x; n=1
    while y!=I2:
        y=mul2(y,x); n+=1
    return n
print("order distribution of G_2:",sorted(Counter(ord2(x) for x in G2l).items()),flush=True)
K4=[x for x in G4 if r2(x) in set(Z2)]
print("|K_4| =",len(K4))
sq={mul4(x,x) for x in K4}
F=closure(list(sq),4) if sq else set()
print("|F| = |<x^2 : x in K_4>| =",len(F))
I4=canon(tuple(((1 if i==j else 0),0) for i in range(3) for j in range(3)),4)
print("F maps to identity mod 2:", all(r2(f)==r2(I4) for f in F))
# order distribution of G_4/F
Fs=set(F)
def coset_key(x): return min(mul4(x,f) for f in Fs)
cos={}
for x in G4:
    k=coset_key(x); cos.setdefault(k,x)
print("|G_4/F| =",len(cos))
def order_mod_F(x):
    y=x; n=1
    while y not in Fs:
        y=mul4(y,x); n+=1
    return n
dist=Counter(order_mod_F(x) for x in cos.values())
print("order distribution of G_4/F:",sorted(dist.items()))
# is K_4/F elementary abelian of order 64?
K4F={coset_key(x) for x in K4}
print("|K_4/F| =",len(K4F))
pickle.dump({'G4':G4,'F':Fs,'K4':set(K4)},open(sys.argv[1],'wb'))
