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
S111=refl(((1,0),(1,0),(1,0)),(0,1))
