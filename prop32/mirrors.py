# Stabilisers of the two mirror types in Gamma_P (or Lambda), in bases where SU(w^perp) = SL2(Z)-type.
# Type B, w=(1,1,1): w^perp = Z[i]u1+Z[i]u2, u1=(1,0,1), u2=(0,i,i), Gram [[0,i],[-i,0]] -> SU = SL2(Z).
# Type A, w=(1,0,0): u1=e2+e3, u2=i(e2-e3) (Cayley); SU(<1,-1>;Z[i]) -> theta group.
# Usage: python3 mirrors.py <pickle with F = target subgroup mod 4>
import sys, importlib.util, os
here=os.path.dirname(os.path.abspath(__file__))
spec=importlib.util.spec_from_file_location('geod',os.path.join(here,'..','geod_fixed.py'))
sys.argv=['geod.py',sys.argv[1]]; geod=importlib.util.module_from_spec(spec); spec.loader.exec_module(geod)
G=geod.G
def col(*xs): return [G(*x) for x in xs]
cases={'B (1,1,1)':(col((1,0),(0,0),(1,0)),col((0,0),(0,1),(0,1)),col((1,0),(1,0),(1,0))),
       'A (1,0,0)':(col((0,0),(1,0),(1,0)),col((0,0),(0,1),(0,-1)),col((1,0),(0,0),(0,0)))}
for name,(u1,u2,w) in cases.items():
    P=[[u1[i],u2[i],w[i]] for i in range(3)]
    Pi=geod.inv3(P)
    res=geod.enumerate_cosets(P,Pi)
    reps,perm=res; n=len(reps)
    n,c,e2,e3,g=geod.invariants(perm,n)
    print(f"{name}: [PSL2(Z):G]={n} cusps={c} e2={e2} e3={e3} genus={g} e_orb={-n/6}",flush=True)
