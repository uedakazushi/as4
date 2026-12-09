import sys,json,sympy as s
from pathlib import Path
from itertools import combinations,product
sys.path.insert(0,'code')
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_large_commutators import K,cyclic,WORDS,INDEX
pairs=list(combinations(range(4),2));seen=set();orbits=[]
def tau(w):return(w[-1],)+w[:-1]
for w in WORDS:
 if w in seen or any(w[j]==w[(j+1)%4]for j in range(4)):continue
 orb=[w]
 while tau(orb[-1])!=w:orb.append(tau(orb[-1]))
 seen.update(orb)
 if len(orb)==4:orbits.append(orb)
assert len(orbits)==18
z=s.symbols('p0:18');ww=s.zeros(256,1)
for val,orb in zip(z,orbits):
 for j,w in enumerate(orb):ww[INDEX[w]]=(-s.I)**j*val
assert cyclic(ww,s.I).applyfunc(s.expand)==s.zeros(256,1)
U=[Y[j]*Y[k]for j,k in pairs];Z=s.Matrix.hstack(*map(tensor_quad,U),*K);r=[4*j+k for j in range(4)for k in range(4)if j!=k];W=s.Matrix(16,16,list(ww));ZZ=Z[r,:];C=(ZZ.inv()*W[r,r]*ZZ.inv().T).applyfunc(s.expand);assert C+C.T==s.zeros(12)
def pf(ix):
 if not ix:return s.Integer(1)
 return s.expand(sum((-1)**(j+1)*C[ix[0],ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))))
p=pf(list(range(6)));adj=s.zeros(6)
for j,k in combinations(range(6),2):adj[j,k]=(-1)**(j+k)*pf([l for l in range(6)if l not in [j,k]]);adj[k,j]=-adj[j,k]
assert(C[:6,:6]*adj-p*s.eye(6)).applyfunc(s.expand)==s.zeros(6);B=C[:6,6:];E=(p*C[6:,6:]+B.T*adj*B).applyfunc(s.expand);print('PARAMETER_TYPES',[(j,''.join(map(str,orb[0])))for j,orb in enumerate(orbits)],flush=True);print('PFAFFIAN',s.factor(p),flush=True)
for j,k in combinations(range(6),2):
 ee=s.factor(E[j,k]);ratio=s.cancel(E[j,k]/p);print('SCHUR',pairs[j],pairs[k],'ratio_poly',not s.denom(ratio).free_symbols,'RATIO',str(ratio)[:900],flush=True)
Path('work/415_c0_four_points.json').write_text(json.dumps({'orbits':orbits,'C':[[str(v)for v in row]for row in C.tolist()],'pf':str(p),'E':{str((j,k)):str(E[j,k])for j,k in combinations(range(6),2)}},indent=2)+'\n')
