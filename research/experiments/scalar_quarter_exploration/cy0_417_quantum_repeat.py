import sys,json,sympy as s
from pathlib import Path
from itertools import combinations,permutations,product
sys.path.insert(0,'code')
from verify_scalar_quantum import parameters
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_large_commutators import K
D=json.loads(Path('work/415_c0_four_points_real.json').read_text());z=s.symbols('z0:18');ns={str(v):v for v in z};a,b,c=s.symbols('a b c',nonzero=True);q=parameters(a,b,c,-s.I)
words=list(product(range(4),repeat=4));wi={w:j for j,w in enumerate(words)};w=s.zeros(256,1)
for sig in permutations(range(4)):
 w[wi[sig]]=s.prod(-q[sig[j],sig[i]]for i in range(4)for j in range(i+1,4)if sig[i]>sig[j])
pairs=list(combinations(range(4),2));Z=s.Matrix.hstack(*[tensor_quad(Y[j]*Y[k])for j,k in pairs],*[s.I*v for v in K]);rows=list(Z.T.rref()[1]);L=s.zeros(12,16);Zi=Z[rows,:].inv();
for jj,rr in enumerate(rows):L[:,rr]=Zi[:,jj]
C=(L*s.Matrix(16,16,list(w))*L.T).applyfunc(s.factor);ij=list(combinations(range(12),2));v=[s.factor(C[j,k])for j,k in ij];sub={z[j]:v[ff]for j,ff in enumerate(D['free'])};print('Z',sub,flush=True)
assert(s.Matrix([[s.sympify(vv,locals=ns).subs(sub)for vv in row]for row in D['C']])-C).applyfunc(s.simplify)==s.zeros(12)
sub[z[0]]=s.Symbol('t',nonzero=True)
for jk,ee in D['E'].items():
 e=s.factor(s.sympify(ee,locals=ns).subs(sub));
 if e:print('E',jk,e,flush=True)
Path('work/417_quantum_coords.json').write_text(json.dumps({str(zz):str(vv)for zz,vv in sub.items()},indent=2)+'\n')
