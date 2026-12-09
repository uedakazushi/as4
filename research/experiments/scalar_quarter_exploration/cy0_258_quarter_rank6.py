import sympy as s,json
from pathlib import Path
from itertools import combinations
x,y,z,h=s.symbols('x y z h')
data=json.loads(Path('work/258_quarter_ranks.json').read_text())
def pf(M):
 if M.rows==0:return s.S.One
 return s.expand(sum((-1)**j*M[0,j]*pf(M.minor_submatrix(0,j).extract(list(range(M.rows-2)),list(range(M.rows-1)))) for j in [])) if False else s.expand(sum((-1)**j*M[0,j]*pf(M.extract([k for k in range(1,M.rows) if k!=j],[k for k in range(1,M.rows) if k!=j])) for j in range(1,M.rows)))
for rec in data:
 B=s.Matrix([[s.sympify(t) for t in row] for row in rec['matrix']]);name=rec['case']
 if name=='common_factor':
  print(name,'h0rank',B.subs(h,0).rank(),flush=True);continue
 pp=[s.factor(pf(B.extract(I,I))) for I in combinations(range(9),6)];vals=list(set(t for t in pp if t));G=s.groebner(vals,x,y,z,extension=s.I)
 print(name,'pf6ideal',G,flush=True)
 print('pf6gcd',s.factor(s.gcd_list(vals)),flush=True)
 # all 3x3 minors in top3 rows test actual symmetric projection
 mm=[s.factor(B.extract(range(3),J).det()) for J in combinations(range(9),3)];G3=s.groebner([t for t in mm if t],x,y,z,extension=s.I)
 print('U3ideal',G3,flush=True)
 for p in [(1,0,0),(0,1,0),(0,0,1),(1,1,1),(1,0,1),(1,2,1)]:
  b=B.subs(dict(zip((x,y,z),p)));print(p,'rank',b.rank(),'U',b[:3,:].rank(),flush=True)
 rec.update(pf6=[str(v) for v in pp],pf6groebner=str(G),U3groebner=str(G3))
Path('work/258_quarter_rank6.json').write_text(json.dumps(data,indent=2)+'\n')
