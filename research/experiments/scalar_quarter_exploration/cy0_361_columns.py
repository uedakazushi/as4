import sympy as s,json,sys
from pathlib import Path
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
a,b,c,d=Y
for name in ['C000','C001','L000','L001','Kz']:
 r=json.loads(Path('work/361_D1_sq_'+name+'_full.json').read_text());Z=s.Matrix.hstack(*[tensor_quad(s.sympify(q))for q in r['U']],*K);C=s.Matrix(r['C']);F=(Z*s.diag(*([1]*5+[s.I]*6))*C).applyfunc(s.expand);zz=s.symbols('z:'+str(len(r['N'])));print('MODEL',name,'H',[s.factor(s.sympify(h))for h in r['H']],flush=True)
 for j in range(11):
  terms=[(i,s.factor(F[i,j]))for i in range(16)if F[i,j]!=0]
  if len(terms)<=2:print('COL',j,terms,flush=True)
 # Solve the constant column combinations producing a² independently of all tensor and plane parameters.
 vars=sorted(set().union(*(e.free_symbols for e in F)),key=str);mat=F.copy();target=tensor_quad(a*a);constraints=[]
 for row in range(16):
  if row==0:continue
  pols=[s.Poly(F[row,j],*vars)for j in range(11)];mons=set().union(*(set(p.monoms())for p in pols))
  for mon in mons:constraints.append([p.coeff_monomial(mon)for p in pols])
 ns=s.Matrix(constraints).nullspace()
 for v in ns:
  coeff=s.factor((F*v)[0]);
  if coeff!=0:print('SQUARE_A',list(v),coeff,flush=True)
