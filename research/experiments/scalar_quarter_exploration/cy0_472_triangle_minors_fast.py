import json,sympy as s
from sympy.polys.matrices import DomainMatrix
from itertools import combinations
from pathlib import Path
D=json.loads(Path('work/415_c0_four_points_real.json').read_text());z=s.symbols('z0:18');ns={str(v):v for v in z};C=s.Matrix([[s.sympify(v,locals=ns)for v in row]for row in D['C']]);su={v:0 for v in z};su.update({z[j]:z[j]for j in[4,5,8,10,11,14,1,7,17]});su.update({z[j]:1 for j in[0,12,16]});cc=C.subs(su);ib=[1,2,5,7,8,11];ic=[0,3,4,6,9,10];B=cc[ib,ic];factors={};counts={};dom=s.QQ.poly_ring(*[z[j]for j in[4,5,8,10,11,14,1,7,17]]);BB=DomainMatrix.from_Matrix(B).convert_to(dom)
for a in combinations(range(6),4):
 for b in combinations(range(6),4):
  d=dom.to_sympy(BB.extract(list(a),list(b)).det())
  if d==0:continue
  coeff,fs=s.factor_list(d);counts[tuple(sorted((s.total_degree(f),power)for f,power in fs))]=counts.get(tuple(sorted((s.total_degree(f),power)for f,power in fs)),0)+1
  # A minor with a single nonconstant factor forces that factor to vanish.
  if len(fs)==1:
   f,power=fs[0];factors[str(f)]={'rows':a,'columns':b,'coefficient':str(coeff),'power':power}
print('FACTORIZATION_TYPES',counts,flush=True);print('FORCED_FACTORS',len(factors),flush=True);Path('work/472_forced_factors.json').write_text(json.dumps(factors,indent=2)+'\n')
