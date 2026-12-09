import sys,json,itertools,time
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_x_full22 import exact_hilbert_from_coefficients
from verify_scalar_quarter_three_commutators_complete import pf,pbw
a,b,c,d=Y;qs=[a*c,a*d,b*c-a*b,b*d,c*d-a*b];Z=s.Matrix.hstack(*map(tensor_quad,qs),*K);out=[]
for rec in json.load(open('work/279_path_reduced.json')):
 if rec['case']not in['C3p','C3m']:continue
 B=s.Matrix(rec['B']);v=sorted(B.free_symbols,key=str);domain=s.QQ_I.frac_field(*v);dm=DomainMatrix.from_Matrix(B).convert_to(domain);piv=dm.rref()[1];R=Z*B[:,piv];print(rec['case'],'columns',piv,flush=True)
 constant=[]
 for ix in itertools.combinations(range(11),6):
  p=s.factor(pf(B.extract(ix,ix)))
  if p and not p.free_symbols:constant.append((ix,str(p)));break
 print('unitPf',constant,flush=True)
 rel=[[(i,j,domain.from_sympy(R[4*i+j,k]))for i,j in itertools.product(range(4),repeat=2)if R[4*i+j,k]]for k in range(6)]
 dims,cert=exact_hilbert_from_coefficients(rel,domain,4);print('genericHilbert',dims,flush=True)
 print('relations',R.T,flush=True)
 out.append({'case':rec['case'],'piv':piv,'R':R.tolist(),'unitPf6':constant,'generic_hilbert':dims,'quotient_certificate':cert})
 Path('work/279_path_hilbert.json').write_text(json.dumps(out,indent=2,default=str)+'\n')
