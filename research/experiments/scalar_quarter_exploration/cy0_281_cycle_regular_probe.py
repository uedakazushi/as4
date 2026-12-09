import sys,json,itertools,sympy as s,time
from pathlib import Path
sys.path.insert(0,'code')
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_x_full22 import exact_hilbert_from_coefficients
from verify_scalar_quarter_three_commutators_complete import pbw
j=json.load(open('work/281_cycle_middle_hilbert.json'));x=s.Symbol('x');a,b,c,d=Y;Z=s.Matrix.hstack(*map(tensor_quad,[a*c,a*d-x*a*b,b*c-a*b,b*d,c*d-a*b]),*K);field=s.QQ_I.frac_field(x);out=[]
for rec in j:
 ep=rec['epsilon'];B=s.Matrix(rec['B']);D=DomainMatrix.from_Matrix(B).convert_to(field);piv=D.rref()[1];R=Z*B[:,piv];print('epsilon',ep,'piv',piv,flush=True);works=[]
 for perm in itertools.permutations(range(4)):
  RR=R[[4*i+j for i in perm for j in perm],:]
  try:result=pbw(RR);works.append({'permutation':perm,'result':result})
  except (AssertionError,ValueError,ZeroDivisionError, s.matrices.exceptions.NonInvertibleMatrixError):pass
 print('PBW_orders',len(works),flush=True)
 rel=[[(i,j,field.from_sympy(R[4*i+j,k]))for i,j in itertools.product(range(4),repeat=2)if R[4*i+j,k]]for k in range(6)];start=time.monotonic();dims,cert=exact_hilbert_from_coefficients(rel,field,6);print('Hilbert',dims,'seconds',time.monotonic()-start,flush=True)
 out.append({'epsilon':ep,'basis_columns':piv,'R':R.tolist(),'PBW':works,'generic_hilbert':dims,'quotient_certificate':cert});Path('work/281_cycle_regular_probe.json').write_text(json.dumps(out,indent=2,default=str)+'\n')
