from pathlib import Path
import json,sympy as S,time
from sympy.polys.matrices import DomainMatrix as DM
st=time.monotonic();D=json.loads(Path('work/3797_axis_parity_quadrics.json').read_text());x=S.Symbol('x');V=S.symbols('v0:12');oid=[0,2,5,7,9,10];eid=[j for j in range(12)if j not in oid];odd=[V[j]for j in oid];even=[V[j]for j in eid];qs=[S.sympify(r['factor'])for r in D['basis']if r['odd_degrees']==[1]];M=[[S.cancel(q.coeff(v))for v in odd]for q in qs]
# Coefficients require expansion before collection.
M=[[S.cancel(S.expand(q).coeff(v))for v in odd]for q in qs];K=S.QQ.frac_field(x,*even);A=DM([[K.from_sympy(v)for v in row]for row in M],(6,6),K);E,piv=A.rref();ker=A.nullspace();L=S.Matrix([[1,0,-4*x,6,0,0],[x,S.Rational(2,3),4*x*x/3,2*x/3,-4,0],[-x*x,0,-3,-2*x*x,2*x,1]])
print('AXIS_BILINEAR_GENERIC_RANK',len(piv),'kernel',ker.shape,flush=True)
LX=DM([[K.from_sympy(v)for v in row]for row in L.tolist()],(3,6),K);lk=LX*ker.transpose();print('AXIS_ALL3L_KILL_GENERIC_KERNEL',lk.is_zero_matrix,flush=True)
report={'status':'BILINEAR_OPERATOR_STRUCTURE_ONLY_NOT_AS_NECESSITY','generic_rank':len(piv),'kernel_dimension':ker.shape[0],'all3L_kill_generic_kernel':bool(lk.is_zero_matrix),'matrix':[[str(v)for v in row]for row in M],'kernel':[[str(K.to_sympy(c))for c in row]for row in ker.to_list()],'seconds':time.monotonic()-st};Path('work/3798_axis_bilinear_operator.json').write_text(json.dumps(report,indent=2)+'\n')
