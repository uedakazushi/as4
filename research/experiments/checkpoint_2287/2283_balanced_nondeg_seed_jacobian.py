import sys,json,itertools,runpy,time
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_fixed_projection_kernel import PAIRS
ns=runpy.run_path('work/2243_balanced_nondeg_qzero_candidate.py');globals().update(ns)
x,y,t=s.symbols('x y t',real=True);parameters=[x,y,t];zero={p:0 for p in parameters};record=json.load(open('work/2282_balanced_nondeg_three_parameter_kernel.json'));NK=s.Matrix([[s.sympify(co,locals={str(p):p for p in parameters})for co in row]for row in record['kernel']]);N0=NK.subs(zero);assert N0==N
vK=DM.from_Matrix(v).convert_to(K);C0=CC;AK=C0.extract(range(6),range(6));BK=C0.extract(range(6),range(6,12));U=(-AK.inv()*BK).vstack(DM.eye(6,K));assert(C0*U).is_zero_matrix

def alternating(column):
 out=[[K.zero]*12 for j in range(12)]
 for co,(i,j)in zip(column,PAIRS):out[i][j]=co;out[j][i]=-co
 return DM(out,(12,12),K)
N0K=DM.from_Matrix(N0).convert_to(K).to_list();columns=[];labels=[]
for j in range(11):columns.append([row[j]for row in N0K]);labels.append('v'+str(j))
for p in parameters:
 derivative=DM.from_Matrix(NK.diff(p).subs(zero)).convert_to(K)*vK;columns.append([row[0]for row in derivative.to_list()]);labels.append(str(p))
forms=[]
for column in columns:
 schur=U.transpose()*alternating(column)*U;assert schur.add(schur.transpose()).is_zero_matrix;raw=schur.to_list();forms.append([raw[i][j]for i,j in itertools.combinations(range(6),2)])
J=DM([list(row)for row in zip(*forms)],(15,14),K);print('JACOBIAN_BUILT',J.shape,flush=True);relative=J.extract(range(15),range(11));relative_rank=relative.rank();total_rank=J.rank();null=J.nullspace();print('RELATIVE_EXACT_RANK',relative_rank,'TOTAL_EXACT_RANK',total_rank,'TANGENT_DIM',null.shape[0],flush=True)
parameter_rows=null.extract(range(null.shape[0]),range(11,14));norm,piv=parameter_rows.rref();directions=norm.extract(range(len(piv)),range(3));print('EXACT_PARAMETER_TANGENT_DIRECTIONS',[[str(K.to_sympy(co))for co in row]for row in directions.to_list()],flush=True)
# The cokernel equations annihilating all top-coordinate tangent directions.
left=relative.transpose().nullspace();obstructions=left*J.extract(range(15),range(11,14));EE,pp=obstructions.rref();OO=EE.extract(range(len(pp)),range(3));print('EXACT_FIRST_ORDER_PARAMETER_OBSTRUCTIONS',[[str(K.to_sympy(co))for co in row]for row in OO.to_list()],flush=True)
report={'status':'PASS','scope':'EXACT FIRST-ORDER ONLY atfixedASseed (allqparameters0,omega1,k=i sqrt5,fpositiveroot). No dominance/unobstructedness/globalfamilyclaim.','labels':labels,'relative_rank':relative_rank,'full_rank':total_rank,'tangent_dimension':null.shape[0],'parameter_tangent_directions':[[str(K.to_sympy(co))for co in row]for row in directions.to_list()],'parameter_linear_obstructions':[[str(K.to_sympy(co))for co in row]for row in OO.to_list()],'full_tangent_basis':[[str(K.to_sympy(co))for co in row]for row in null.to_list()],'Jacobian':[[str(K.to_sympy(co))for co in row]for row in J.to_list()]};Path('work/2283_balanced_nondeg_seed_jacobian.json').write_text(json.dumps(report,indent=2)+'\n')
