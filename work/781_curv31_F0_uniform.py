import sys,json,time,resource
from pathlib import Path
from itertools import product
import sympy as s
from sympy.polys.matrices import DomainMatrix
resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));sys.path.insert(0,'code')
from scalar_quarter_nonreduced_211_model import build_model
start=time.monotonic();D=build_model(False,'curvilinear31');A,B=s.symbols('A B');alpha=-1+s.sqrt(3)/2;values={0:1,4:-1,5:alpha,8:-1,10:A,11:1,13:B};C=D['matrix'].subs({v:values.get(j,0)for j,v in enumerate(D['symbols'])});assert(C[6:,6:]-C[6:,:6]*C[:6,:6].inv()*C[:6,6:]).applyfunc(s.simplify)==s.zeros(6);R=(D['frame']*C[:,:6]*C[:6,:6].inv()).applyfunc(s.simplify).applyfunc(s.expand);ground=s.QQ.algebraic_field(s.I,s.sqrt(3));K=ground.frac_field(A,B);rows=[]
for side in(0,1):
 for j in range(6):
  for a in range(4):
   row=[K.zero]*64
   for b,c in product(range(4),repeat=2):
    co=R[4*b+c,j]
    if co:w=(a,b,c)if side==0 else(b,c,a);row[16*w[0]+4*w[1]+w[2]]=K.from_sympy(co)
   rows.append(row)
DM=DomainMatrix(rows,(48,64),K);print('MATRIX_READY',time.monotonic()-start,flush=True);E,piv=DM.rref();rank=len(piv);print('FUNCTION_FIELD_RANK',rank,'DIM',64-rank,'SECONDS',time.monotonic()-start,flush=True);BB=E.extract(list(range(rank)),list(range(64)));AA=DM.extract(list(range(48)),list(piv));assert(DM-AA*BB).is_zero_matrix;Path('work/781_curv31_F0_uniform_report.json').write_text(json.dumps({'rank':rank,'uniform_dimension_lower_bound':64-rank,'exact_factorization':True,'parameters':['A','B'],'ground_field':'QQ(i,sqrt3)','other_root':'Conjugation sqrt3->-sqrt3 fixesi andallparameter symbols.'},indent=2)+'\n');print('CURV31_F0_UNIFORM_FACTOR_PASS',flush=True)
