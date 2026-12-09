import sys,sympy as s,json,time
from pathlib import Path
from itertools import product
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from scalar_quarter_nonreduced_211_model import build_model
D=build_model(False,'curvilinear22');a,b,t=s.symbols('A B T');values={0:a,1:1,4:b,6:-t*t/2,9:b*t*t/2-a*t,15:t};C=D['matrix'].subs({v:values.get(j,0)for j,v in enumerate(D['symbols'])});assert(C[6:,6:]-C[6:,:6]*C[:6,:6].inv()*C[:6,6:]).applyfunc(s.cancel)==s.zeros(6);R=(D['frame']*C[:,:6]*C[:6,:6].inv()).applyfunc(s.cancel);field=s.QQ_I.frac_field(a,b,t);rows=[]
for side in(0,1):
 for j in range(6):
  for x in range(4):
   row=[field.zero]*64
   for y,z in product(range(4),repeat=2):
    co=R[4*y+z,j]
    if co:
     w=(x,y,z)if side==0 else(y,z,x);row[16*w[0]+4*w[1]+w[2]]=field.from_sympy(co)
   rows.append(row)
M=DomainMatrix(rows,(48,64),field);B,piv=M.rref();rank=len(piv);BB=B.extract(list(range(rank)),list(range(64)));AA=M.extract(list(range(48)),list(piv));assert(M-AA*BB).is_zero_matrix;print('CURV22_GENERIC_CUBIC_RANK',rank,'UNIFORM_DIM_LOWER_BOUND',64-rank,flush=True);Path('work/753_curv22_uniform_report.json').write_text(json.dumps({'rank':rank,'dimension_lower_bound':64-rank,'factorization_identity':True,'domain':'T*(A-B*T)!=0','coordinate_values':{str(j):str(c)for j,c in values.items()}},indent=2)+'\n')
