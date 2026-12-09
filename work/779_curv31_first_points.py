import sys,json,sympy as s
from pathlib import Path
from itertools import product
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from scalar_quarter_nonreduced_211_model import build_model
D=build_model(False,'curvilinear31');K=s.QQ.algebraic_field(s.I,s.sqrt(3))
for sign in(1,-1):
 values={0:1,4:-1,5:-1+sign*s.sqrt(3)/2,8:-1,11:1};C=D['matrix'].subs({v:values.get(j,0)for j,v in enumerate(D['symbols'])});delta=(C[6:,6:]-C[6:,:6]*C[:6,:6].inv()*C[:6,6:]).applyfunc(s.simplify);assert C[:6,:6].det()!=0 and delta==s.zeros(6);R=(D['frame']*C[:,:6]*C[:6,:6].inv()).applyfunc(s.simplify).applyfunc(s.expand);Path(f'work/779_curv31_eps{sign}_relations.json').write_text(json.dumps({'relations':[[str(R[i,j])for i in range(16)]for j in range(6)]},indent=2)+'\n');rows=[]
 for side in(0,1):
  for j in range(6):
   for a in range(4):
    row=[K.zero]*64
    for b,c in product(range(4),repeat=2):
     co=R[4*b+c,j]
     if co:w=(a,b,c)if side==0 else(b,c,a);row[16*w[0]+4*w[1]+w[2]]=K.from_sympy(co)
    rows.append(row)
 print('SIGN',sign,'A3_DIM',64-DomainMatrix(rows,(48,64),K).rank(),flush=True)
