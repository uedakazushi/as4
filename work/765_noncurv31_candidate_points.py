import json,sympy as s,sys
from pathlib import Path
from itertools import product
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from scalar_quarter_nonreduced_211_model import build_model
D=build_model(False,'noncurvilinear31');cases={'F0Q1_A1':{2:1,5:2,8:-2,9:-2,10:1,12:1,16:1}}
for sign in(1,-1):
 for cc in(0,1):cases[f'F0Q2_eps{sign}_C{cc}']={4:1,5:-sign*s.I/2,7:1,10:-(1+sign*s.I)/2,12:1,16:sign*s.I/2,17:cc}
for name,values in cases.items():
 C=D['matrix'].subs({var:s.sympify(values.get(j,0))for j,var in enumerate(D['symbols'])});assert C[:6,:6].det()!=0 and(C[6:,6:]-C[6:,:6]*C[:6,:6].inv()*C[:6,6:]).applyfunc(s.simplify)==s.zeros(6),name
 R=(D['frame']*C[:,:6]*C[:6,:6].inv()).applyfunc(s.simplify).applyfunc(s.expand);Path(f'work/765_{name}_relations.json').write_text(json.dumps({'relations':[[str(R[i,j])for i in range(16)]for j in range(6)]},indent=2)+'\n');K=s.QQ_I;rows=[]
 for side in(0,1):
  for j in range(6):
   for a in range(4):
    row=[K.zero]*64
    for b,c in product(range(4),repeat=2):
     if R[4*b+c,j]:w=(a,b,c)if side==0 else(b,c,a);row[16*w[0]+4*w[1]+w[2]]=K.from_sympy(R[4*b+c,j])
    rows.append(row)
 rank=DomainMatrix(rows,(48,64),K).rank();print(name,'A3_DIM',64-rank,flush=True)
