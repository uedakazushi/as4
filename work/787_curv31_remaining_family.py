import sys,json,sympy as s
from pathlib import Path
from itertools import product
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from scalar_quarter_nonreduced_211_model import build_model
D=build_model(False,'curvilinear31');u,beta=s.symbols('u beta');x=-2*u*(u+1);vv=-4*u/(2*u+1);values={4:-2*u,5:u,8:vv,9:s.factor(vv-4*u-2*x),10:x,11:1,13:beta,16:-1};C=D['matrix'].subs({v:values.get(j,0)for j,v in enumerate(D['symbols'])});assert C[:6,:6].det()!=0 and(C[6:,6:]-C[6:,:6]*C[:6,:6].inv()*C[:6,6:]).applyfunc(s.cancel)==s.zeros(6);R=(D['frame']*C[:,:6]*C[:6,:6].inv()).applyfunc(s.cancel);Path('work/787_remaining_relations.json').write_text(json.dumps({'relations':[[str(R[i,j])for i in range(16)]for j in range(6)],'coordinates':{str(j):str(co)for j,co in values.items()}},indent=2)+'\n');print('GENERIC_SCHUR_PASS',flush=True)
for name,uu,bb in [('U1',1,0),('Uhalf0',s.Rational(1,2),0),('Uhalf1',s.Rational(1,2),1),('Uminus1',-1,0)]:
 RR=R.subs({u:uu,beta:bb}).applyfunc(s.cancel).applyfunc(s.expand);Path(f'work/787_{name}_relations.json').write_text(json.dumps({'relations':[[str(RR[i,j])for i in range(16)]for j in range(6)]},indent=2)+'\n');K=s.QQ_I;rows=[]
 for side in(0,1):
  for j in range(6):
   for a in range(4):
    row=[K.zero]*64
    for b,c in product(range(4),repeat=2):
     if RR[4*b+c,j]:w=(a,b,c)if side==0 else(b,c,a);row[16*w[0]+4*w[1]+w[2]]=K.from_sympy(RR[4*b+c,j])
    rows.append(row)
 print(name,'A3_DIM',64-DomainMatrix(rows,(48,64),K).rank(),flush=True)
