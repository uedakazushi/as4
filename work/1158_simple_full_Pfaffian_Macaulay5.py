import sys,json,time;sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_finite_three_model import build_model
D=build_model(True,'simple3_flag_full');R=D['ring'];v=D['variables'];weights=D['weights'];target=(v[0]-v[1]+v[6])**2*D['pfaffian'];wanted=(16,4);selected=[]
for j,p in enumerate(D['generators']):
 m=p.monoms()[0];weight=tuple(sum(m[k]*weights[k][a]for k in range(15))for a in range(2))
 for k,w in enumerate(weights):
  if tuple(a+b for a,b in zip(weight,w))==wanted:selected.append((j,k,p*v[k]))
monoms=sorted({m for j,k,p in selected for m in p.monoms()}|set(target.monoms()));M=DM([[p.get(m,R.domain.zero)for m in monoms]for j,k,p in selected],(len(selected),len(monoms)),s.QQ);T=DM([[target.get(m,R.domain.zero)for m in monoms]],(1,len(monoms)),s.QQ);print('MACAULAY5_SHAPE',M.shape,flush=True);E,piv=M.rref();rank=len(piv);B=E.extract(list(range(rank)),list(range(len(monoms))));lam=T.extract([0],list(piv));res=T-lam*B;print('RANK',rank,'MEMBERSHIP',res.is_zero_matrix,flush=True);Path('work/1158_simple_full_Pfaffian_Macaulay5_report.json').write_text(json.dumps({'shape':M.shape,'rank':rank,'target':'(v0-v1+v6)^2*P','membership':res.is_zero_matrix},indent=2)+'\n')
if res.is_zero_matrix:
 _,rr=M.transpose().rref();Orig=M.extract(list(rr),list(range(len(monoms))));lam=T.extract([0],list(piv))*Orig.extract(list(range(rank)),list(piv)).inv();assert(T-lam*Orig).is_zero_matrix;coeff=[];answer=R.zero
 for idx,co in enumerate(lam.to_list()[0]):
  if co:
   j,k,p=selected[rr[idx]];answer+=co*p;coeff.append({'generator':j,'multiplier':k,'coefficient':str(co)})
 assert answer==target;Path('work/1158_simple_full_Pfaffian_Macaulay5_identity.json').write_text(json.dumps({'status':'PASS','target':'(v0-v1+v6)^2*P','terms':coeff},indent=2)+'\n');print('EXACT_PRIMITIVE_DEGREE5_IDENTITY_PASS',len(coeff),flush=True)
