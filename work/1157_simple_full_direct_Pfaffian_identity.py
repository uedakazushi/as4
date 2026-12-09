import sys,json,hashlib;sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_finite_three_model import build_model
D=build_model(True,'simple3_flag_full');R=D['ring'];v=D['variables'];weights=D['weights'];target=(v[0]-v[1]+v[6])*D['pfaffian'];wanted=(12,4);selected=[]
for j,p in enumerate(D['generators']):
 chars={tuple(sum(m[k]*weights[k][a]for k in range(15))for a in range(2))for m in p.monoms()};assert len(chars)==1
 if next(iter(chars))==wanted:selected.append((j,p))
monoms=sorted({m for j,p in selected for m in p.monoms()}|set(target.monoms()));M=DM([[p.get(m,R.domain.zero)for m in monoms]for j,p in selected],(len(selected),len(monoms)),s.QQ);T=DM([[target.get(m,R.domain.zero)for m in monoms]],(1,len(monoms)),s.QQ);_,rr=M.transpose().rref();B=M.extract(list(rr),list(range(len(monoms))));_,cc=B.rref();lam=T.extract([0],list(cc))*B.extract(list(range(len(rr))),list(cc)).inv();res=T-lam*B;print('ROWS',len(selected),'MONOMIALS',len(monoms),'RANK',len(rr),'MEMBERSHIP',res.is_zero_matrix,flush=True)
if res.is_zero_matrix:
 coeff=[];answer=R.zero
 for k,c in enumerate(lam.to_list()[0]):
  if c:
   j,p=selected[rr[k]];answer+=c*p;coeff.append({'generator':j,'coefficient':str(c),'polynomial_sha256':hashlib.sha256(str(p).encode()).hexdigest()})
 assert answer==target
 report={'status':'PASS','model':'simple3_flag_full','identity':'(v0-v1+v6)*Pf(C_SS)=constant QQ-linear combination of primitive 8-Pfaffians','terms':coeff,'selected_weight':wanted,'matrix_shape':M.shape,'rank':len(rr)};Path('work/1157_simple_full_direct_Pfaffian_identity_report.json').write_text(json.dumps(report,indent=2)+'\n');print('EXACT_PRIMITIVE_LINEAR_IDENTITY_PASS',len(coeff),flush=True)
