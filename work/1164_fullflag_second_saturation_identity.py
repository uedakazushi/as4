import sys,json;sys.path.insert(0,'code')
from pathlib import Path
from itertools import combinations_with_replacement
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from sympy.polys.modulargcd import _integer_rational_reconstruction
from scalar_quarter_finite_three_model import build_model
D=build_model(True,'simple3_flag_full');R=D['ring'];v=D['variables'];weights=[w[1]for w in D['weights']];Q=[]
for filename in('work/1161_quadratic_off_report.json','work/1163_quadratic_d3_report.json'):
 data=json.loads(Path(filename).read_text());labels=[R.from_expr(s.sympify(q,locals={str(x):x for x in D['symbols']}))for q in data['labels']]
 for vec in data['vectors']:
  co=[_integer_rational_reconstruction(int(c),1009,s.ZZ)for c in vec];assert all(c is not None for c in co);Q.append(sum((R.domain.from_sympy(s.QQ.to_sympy(c))*p for c,p in zip(co,labels)),R.zero))
print('CANDIDATE_QUADRATICS',list(map(str,Q)),flush=True);selected=[]
for j,p in enumerate(D['generators']):
 if sum(e*a for e,a in zip(p.monoms()[0],weights))==4:selected.append(({'kind':'Pfaffian','index':j},p))
for j,p in enumerate(Q):
 w=sum(e*a for e,a in zip(p.monoms()[0],weights))
 for a,b in combinations_with_replacement(range(15),2):
  if w+weights[a]+weights[b]==4:selected.append(({'kind':'quadratic','index':j,'multiplier':[a,b]},p*v[a]*v[b]))
target=(v[0]-v[1]+v[6])*D['pfaffian'];mons=sorted({m for rec,p in selected for m in p.monoms()}|set(target.monoms()));M=DM([[p.get(m,R.domain.zero)for m in mons]for rec,p in selected],(len(selected),len(mons)),s.QQ);T=DM([[target.get(m,R.domain.zero)for m in mons]],(1,len(mons)),s.QQ);E,piv=M.rref();rank=len(piv);B=E.extract(range(rank),range(len(mons)));res=T-T.extract([0],piv)*B;print('SECOND_STAGE',M.shape,'RANK',rank,'TARGET_MEMBERSHIP',res.is_zero_matrix,flush=True);report={'quadratic_candidates':list(map(str,Q)),'membership':res.is_zero_matrix,'shape':M.shape,'rank':rank,'first_stage_status':'Finite-field candidates only;P*Q primitive membership still needs exact QQ certificates.'}
if res.is_zero_matrix:
 _,rr=M.transpose().rref();B=M.extract(rr,range(len(mons)));lam=T.extract([0],piv)*B.extract(range(rank),piv).inv();assert(T-lam*B).is_zero_matrix;answer=R.zero;terms=[]
 for k,c in enumerate(lam.to_list()[0]):
  if c:
   rec,p=selected[rr[k]];answer+=c*p;terms.append(rec|{'coefficient':str(c)})
 assert answer==target;report['terms']=terms;print('CONDITIONAL_SECOND_STAGE_QQ_IDENTITY_PASS',len(terms),flush=True)
Path('work/1164_fullflag_second_saturation_identity_report.json').write_text(json.dumps(report,indent=2)+'\n')
