import json,time,sympy as s
from pathlib import Path
from sympy.polys.rings import ring
from flint import nmod_mat
from sympy.polys.matrices import DomainMatrix as DM
r,t,A,C,b,h,p,c,k=s.symbols('r s A C b h p c k');K=s.QQ.frac_field(r,t);R,aa,cc,bb,hh=ring([A,C,b,h],K);S,*_=ring([A,C,b,h,p,c,k],K);loc={str(q):q for q in(r,t,A,C,b,h,p,c,k)};sol=json.loads(Path('work/1422_lambda3_D9_linear_axis_coordinates_report.json').read_text())['solutions'];images=[R.from_expr(s.sympify(sol.get(str(q),str(q)),locals=loc))for q in[A,C,b,h,p,c,k]];data=json.loads(Path('work/1370_lambda3_Dzero_new_linear_generic_469762049_data.json').read_text());start=time.monotonic()
def sub(q):
 out=R.zero
 for mon,co in S.from_expr(s.sympify(q,locals=loc)).terms():
  term=R(co)
  for im,e in zip(images,mon):
   if e:term*=im**e
  out+=term
 return out
Q=[sub(q)for q in data['constraints']];P=sub(data['Pnum']);even=Q[:12]+Q[14:];mons=sorted({m for q in even+[aa*cc]for m in q.monoms()});prime=1009
def scalar(co):
 expr=K.to_sympy(co);qq=s.Rational(expr.subs({r:2,t:4}));return int(qq.p)*pow(int(qq.q)%prime,-1,prime)%prime
def row(q):return [scalar(q.get(m,K.zero))for m in mons]
M=nmod_mat([row(q)for q in even],prime);E,rank=M.rref();piv=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];td=row(aa*cc);rem=nmod_mat([td],prime)-nmod_mat([[td[j]for j in piv]+[0]*(E.nrows()-rank)],prime)*E;member=not any(rem[0,j]for j in range(rem.ncols()));print('NEW_MODULE_QUAD_AC_SAMPLE_MEMBER',member,'RANK',rank,'MONS',len(mons),'SECONDS',time.monotonic()-start,flush=True);report={'scope':'ExactnecessaryQQ(r,s)equationsfromnewD9linearmodule;lowr1/sminus1boundariesopen','constraints':list(map(str,Q)),'Pnum':str(P),'images':list(map(str,images)),'AC_sample_member':member,'sample_rank':rank}
if member:
 rows=[[q.get(m,K.zero)for m in mons]for q in even]+[[(aa*cc).get(m,K.zero)for m in mons]];print('EXACT_QUAD_ROWSPACE_START',flush=True);EE,ppiv=DM.from_list(rows,K).rref(method='FF');print('EXACT_QUAD_RANK',len(ppiv),flush=True);report['exact_augmented_rank']=len(ppiv);report['exact_rref']=[[str(q)for q in row]for row in EE.to_list()]
Path('work/1424_lambda3_new_module_relative_quadrics_report.json').write_text(json.dumps(report,indent=2)+'\n')
