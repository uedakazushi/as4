from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
s=Path('work/3636_firstI_x_axis_exact_CAS.py').read_text();s=s[:s.index('for boundary,budget')];exec(compile(s,'original_axis_QQ_descent','exec'));st=time.monotonic();alpha=[0,1,1,2,0,2,2,0,1,1,2,0];nc=fmpq_mpoly_ctx.get(tuple('u'+str(j)for j in range(12))+('q',));ug=nc.gens();qg=ug[-1];uz=nc.constant(0)
def descend(poly):
 groups={}
 for m,c in poly.to_dict().items():
  e=int(m[12])+sum(alpha[j]*int(m[j])for j in range(12));res=e%3;key=tuple(int(m[j])for j in range(12))+(e//3,);groups.setdefault(res,{})[key]=c
 assert len(groups)<=1,('mixed_mu3_weights',list(groups))
 return nc.from_dict(next(iter(groups.values()),{})),next(iter(groups),0)
F=[descend(q)[0]for q in qs+phis];Pq,pc=descend(P);Ldata=[descend(sum((fmpq_mpoly(c,param).compose(x,z,z)*v[k]for k,c in enumerate(row)),z))[0]for row in D['linear_rows']];assert all(q for q in Ldata)
report={'status':'EXACT_MU3_WEIGHT_DESCENT_NOT_CANDIDATE_EXHAUSTION','coordinate_weights_alpha':alpha,'original_equations':len(F),'P_character':pc,'three_linear_equations':list(map(str,Ldata)),'max_q_degree':max(max((int(m[-1])for m in q.to_dict()),default=0)for q in F),'seconds':time.monotonic()-st};Path('work/3854_axis_mu3_descent.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
# Now impose PROVEN threeL only as a conditional calculation; boundary coverage is a separate obligation.
un=ug[:12];one=nc.constant(1);nv=[4*qg*un[5]-6*un[7],un[1],-8*qg*un[5]+8*un[7]+6*un[9],un[3],un[4],un[5],un[6],un[7],un[8],un[9],(4*qg+3)*un[5]-4*un[7]-2*un[9],one];pol=[p.compose(*nv,qg)for p in F];PP=Pq.compose(*nv,qg)
for typ,qq in [('generic','(0,q)'),('critical','0')]:
 src=pol if typ=='generic'else[p.subs({'q':nc.constant('-27/4')})for p in pol]
 # Critical constant generation is handled by compose to avoid version-specific subs.
 if typ=='critical':src=[p.compose(*un,nc.constant(fmpq('-27/4')))for p in pol]
 ''';p=Path('work/3854_descend_axis_to_q.py');s=p.read_text();s=s.replace("'129'", "'129'");p.write_text(s)
