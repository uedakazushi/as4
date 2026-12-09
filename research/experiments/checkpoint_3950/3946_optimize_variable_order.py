from pathlib import Path
import json,gzip,random,itertools,time,re
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();D=json.loads(gzip.decompress(Path('work/3930_conditional_global_data.json.gz').read_bytes()));S=json.loads(Path('work/3944_compact_global_cost.json').read_text())['selected_Pf_indices'];ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));g=ctx.gens();v=g[:12];x,y,t=g[12:];nv=[ctx.constant(1)if j==11 else q for j,q in enumerate(v)];Q=[(fmpq_mpoly(D['source'][45*j],ctx)//v[0]**2).compose(*nv,x,y,t)for j in range(15)];Pf=[fmpq_mpoly(D['source'][675+j],ctx).compose(*nv,x,y,t)for j in S];P=fmpq_mpoly(D['P'],ctx).compose(*nv,x,y,t);variables=[0,1,3,4,5,6,8,9];rows=[]
for q in Q+Pf+[P]:
 dd={}
 for m,c in q.to_dict().items():
  key=tuple(int(m[j])for j in variables);d=sum(int(e)for e in m[12:]);old=dd.get(key,(0,0));dd[key]=(max(old[0],d),old[1]+1)
 degree=max(map(sum,dd));rows.append([(key,co)for key,co in dd.items()if sum(key)==degree])
def score(order):
 ix=[variables.index(i)for i in reversed(order)];degrees=[];terms=[]
 for row in rows:
  key,co=min(row,key=lambda r:tuple(r[0][j]for j in ix));degrees.append(co[0]);terms.append(co[1])
 return(sum(d!=0 for d in degrees),sum(degrees),sum(terms))
rng=random.Random(3946);orders=[(0,5,9,1,3,4,6,8),(1,3,6,8,4,5,9,0),(5,9,1,3,4,6,8,0)]
for _ in range(256):
 a=variables[:];rng.shuffle(a);orders.append(tuple(a))
for _ in range(128):
 a=variables[1:];rng.shuffle(a);orders.append(tuple(a+[0]))
ranked=sorted((score(o),o)for o in set(orders));best,order=ranked[0];report={'scope':'Monomial order heuristic only; no theorem','original_order':orders[0],'original_leading_coefficient_cost':score(orders[0]),'best_order':order,'best_leading_coefficient_cost':best,'tested_orders':len(set(orders)),'seconds':time.monotonic()-st};Path('work/3946_variable_order.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
common=['ring r=(0,x,y,t),('+','.join('v'+str(j)for j in order)+'{extra}),dp;','short=0;','option(redSB);','option(prot);']
for kind in['Pzero','Punit']:
 extra=',zp'if kind=='Punit'else'';eq=Q+Pf+([]if kind=='Punit'else[P]);I=','.join(str(q)for q in eq if q)
 if kind=='Punit':I+=',zp*('+str(P)+')-1'
 lines=[l.replace('{extra}',extra)for l in common]+['ideal I='+I+';','ideal G=std(I);','print("COMPACT_'+kind+'_DIM="+string(dim(G)));','print("COMPACT_'+kind+'_LENGTH="+string(vdim(G)));','print("COMPACT_'+kind+'_DONE");','quit;'];Path('work/3946_compact_'+kind+'.sing').write_text('\n'.join(lines)+'\n')
