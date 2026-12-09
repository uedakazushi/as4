from pathlib import Path
import json,gzip,pickle,sys,time
sys.path.insert(0,'code');sys.path.insert(0,'work')
from flint import fmpq_mpoly_ctx
from importlib import import_module
from exact_DLC_parameter_polynomial import make_DLC_Laurent_space
start=time.monotonic();ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('xi','eta'),ordering='lex');L,zero,one,decode=make_DLC_Laurent_space(ctx);codec=import_module('2977_native_polynomial_binary')
with gzip.open('work/3140_small594_native_projection.binary.gz','rb')as st:
 parent=pickle.load(st);assert parent['projection_complete'];rows=[]
 for i in range(parent['source_count']+parent['target_count']):p,x,e,loc=pickle.load(st);rows.append(L(codec.unpack_polynomial(p,ctx),x,e,loc))
 assert pickle.load(st)['complete']
targets=rows[parent['source_count']:];rows=rows[:parent['source_count']];active={i for i,r in enumerate(rows)if r};basis=[];nodes=[];stage=time.monotonic();reason='unit_pivots_exhausted'
print('SMALL594_NATIVE_UNIT_CLOSURE_START',len(active),time.monotonic()-start,flush=True)
while active:
 best=None
 for i in active:
  r=rows[i]
  for m,c in r.groups().items():
   if not c.unit():continue
   q=c.p.leading_coefficient();height=max(abs(int(q.numerator)).bit_length(),int(q.denominator).bit_length());cost=len(r.p)*(1+int(c.p.total_degree())+abs(c.x)+abs(c.e)+sum(abs(k)for k in c.loc));item=(cost,height,i,tuple(map(int,m)))
   if best is None or item<best[0]:best=(item,i,m,c)
 if best is None:break
 _,i,mon,c=best;scale=c.inverse_unit();br=rows[i]*scale;assert not(br.coefficient(mon)-one);k=len(basis);basis.append(br);nodes.append({'source':i,'pivot':list(map(int,mon)),'unit_normalization':scale.encode()});active.remove(i)
 for h in list(active):
  c=rows[h].coefficient(mon)
  if c:rows[h]=rows[h]-c*br
  if not rows[h]:active.remove(h)
 for h,r in enumerate(targets):
  c=r.coefficient(mon)
  if c:targets[h]=r-c*br
 if len(basis)%5==0:
  partial={'status':'WIP_NECESSARY_UNIT_DAG_NOT_FRESH_PROOF','basis_DAG':nodes,'active':sorted(active),'target_terms':[len(r.p)for r in targets],'seconds':time.monotonic()-stage};Path('work/3144_small594_partial_DAG.json').write_text(json.dumps(partial,indent=2,default=int)+'\n');print('SMALL594_NEW_UNIT_ROWS',len(basis),len(active),[len(r.p)for r in targets],time.monotonic()-stage,flush=True)
 if time.monotonic()-stage>150:reason='soft_time_limit';break
report={'status':'EXACT_QQ_SMALL594_NATIVE_UNIT_CLOSURE_NOT_FRESH_ORIGINAL_PROOF','parent_metadata':parent,'new_unit_rows':len(basis),'basis_DAG':nodes,'active_sources':sorted(active),'target_terms':[len(r.p)for r in targets],'target_membership':[not r for r in targets],'stop_reason':reason,'stage_seconds':time.monotonic()-stage};Path('work/3144_small594_native_unit_closure.json').write_text(json.dumps(report,indent=2,default=int)+'\n');path=Path('work/3144_small594_native_unit_closure.binary.gz');tmp=Path(str(path)+'.tmp')
with gzip.open(tmp,'wb',compresslevel=1)as st:
 pickle.dump(report,st,protocol=5)
 for r in basis+rows+targets:pickle.dump((codec.pack_polynomial(r.p),r.x,r.e,r.loc),st,protocol=5)
 pickle.dump({'complete':True},st,protocol=5)
tmp.replace(path);print('SMALL594_NATIVE_UNIT_CLOSURE_SAVED',report['new_unit_rows'],len(active),report['target_membership'],report['stop_reason'],time.monotonic()-start,flush=True)
