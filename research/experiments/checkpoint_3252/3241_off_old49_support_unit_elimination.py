from pathlib import Path
import json,gzip,pickle,sys,time
sys.path.insert(0,'code');sys.path.insert(0,'work')
from flint import fmpq_mpoly_ctx
from importlib import import_module
from exact_DLC_parameter_polynomial import make_DLC_Laurent_space
start=time.monotonic();ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('xi','eta'),ordering='lex');LP,zero,one,dec=make_DLC_Laurent_space(ctx);codec=import_module('2977_native_polynomial_binary');rows=[]
with gzip.open('work/3140_small594_native_projection.binary.gz','rb')as st:
 header=pickle.load(st)
 for i in range(header['source_count']+header['target_count']):p,x,e,loc=pickle.load(st);r=LP(codec.unpack_polynomial(p,ctx));rows.append(r)
 assert pickle.load(st)['complete']
rows=rows[:87];selected=json.loads(Path('work/3194_two_parameter_coefficient_completion.json').read_text())['initial_selected_source_indices'];support=set().union(*(set(rows[i].groups())for i in selected));print("ACTUAL_OLD49_SUPPORT",len(support),flush=True)
active=set(range(87));basis=[];nodes=[];stage=time.monotonic();print('OFF_OLD49_UNIT_START',len(support),flush=True)
while active and time.monotonic()-stage<130:
 best=None
 for i in active:
  for m,c in rows[i].groups().items():
   if m in support or not c.unit():continue
   cost=(len(rows[i].p)*(1+int(c.p.total_degree())+abs(c.x)+abs(c.e)+sum(abs(k)for k in c.loc)),i,m)
   if best is None or cost<best[0]:best=(cost,i,m,c)
 if best is None:break
 _,i,m,c=best;scale=c.inverse_unit();br=rows[i]*scale;assert not(br.coefficient(m)-one);active.remove(i);basis.append(br);nodes.append({'source':i,'pivot':list(m),'unit_normalization':scale.encode()})
 for j in list(active):
  c=rows[j].coefficient(m)
  if c:rows[j]=rows[j]-c*br
  if not rows[j]:active.remove(j)
 print('OFF_OLD49_UNIT_STEP',len(basis),'active',len(active),'maxterms',max(len(rows[j].p)for j in active),time.monotonic()-start,flush=True)
inside=[i for i in active if set(rows[i].groups())<=support];outside=sorted(active-set(inside));report={'status':'DISCOVERY_EXACT_QQ_OFF_OLD49_SUPPORT_UNIT_DAG','basis_DAG':nodes,'inside_source_indices':inside,'remaining_outside_source_indices':outside,'basis_count':len(basis),'old49_selected':selected,'seconds':time.monotonic()-start};path=Path('work/3241_off_old49_support_unit_elimination.binary.gz')
with gzip.open(path,'wb',compresslevel=1)as st:
 pickle.dump(report,st,protocol=5)
 for r in basis+rows:pickle.dump((codec.pack_polynomial(r.p),r.x,r.e,r.loc),st,protocol=5)
 pickle.dump({'complete':True},st,protocol=5)
Path('work/3241_off_old49_support_unit_elimination.json').write_text(json.dumps(report,indent=2,default=int)+'\n');print('OFF_OLD49_UNIT_DONE',len(basis),'inside',len(inside),'outside',len(outside),time.monotonic()-start,flush=True)
