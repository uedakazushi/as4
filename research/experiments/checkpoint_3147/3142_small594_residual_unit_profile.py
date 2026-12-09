from pathlib import Path
import gzip,pickle,json,sys,time
sys.path.insert(0,'code');sys.path.insert(0,'work')
from flint import fmpq_mpoly_ctx
from importlib import import_module
from exact_DLC_parameter_polynomial import make_DLC_Laurent_space
start=time.monotonic();ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('xi','eta'),ordering='lex');L,zero,one,decode=make_DLC_Laurent_space(ctx);codec=import_module('2977_native_polynomial_binary');rows=[]
with gzip.open('work/3140_small594_native_projection.binary.gz','rb')as st:
 h=pickle.load(st)
 for i in range(h['source_count']+h['target_count']):p,x,e,loc=pickle.load(st);rows.append(L(codec.unpack_polynomial(p,ctx),x,e,loc))
 assert pickle.load(st)['complete']
records=[];unitrows=[]
for i,r in enumerate(rows[:h['source_count']]):
 if h['last_prefix_positions'][i]!=594:continue
 if not r:records.append({'source':i,'zero':True});continue
 group=r.groups();unit=[];content=None
 for m,c in group.items():
  if c.unit():unit.append(list(map(int,m)))
  content=c.p if content is None else content.gcd(c.p)
  if content.total_degree()==0:content=ctx.constant(1)
 if unit:unitrows.append(i)
 content=content/content.leading_coefficient();records.append({'source':i,'zero':False,'numerator_terms':len(r.p),'compact_columns':len(group),'unit_coefficient_count':len(unit),'unit_columns':unit,'parameter_content':str(content),'parameter_content_known_unit':L(content).unit(),'parameter_content_degree':int(content.total_degree())})
out={'status':'EXACT_QQ_RESIDUAL_UNIT_PROFILE_ONLY','all87sources_projected':all(j==594 for j in h['last_prefix_positions'][:h['source_count']]),'first5targets_projected':h['last_prefix_positions'][h['source_count']:h['source_count']+5],'unit_source_rows':unitrows,'records':records,'seconds':time.monotonic()-start};Path('work/3142_small594_residual_unit_profile.json').write_text(json.dumps(out,indent=2,default=int)+'\n');print({k:out[k]for k in ['status','all87sources_projected','first5targets_projected','unit_source_rows','seconds']},flush=True)
