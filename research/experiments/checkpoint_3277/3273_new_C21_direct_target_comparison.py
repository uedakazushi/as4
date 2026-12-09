from pathlib import Path
import json,gzip,pickle,sys,time
sys.path.insert(0,'work');sys.path.insert(0,'code')
from importlib import import_module
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from exact_DLC_parameter_polynomial import make_DLC_Laurent_space
s=time.monotonic();ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('xi','eta'),ordering='lex');LP,z,o,dec=make_DLC_Laurent_space(ctx);codec=import_module('2977_native_polynomial_binary');rows=[]
with gzip.open('work/3269_project_one_new_C21_block.binary.gz','rb')as st:
 meta=pickle.load(st)
 for j in range(12):p,x,e,loc=pickle.load(st);rows.append(LP(codec.unpack_polynomial(p,ctx),x,e,loc))
 assert pickle.load(st)['complete']
with gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_generic_open_complete_projection_witness.json.gz','rt')as st:pw=json.load(st)
targets=[dec(pw['expected_projected_targets'][str(j)])for j in range(5)];results=[]
for j,t in enumerate(targets):
 found=[]
 for k,r in enumerate(rows):
  if not r:continue
  if set(r.groups())!=set(t.groups()):continue
  mon=next(iter(t.groups()));a=r.coefficient(mon);b=t.coefficient(mon);q,rem=divmod(a.p,b.p)
  if rem:continue
  c=LP(q,a.x-b.x,a.e-b.e,tuple(x-y for x,y in zip(a.loc,b.loc)))
  if not(r-c*t):found.append({'source_variable':k,'scalar':c.encode(),'scalar_is_R_unit':c.unit()})
 results.append({'target':j,'direct_matches':found});print('C21_DIRECT_TARGET_COMPARISON',results[-1],time.monotonic()-s,flush=True)
Path('work/3273_new_C21_direct_target_comparison.json').write_text(json.dumps({'status':'EXACT_QQ_DIRECT_C21_PROJECTED_SOURCE_TARGET_COMPARISON','results':results,'seconds':time.monotonic()-s},indent=2)+'\n')
