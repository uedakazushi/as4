from pathlib import Path
import json,gzip,pickle,sys,time,signal
sys.path.insert(0,'code');sys.path.insert(0,'work')
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from importlib import import_module
start=time.monotonic();ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('xi','eta'),ordering='lex');g=ctx.gens();codec=import_module('2977_native_polynomial_binary');selected=json.loads(Path('work/3170_generic_coefficient_field_module.json').read_text())['selected_source_columns'];target_indices=[0,1,2,3,4,8,9];rows=[]
with gzip.open('work/3140_small594_native_projection.binary.gz','rb')as st:
 h=pickle.load(st)
 for i in range(h['source_count']+h['target_count']):p,x,e,loc=pickle.load(st);rows.append(codec.unpack_polynomial(p,ctx))
 assert pickle.load(st)['complete']
n=h['source_count'];targets=[rows[n+j]for j in target_indices];rows=[rows[j]for j in selected];assert len(rows)==58;active=set(range(58));previous=ctx.constant(1);nodes=[]
def groups(p):
 d={}
 for m,c in p.to_dict().items():d.setdefault(m[:12],{})[(0,)*12+m[-2:]]=c
 return {m:ctx.from_dict(dd)for m,dd in d.items()}
def coefficient(p,m):return groups(p).get(m,ctx.constant(0))
print('BAREISS_GENERIC_PLANES_INPUT_READY',len(rows),time.monotonic()-start,flush=True);stage=time.monotonic()
while active:
 best=None
 for i in active:
  for m,c in groups(rows[i]).items():
   cost=(int(c.total_degree()),len(c),len(rows[i]),i,m)
   if best is None or cost<best[0]:best=(cost,i,m,c)
 cost,i,m,pivot=best;br=rows[i];active.remove(i);updated=[]
 for j in list(active):
  c=coefficient(rows[j],m);num=pivot*rows[j]-c*br;q,r=divmod(num,previous);assert not r,('source',len(nodes),j);rows[j]=q
  if not q:active.remove(j)
 for j in range(len(targets)):
  c=coefficient(targets[j],m);num=pivot*targets[j]-c*br;q,r=divmod(num,previous);assert not r,('target',len(nodes),j);targets[j]=q
 nodes.append({'source':selected[i],'pivot_compact_monomial':list(map(int,m)),'pivot_polynomial':str(pivot),'previous_pivot':str(previous),'pivot_degree':int(pivot.total_degree()),'pivot_terms':len(pivot)});previous=pivot
 rec={'status':'FRACTION_FREE_PARTIAL_GENERIC_FIELD_ELIMINATION_NOT_CLOSED_PROOF','steps':len(nodes),'remaining_sources':len(active),'target_membership':[not p for p in targets],'target_terms':[len(p)for p in targets],'target_parameter_degrees':[max((int(m[-2]+m[-1])for m in p.monoms()),default=0)for p in targets],'DAG':nodes,'seconds':time.monotonic()-start};Path('work/3172_fraction_free_generic_planes.json').write_text(json.dumps(rec,indent=2)+'\n');print('BAREISS_STEP',len(nodes),len(active),'pivotdegree',pivot.total_degree(),'terms',len(pivot),'targets',rec['target_terms'],time.monotonic()-start,flush=True)
 if time.monotonic()-stage>140:break
if not active:rec['status']='FRACTION_FREE_GENERIC_FIELD_MEMBERSHIP_COMPLETE_NOT_ALL_CLOSED_PROOF';Path('work/3172_fraction_free_generic_planes.json').write_text(json.dumps(rec,indent=2)+'\n');print(rec['status'],rec['target_membership'],time.monotonic()-start,flush=True)
