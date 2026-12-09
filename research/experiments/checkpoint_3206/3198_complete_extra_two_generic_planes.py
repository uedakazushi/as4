from pathlib import Path
import json,gzip,pickle,sys,time,copy
sys.path.insert(0,'work')
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from importlib import import_module
start=time.monotonic();ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('xi','eta'),ordering='lex');pc=fmpq_mpoly_ctx.get(('xi','eta'),ordering='lex');codec=import_module('2977_native_polynomial_binary');pz=pc.constant(0);po=pc.constant(1)
with gzip.open('work/3182_primitive_generic_plane_elimination.binary.gz','rb')as st:
 seed=pickle.load(st);nr=seed['source_row_count'];oldrows=[codec.unpack_polynomial(pickle.load(st),ctx)for i in range(nr)];oldtargets=[codec.unpack_polynomial(pickle.load(st),ctx)for i in seed['target_indices']];assert pickle.load(st)['complete']
meta=json.loads(Path('work/3194_two_parameter_coefficient_completion.json').read_text());assert meta['target_membership']==[True]*5 and meta['steps']==49;assert meta['DAG'][:seed['steps']]==seed['DAG'];nodes=copy.deepcopy(meta['DAG']);meta['initial_target_contents']=seed['initial_target_contents'];meta['target_indices']=seed['target_indices']
def coefficients(p):
 dd={}
 for m,c in p.to_dict().items():dd.setdefault(m[:12],{})[m[-2:]]=c
 return {m:pc.from_dict(v)for m,v in dd.items()}
def native(dd):return ctx.from_dict({m+ex:c for m,p in dd.items()for ex,c in p.to_dict().items()})
rows={i:coefficients(oldrows[i])for i in seed['active_sources']};targets=[coefficients(oldtargets[j])for j in [5,6]];active=set(rows)
for i in active:assert native(rows[i])==oldrows[i]
for r,j in zip(targets,[5,6]):assert native(r)==oldtargets[j]
def divide_row(dd,content):
 out={}
 for m,p in dd.items():
  q,r=divmod(p,content);assert not r
  if q:out[m]=q
 return out
def primitive(dd):
 dd={m:p for m,p in dd.items()if p}
 if not dd:return {},po
 content=min(dd.values(),key=lambda p:(int(p.total_degree()),len(p)))
 for p in dd.values():
  if content.total_degree()==0:break
  content=content.gcd(p)
 content=content/content.leading_coefficient();out=divide_row(dd,content);lc=out[max(out)].leading_coefficient();return {m:p/lc for m,p in out.items()},content*lc
print('EXTRA_TWO_PLANE_REPLAY_READY',seed['steps'],len(active),time.monotonic()-start,flush=True);stage=time.monotonic()
for step in range(seed['steps'],49):
 n=nodes[step];i=n['source'];m=tuple(n['pivot']);pivot=fmpq_mpoly(n['pivot_polynomial'],pc);assert i in active;br=rows[i];assert br.get(m,pz)==pivot;active.remove(i)
 assert {r['row']for r in n['source_updates']}=={j for j in active if rows[j].get(m,pz)}
 for r in n['source_updates']:
  j=r['row'];c=fmpq_mpoly(r['pivot_coefficient'],pc);content=fmpq_mpoly(r['removed_content'],pc);assert rows[j].get(m,pz)==c and content
  rows[j]=divide_row({mm:pivot*rows[j].get(mm,pz)-c*br.get(mm,pz)for mm in rows[j].keys()|br.keys()},content)
  if not rows[j]:active.remove(j)
 extra=[]
 for j,r in enumerate(targets):
  c=r.get(m,pz)
  if not c:continue
  targets[j],content=primitive({mm:pivot*r.get(mm,pz)-c*br.get(mm,pz)for mm in r.keys()|br.keys()});extra.append({'target':j+5,'pivot_coefficient':str(c),'removed_content':str(content)})
 assert not any(r['target']in [5,6]for r in n['target_updates']);n['target_updates']+=extra
 rec={**meta,'status':'EXACT_QQ_EXTRA_TWO_PLANES_REPLAY_IN_PROGRESS_NOT_CLOSED_PROOF','DAG':nodes,'completed_extra_target_pivots':step+1,'active_sources':sorted(active),'extra_target_membership':[not r for r in targets],'extra_target_terms':[sum(len(p)for p in r.values())for r in targets],'seconds':time.monotonic()-start};Path('work/3198_complete_extra_two_generic_planes.json').write_text(json.dumps(rec,indent=2)+'\n');print('EXTRA_TWO_PLANE_STEP',step+1,len(active),rec['extra_target_membership'],rec['extra_target_terms'],time.monotonic()-start,flush=True)
 if (step+1)%5==0 or not active or time.monotonic()-stage>140:
  with gzip.open('work/3198_extra_active_coefficient_rows.json.gz.tmp','wt')as st:json.dump({'metadata':rec,'rows':{str(i):[[list(map(int,m)),str(p)]for m,p in rows[i].items()]for i in active},'targets':[[[list(map(int,m)),str(p)]for m,p in r.items()]for r in targets]},st)
  Path('work/3198_extra_active_coefficient_rows.json.gz.tmp').replace('work/3198_extra_active_coefficient_rows.json.gz')
 if time.monotonic()-stage>140:break
if not active:
 rec['status']='EXACT_QQ_GENERIC_ALL_SEVEN_PLANE_MEMBERSHIP_COMPLETE_NOT_ALL_CLOSED_PROOF'if all(not r for r in targets)else'EXACT_QQ_GENERIC_EXTRA_TARGET_NONZERO_AFTER_ALL49_PIVOTS';rec['all_seven_target_membership']=[True]*5+[not r for r in targets];Path('work/3198_complete_extra_two_generic_planes.json').write_text(json.dumps(rec,indent=2)+'\n');print(rec['status'],rec['all_seven_target_membership'],time.monotonic()-start,flush=True)
