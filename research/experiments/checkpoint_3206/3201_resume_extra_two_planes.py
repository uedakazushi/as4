from pathlib import Path
import json,gzip,sys,time,copy
from flint import fmpq_mpoly_ctx,fmpq_mpoly
start=time.monotonic();pc=fmpq_mpoly_ctx.get(('xi','eta'),ordering='lex');pz=pc.constant(0);po=pc.constant(1)
with gzip.open('work/3198_extra_active_coefficient_rows.json.gz','rt')as st:checkpoint=json.load(st)
meta=checkpoint['metadata'];nodes=copy.deepcopy(meta['DAG']);rows={int(i):{tuple(m):fmpq_mpoly(p,pc)for m,p in rr}for i,rr in checkpoint['rows'].items()};targets=[{tuple(m):fmpq_mpoly(p,pc)for m,p in rr}for rr in checkpoint['targets']];active=set(rows);seed={'steps':meta['completed_extra_target_pivots']};assert seed['steps']==44 and len(active)==5
print('EXTRA_TWO_PLANE_FINAL_FIVE_READY',seed['steps'],time.monotonic()-start,flush=True);stage=time.monotonic()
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
 rec={**meta,'status':'EXACT_QQ_EXTRA_TWO_PLANES_REPLAY_IN_PROGRESS_NOT_CLOSED_PROOF','DAG':nodes,'completed_extra_target_pivots':step+1,'active_sources':sorted(active),'extra_target_membership':[not r for r in targets],'extra_target_terms':[sum(len(p)for p in r.values())for r in targets],'seconds':time.monotonic()-start};Path('work/3201_complete_extra_two_generic_planes.json').write_text(json.dumps(rec,indent=2)+'\n');print('EXTRA_TWO_PLANE_STEP',step+1,len(active),rec['extra_target_membership'],rec['extra_target_terms'],time.monotonic()-start,flush=True)
 if (step+1)%5==0 or not active or time.monotonic()-stage>140:
  with gzip.open('work/3201_extra_active_coefficient_rows.json.gz.tmp','wt')as st:json.dump({'metadata':rec,'rows':{str(i):[[list(map(int,m)),str(p)]for m,p in rows[i].items()]for i in active},'targets':[[[list(map(int,m)),str(p)]for m,p in r.items()]for r in targets]},st)
  Path('work/3201_extra_active_coefficient_rows.json.gz.tmp').replace('work/3201_extra_active_coefficient_rows.json.gz')
 if time.monotonic()-stage>140:break
if not active:
 rec['status']='EXACT_QQ_GENERIC_ALL_SEVEN_PLANE_MEMBERSHIP_COMPLETE_NOT_ALL_CLOSED_PROOF'if all(not r for r in targets)else'EXACT_QQ_GENERIC_EXTRA_TARGET_NONZERO_AFTER_ALL49_PIVOTS';rec['all_seven_target_membership']=[True]*5+[not r for r in targets];Path('work/3201_complete_extra_two_generic_planes.json').write_text(json.dumps(rec,indent=2)+'\n');print(rec['status'],rec['all_seven_target_membership'],time.monotonic()-start,flush=True)
