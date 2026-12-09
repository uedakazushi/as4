from pathlib import Path
import json,gzip,pickle,sys,time,hashlib
from collections import Counter
sys.path.insert(0,'work')
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from importlib import import_module
start=time.monotonic();ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('xi','eta'),ordering='lex');pc=fmpq_mpoly_ctx.get(('xi','eta'),ordering='lex');codec=import_module('2977_native_polynomial_binary');pz=pc.constant(0);po=pc.constant(1);allrows=[]
with gzip.open('work/3189_conditional5_degree4_unit_residual.binary.gz','rb')as st:
 parent=pickle.load(st)
 for i in range(parent['selected_count']+parent['target_count']):p,x,e,loc=pickle.load(st);allrows.append((codec.unpack_polynomial(p,ctx),x,e,loc))
 assert pickle.load(st)['complete']
indices=parent['active_source_indices'];rawsources=[allrows[i]for i in indices];rawtargets=allrows[parent['selected_count']:]
def coefficients(p):
 dd={}
 for m,c in p.to_dict().items():dd.setdefault(m[:12],{})[m[-2:]]=c
 return {m:pc.from_dict(v)for m,v in dd.items()}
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
rows={};initial=[];targets=[];tinitial=[]
for i,(p,x,e,loc)in enumerate(rawsources):rows[i],c=primitive(coefficients(p));initial.append(str(c))
for p,x,e,loc in rawtargets:q,c=primitive(coefficients(p));targets.append(q);tinitial.append(str(c))
inputs={'scope':'Five explicit plane hypotheses; residuals after104 verified R-unit pivots on selected139 of624 original restricted necessities. No unconditional necessity asserted.','parent_unit_DAG':parent['DAG'],'parent_selected_source_indices':parent['selected_source_indices'],'source_residual_indices':indices,'source_polynomials':[str(p)for p,x,e,loc in rawsources],'source_Runit_shifts':[[x,e,list(loc)]for p,x,e,loc in rawsources],'target_polynomials':[str(p)for p,x,e,loc in rawtargets],'target_Runit_shifts':[[x,e,list(loc)]for p,x,e,loc in rawtargets]}
with gzip.open('work/3203_conditional5_input_witness.json.gz','wt')as st:json.dump(inputs,st)
active=set(rows);nodes=[];stage=time.monotonic();print('CONDITIONAL5_QQ_COEFFICIENT_MATRIX_READY',len(active),len(set(m for r in rows.values()for m in r)),time.monotonic()-start,flush=True)
while active:
 counts=Counter(m for i in active for m in rows[i]);terms={i:sum(len(p)for p in rows[i].values())for i in active};best=None
 for i in active:
  for m,p in rows[i].items():
   cost=((len(rows[i])-1)*(counts[m]-1),counts[m],int(p.total_degree()),len(p),terms[i],i,m)
   if best is None or cost<best[0]:best=(cost,i,m,p)
 cost,i,m,pivot=best;br=rows[i];active.remove(i);updates=[]
 for j in list(active):
  c=rows[j].get(m,pz)
  if not c:continue
  rows[j],content=primitive({mm:pivot*rows[j].get(mm,pz)-c*br.get(mm,pz)for mm in rows[j].keys()|br.keys()});updates.append({'row':j,'pivot_coefficient':str(c),'removed_content':str(content)})
  if not rows[j]:active.remove(j)
 tparts=[]
 for j,r in enumerate(targets):
  c=r.get(m,pz)
  if not c:continue
  targets[j],content=primitive({mm:pivot*r.get(mm,pz)-c*br.get(mm,pz)for mm in r.keys()|br.keys()});tparts.append({'target':j,'pivot_coefficient':str(c),'removed_content':str(content)})
 nodes.append({'source':i,'pivot':list(map(int,m)),'pivot_polynomial':str(pivot),'source_updates':updates,'target_updates':tparts});rec={'status':'CONDITIONAL5_QQ_EXTRA_PLANES_FIELD_ELIMINATION_PARTIAL_NOT_CLOSED_PROOF','source_row_count':len(indices),'initial_source_contents':initial,'initial_target_contents':tinitial,'source_residual_indices':indices,'target_indices':[0,1],'steps':len(nodes),'active_sources':sorted(active),'target_membership':[not r for r in targets],'target_terms':[sum(len(p)for p in r.values())for r in targets],'DAG':nodes,'seconds':time.monotonic()-start};Path('work/3203_conditional5_QQ_coefficient_elimination.json').write_text(json.dumps(rec,indent=2)+'\n');print('CONDITIONAL5_QQ_STEP',len(nodes),len(active),'pivotdegree',pivot.total_degree(),'targets',rec['target_terms'],time.monotonic()-start,flush=True)
 if len(nodes)%5==0 or not active or time.monotonic()-stage>140:
  with gzip.open('work/3203_conditional5_active_rows.json.gz.tmp','wt')as st:json.dump({'metadata':rec,'rows':{str(i):[[list(map(int,m)),str(p)]for m,p in rows[i].items()]for i in active},'targets':[[[list(map(int,m)),str(p)]for m,p in r.items()]for r in targets]},st)
  Path('work/3203_conditional5_active_rows.json.gz.tmp').replace('work/3203_conditional5_active_rows.json.gz')
 if time.monotonic()-stage>140:break
if not active:
 rec['status']='EXACT_QQ_CONDITIONAL5_BOTH_EXTRA_PLANE_MEMBERSHIPS_PASS_NOT_ALL_CLOSED_PROOF'if all(not r for r in targets)else'CONDITIONAL5_EXTRA_TARGET_NOT_IN_SELECTED_DEGREE4_SPAN';Path('work/3203_conditional5_QQ_coefficient_elimination.json').write_text(json.dumps(rec,indent=2)+'\n');print(rec['status'],rec['target_membership'],time.monotonic()-start,flush=True)
