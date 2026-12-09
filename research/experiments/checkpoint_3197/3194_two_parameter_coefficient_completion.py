from pathlib import Path
import json,gzip,pickle,sys,time
sys.path.insert(0,'work')
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from importlib import import_module
start=time.monotonic();ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('xi','eta'),ordering='lex');pc=fmpq_mpoly_ctx.get(('xi','eta'),ordering='lex');codec=import_module('2977_native_polynomial_binary');pz=pc.constant(0);po=pc.constant(1)
with gzip.open('work/3188_primitive_generic_plane_elimination.binary.gz','rb')as st:
 meta=pickle.load(st);nr=meta['source_row_count'];oldrows=[codec.unpack_polynomial(pickle.load(st),ctx)for i in range(nr)];oldtargets=[codec.unpack_polynomial(pickle.load(st),ctx)for i in meta['target_indices']];assert pickle.load(st)['complete']
def coefficients(p):
 groups={}
 for m,c in p.to_dict().items():groups.setdefault(m[:12],{})[m[-2:]]=c
 return {m:pc.from_dict(dd)for m,dd in groups.items()}
def native(row):return ctx.from_dict({m+ex:c for m,p in row.items()for ex,c in p.to_dict().items()})
active=set(meta['active_sources']);rows={i:coefficients(oldrows[i])for i in active};targets=[coefficients(p)for p in oldtargets]
for i in active:assert native(rows[i])==oldrows[i]
for r,p in zip(targets,oldtargets):assert native(r)==p
nodes=meta['DAG'];print('QQ_TWO_PARAMETER_COEFFICIENT_REPRESENTATION_VERIFIED',len(nodes),len(active),time.monotonic()-start,flush=True);stage=time.monotonic()
def primitive(dd):
 dd={m:p for m,p in dd.items()if p}
 if not dd:return {},po
 content=min(dd.values(),key=lambda p:(int(p.total_degree()),len(p)))
 for p in dd.values():
  if content.total_degree()==0:break
  content=content.gcd(p)
 content=content/content.leading_coefficient();out={}
 for m,p in dd.items():q,r=divmod(p,content);assert not r;out[m]=q
 lc=out[max(out)].leading_coefficient();return {m:p/lc for m,p in out.items()},content*lc
def update(row,pivot,c,br):
 if not c:return row,po
 return primitive({m:pivot*row.get(m,pz)-c*br.get(m,pz)for m in row.keys()|br.keys()})
while active:
 best=None
 for i in active:
  for m,p in rows[i].items():
   cost=(int(p.total_degree()),len(p),sum(len(q)for q in rows[i].values()),i,m)
   if best is None or cost<best[0]:best=(cost,i,m,p)
 cost,i,m,pivot=best;br=rows[i];active.remove(i);updates=[]
 for j in list(active):
  c=rows[j].get(m,pz)
  if not c:continue
  rows[j],content=update(rows[j],pivot,c,br);updates.append({'row':j,'pivot_coefficient':str(c),'removed_content':str(content)})
  if not rows[j]:active.remove(j)
 tparts=[]
 for j,r in enumerate(targets):
  c=r.get(m,pz)
  if not c:continue
  targets[j],content=update(r,pivot,c,br);tparts.append({'target':j,'pivot_coefficient':str(c),'removed_content':str(content)})
 nodes.append({'source':i,'pivot':list(map(int,m)),'pivot_polynomial':str(pivot),'source_updates':updates,'target_updates':tparts});rec={**meta,'status':'QQ_TWO_PARAMETER_COEFFICIENT_ELIMINATION_PARTIAL_NOT_CLOSED_PROOF','DAG':nodes,'steps':len(nodes),'active_sources':sorted(active),'target_membership':[not r for r in targets],'target_terms':[sum(len(p)for p in r.values())for r in targets],'pivot_degree':int(pivot.total_degree()),'representation':'QQ[xi,eta] coefficient matrix in compact monomials','seconds':time.monotonic()-start};Path('work/3194_two_parameter_coefficient_completion.json').write_text(json.dumps(rec,indent=2)+'\n');print('QQ_TWO_PARAMETER_STEP',len(nodes),len(active),'pivotdegree',pivot.total_degree(),'targetterms',rec['target_terms'],time.monotonic()-start,flush=True)
 # A compact, resumable checkpoint contains only the remaining coefficient rows.
 with gzip.open('work/3194_active_coefficient_rows.json.gz.tmp','wt')as st:json.dump({'metadata':rec,'rows':{str(i):[[list(map(int,m)),str(p)]for m,p in rows[i].items()]for i in active},'targets':[[[list(map(int,m)),str(p)]for m,p in r.items()]for r in targets]},st)
 Path('work/3194_active_coefficient_rows.json.gz.tmp').replace('work/3194_active_coefficient_rows.json.gz')
 if time.monotonic()-stage>140:break
if not active:
 rec['status']='EXACT_QQ_GENERIC_FIRST_FIVE_PLANE_MEMBERSHIP_COMPLETE_NOT_ALL_CLOSED_PROOF';Path('work/3194_two_parameter_coefficient_completion.json').write_text(json.dumps(rec,indent=2)+'\n');print(rec['status'],rec['target_membership'],time.monotonic()-start,flush=True)
