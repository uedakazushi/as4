from pathlib import Path
import json,gzip,pickle,sys,time
from collections import Counter
sys.path.insert(0,'code');sys.path.insert(0,'work')
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from importlib import import_module
from exact_DLC_parameter_polynomial import make_DLC_Laurent_space
start=time.monotonic();ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('xi','eta'),ordering='lex');g=ctx.gens();codec=import_module('2977_native_polynomial_binary');L,lzero,lone,decode=make_DLC_Laurent_space(ctx);one=ctx.constant(1);zero=ctx.constant(0)
with gzip.open('work/3182_primitive_generic_plane_elimination.binary.gz','rb')as st:
 previous=json.loads(json.dumps(pickle.load(st)));nr=previous['source_row_count'];nt=len(previous['target_indices']);rows=[codec.unpack_polynomial(pickle.load(st),ctx)for _ in range(nr)];targets=[codec.unpack_polynomial(pickle.load(st),ctx)for _ in range(nt)];assert pickle.load(st)['complete']
# Focus on the five basic planes; model6/model10 require a separate proof.
targets=targets[:5];target_indices=previous['target_indices'][:5];active=set(previous['active_sources']);nodes=previous['DAG'];initial=previous['initial_source_contents'];targetinitial=previous['initial_target_contents'][:5];selected=previous['initial_selected_source_indices'];unit_divisions=previous['all_removed_contents_Runits'];unit_pivots=previous['all_pivots_Runits'];snapshot=Path('work/3184_primitive_generic_plane_elimination.binary.gz')
def groups(p):
 d={}
 for m,c in p.to_dict().items():d.setdefault(m[:12],{})[(0,)*12+m[-2:]]=c
 return {m:ctx.from_dict(dd)for m,dd in d.items()}
def primitive(p):
 if not p:return p,{},one
 dd=groups(p);gg=min(dd.values(),key=lambda c:(int(c.total_degree()),len(c)))
 for c in dd.values():
  if gg.total_degree()==0:break
  gg=gg.gcd(c)
 gg=gg/gg.leading_coefficient();q,r=divmod(p,gg);assert not r
 lc=q.leading_coefficient();q=q/lc
 return q,groups(q),gg*lc
rowgroups=[groups(p)for p in rows];targetgroups=[groups(p)for p in targets];stage=time.monotonic();print('RESUMED_MONIC_FIRST_FIVE_PLANES',len(nodes),len(active),time.monotonic()-start,flush=True)
while active:
 counts=Counter(m for i in active for m in rowgroups[i])
 best=None
 for i in active:
  for m,c in rowgroups[i].items():
   cost=((len(rowgroups[i])-1)*(counts[m]-1),counts[m],int(c.total_degree()),len(c),len(rows[i]),i,m)
   if best is None or cost<best[0]:best=(cost,i,m,c)
 cost,i,m,pivot=best;br=rows[i];active.remove(i);parts=[];unit_pivots=unit_pivots and L(pivot).unit()
 for j in list(active):
  c=rowgroups[j].get(m)
  if c is None:continue
  q,dd,content=primitive(pivot*rows[j]-c*br);rows[j]=q;rowgroups[j]=dd;parts.append({'row':j,'pivot_coefficient':str(c),'removed_content':str(content)});unit_divisions=unit_divisions and L(content).unit()
  if not q:active.remove(j)
 tparts=[]
 for j in range(len(targets)):
  c=targetgroups[j].get(m)
  if c is None:continue
  q,dd,content=primitive(pivot*targets[j]-c*br);targets[j]=q;targetgroups[j]=dd;tparts.append({'target':j,'pivot_coefficient':str(c),'removed_content':str(content)});unit_divisions=unit_divisions and L(content).unit()
 nodes.append({'source':i,'pivot':list(map(int,m)),'pivot_polynomial':str(pivot),'source_updates':parts,'target_updates':tparts})
 rec={'status':'PRIMITIVE_FRACTION_FREE_GENERIC_FIELD_PARTIAL_NOT_CLOSED_PROOF','initial_selected_source_indices':selected,'target_indices':target_indices,'initial_source_contents':initial,'initial_target_contents':targetinitial,'all_removed_contents_Runits':bool(unit_divisions),'all_pivots_Runits':bool(unit_pivots),'steps':len(nodes),'active_sources':sorted(active),'target_membership':[not p for p in targets],'target_terms':[len(p)for p in targets],'pivot_degree':int(pivot.total_degree()),'DAG':nodes,'source_row_count':len(rows),'rational_leading_coefficients_normalized':True,'pivot_policy':'Markowitz sparse fill-in count','seconds':time.monotonic()-start};Path('work/3184_primitive_generic_plane_elimination.json').write_text(json.dumps(rec,indent=2)+'\n');print('PRIMITIVE_STEP',len(nodes),len(active),'pivotdegree',pivot.total_degree(),'targets',rec['target_terms'],'Runitdiv/pivot',unit_divisions,unit_pivots,time.monotonic()-start,flush=True)
 if len(nodes)%5==0 or not active or time.monotonic()-stage>150:
  tmp=Path(str(snapshot)+'.tmp')
  with gzip.open(tmp,'wb',compresslevel=1)as st:
   pickle.dump(rec,st,protocol=5)
   for p in rows+targets:pickle.dump(codec.pack_polynomial(p),st,protocol=5)
   pickle.dump({'complete':True},st,protocol=5)
  tmp.replace(snapshot)
 if time.monotonic()-stage>150:break
if not active:rec['status']='PRIMITIVE_GENERIC_FIELD_MEMBERSHIP_COMPLETE_NOT_ALL_CLOSED_PROOF';Path('work/3184_primitive_generic_plane_elimination.json').write_text(json.dumps(rec,indent=2)+'\n');print(rec['status'],rec['target_membership'],time.monotonic()-start,flush=True)
