from pathlib import Path
prefix=Path('work/3172_fraction_free_generic_planes.py').read_text().split(';active=set(')[0]
exec(compile(prefix+'\n','initial_native_projection_rows','exec'))
drop={52,57,22,32,42,53,54,55,56};keep=[i for i in range(len(rows))if i not in drop];rows=[rows[i]for i in keep];selected=[selected[i]for i in keep];assert len(rows)==49
from collections import Counter
from exact_DLC_parameter_polynomial import make_DLC_Laurent_space
L,lzero,lone,decode=make_DLC_Laurent_space(ctx);one=ctx.constant(1);zero=ctx.constant(0);active=set(range(len(rows)));nodes=[];unit_divisions=True;unit_pivots=True
snapshot=Path('work/3182_primitive_generic_plane_elimination.binary.gz')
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
rowgroups=[];initial=[]
for j,p in enumerate(rows):q,dd,c=primitive(p);rows[j]=q;rowgroups.append(dd);initial.append(str(c));unit_divisions=unit_divisions and L(c).unit()
targetgroups=[];targetinitial=[]
for j,p in enumerate(targets):q,dd,c=primitive(p);targets[j]=q;targetgroups.append(dd);targetinitial.append(str(c));unit_divisions=unit_divisions and L(c).unit()
print('PRIMITIVE_INITIAL_NORMALIZATION',time.monotonic()-start,'all_Runits',unit_divisions,'source_degrees',[max((int(m[-2]+m[-1])for m in p.monoms()),default=0)for p in rows],flush=True);stage=time.monotonic()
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
 rec={'status':'PRIMITIVE_FRACTION_FREE_GENERIC_FIELD_PARTIAL_NOT_CLOSED_PROOF','initial_selected_source_indices':selected,'target_indices':target_indices,'initial_source_contents':initial,'initial_target_contents':targetinitial,'all_removed_contents_Runits':bool(unit_divisions),'all_pivots_Runits':bool(unit_pivots),'steps':len(nodes),'active_sources':sorted(active),'target_membership':[not p for p in targets],'target_terms':[len(p)for p in targets],'pivot_degree':int(pivot.total_degree()),'DAG':nodes,'source_row_count':len(rows),'rational_leading_coefficients_normalized':True,'pivot_policy':'Markowitz sparse fill-in count','seconds':time.monotonic()-start};Path('work/3182_primitive_generic_plane_elimination.json').write_text(json.dumps(rec,indent=2)+'\n');print('PRIMITIVE_STEP',len(nodes),len(active),'pivotdegree',pivot.total_degree(),'targets',rec['target_terms'],'Runitdiv/pivot',unit_divisions,unit_pivots,time.monotonic()-start,flush=True)
 if len(nodes)%5==0 or not active or time.monotonic()-stage>150:
  tmp=Path(str(snapshot)+'.tmp')
  with gzip.open(tmp,'wb',compresslevel=1)as st:
   pickle.dump(rec,st,protocol=5)
   for p in rows+targets:pickle.dump(codec.pack_polynomial(p),st,protocol=5)
   pickle.dump({'complete':True},st,protocol=5)
  tmp.replace(snapshot)
 if time.monotonic()-stage>150:break
if not active:rec['status']='PRIMITIVE_GENERIC_FIELD_MEMBERSHIP_COMPLETE_NOT_ALL_CLOSED_PROOF';Path('work/3182_primitive_generic_plane_elimination.json').write_text(json.dumps(rec,indent=2)+'\n');print(rec['status'],rec['target_membership'],time.monotonic()-start,flush=True)
