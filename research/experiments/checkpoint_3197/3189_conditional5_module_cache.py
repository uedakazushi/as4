from pathlib import Path
prefix=Path('work/3186_conditional_five_planes.py').read_text().split('env=os.environ.copy()')[0]
exec(compile(prefix,'five_plane_restricted_native_sources','exec'))
from flint import nmod_mat
from exact_DLC_parameter_polynomial import make_DLC_Laurent_space
LL,z0,z1,dec=make_DLC_Laurent_space(ctx);allp=[];seen=set();origins=[]
def append(p,origin):
 if not p:return
 mon=p.term_content().monoms()[0];p=p//(g[-2]**mon[-2]*g[-1]**mon[-1]);p=p/p.leading_coefficient()
 if str(p)not in seen:seen.add(str(p));allp.append(p);origins.append(origin)
for ix,p in nn['sources']:
 pp,k=rescale_eta_v0(p);append(pp.compose(*sub),['original_Pf',list(ix),k])
for p,d in zip(polys,descriptors):
 if 15<=d['index']<32:
  for j in [None,0,2,5,6,9,10]:append(p if j is None else p*g[j],['global_C_restricted_times_variable',d['index']-15,j])
 elif d['index']>=32:append(p,['global_Q_restricted',d['index']-32])
targets=[P*g[6],P*g[10]];order=sorted(range(len(allp)),key=lambda i:(len(allp[i]),int(allp[i].total_degree())));allp=[allp[i]for i in order];origins=[origins[i]for i in order];psubs=list(g);psubs[-2]=ctx.constant(3);psubs[-1]=ctx.constant(5);special=[p.compose(*psubs)for p in allp+targets];mm=sorted(set(m[:12]for p in special for m in p.monoms()));where={m:i for i,m in enumerate(mm)};prime=1000000007;A=nmod_mat(len(mm),len(special),prime)
for j,p in enumerate(special):
 for m,c in p.to_dict().items():A[where[m[:12]],j]=int(c.numerator)*pow(int(c.denominator),-1,prime)%prime
R,rank=A.rref();cols=[];j=0
for i in range(rank):
 while not R[i,j]:j+=1
 cols.append(j);j+=1
ns=len(allp);member=[ns+i not in cols for i in range(2)];print('CONDITIONAL5_DEGREE4_GF',len(allp),len(mm),sum(i<ns for i in cols),member,time.monotonic()-start,flush=True);selected=[i for i in cols if i<ns];rows=[LL(allp[i])for i in selected];targets=[LL(p)for p in targets];active=set(range(len(rows)));nodes=[];stage=time.monotonic()
while active and not all(not r for r in targets):
 best=None
 for i in sorted(active,key=lambda i:len(rows[i].p)):
  for m,c in rows[i].groups().items():
   if c.unit():
    item=(len(rows[i].p)*(1+len(c.p)),int(c.p.total_degree()),i,m)
    if best is None or item<best[0]:best=(item,i,m,c)
  if best is not None and len(rows[i].p)>best[0][0]:break
 if best is None:break
 _,i,m,c=best;br=rows[i]*c.inverse_unit();active.remove(i);assert not(br.coefficient(m)-z1);updates=[]
 for j in list(active):
  cc=rows[j].coefficient(m)
  if cc:rows[j]=rows[j]-cc*br;updates.append(j)
  if not rows[j]:active.remove(j)
 for j,r in enumerate(targets):
  cc=r.coefficient(m)
  if cc:targets[j]=r-cc*br
 nodes.append({'source':selected[i],'pivot':list(map(int,m)),'unit_normalization':c.inverse_unit().encode()});rec={'status':'CONDITIONAL_FIVE_PLANES_DEGREE4_UNIT_MODULE_PARTIAL_NOT_FRESH_PROOF','GF_source_count':len(allp),'GF_rank':sum(i<ns for i in cols),'GF_target_membership':member,'selected_source_indices':selected,'steps':len(nodes),'active':len(active),'target_membership':[not r for r in targets],'target_terms':[len(r.p)for r in targets],'DAG':nodes,'source_descriptors':origins,'seconds':time.monotonic()-start};Path('work/3189_conditional5_degree4_plane_module.json').write_text(json.dumps(rec,indent=2)+'\n')
 if len(nodes)%10==0 or all(not r for r in targets):print('CONDITIONAL5_UNIT_ROWS',len(nodes),len(active),rec['target_membership'],rec['target_terms'],time.monotonic()-start,flush=True)
 if time.monotonic()-stage>100:break
print('CONDITIONAL5_UNIT_MODULE_FINISHED',len(nodes),[not r for r in targets],time.monotonic()-start,flush=True)

import pickle,gzip
from importlib import import_module
sys.path.insert(0,'work');codec=import_module('2977_native_polynomial_binary');rec.update(active_source_indices=sorted(active),original_generator_count=len(allp),selected_count=len(rows),target_count=len(targets))
with gzip.open('work/3189_conditional5_degree4_unit_residual.binary.gz','wb',compresslevel=1)as stream:
 pickle.dump(rec,stream,protocol=5)
 for r in rows+targets:pickle.dump((codec.pack_polynomial(r.p),r.x,r.e,r.loc),stream,protocol=5)
 pickle.dump({'complete':True},stream,protocol=5)
print('CONDITIONAL5_MODULE_RESIDUAL_CACHE_SAVED',time.monotonic()-start,flush=True)
