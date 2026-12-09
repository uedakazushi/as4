from pathlib import Path
prefix=Path('work/3216_conditional5_line_degree4_diagnostics.py').read_text().split('for name,X,Y in [')[0]
exec(compile(prefix,'all624_conditional5_sources','exec'))
import gzip,pickle,hashlib
from importlib import import_module
from flint import fmpq_mpoly_ctx
sys.path.insert(0,'work');codec=import_module('2977_native_polynomial_binary');oldrows=[]
with gzip.open('work/3189_conditional5_degree4_unit_residual.binary.gz','rb')as st:
 parent=pickle.load(st)
 for i in range(parent['selected_count']+parent['target_count']):p,x,e,loc=pickle.load(st);oldrows.append(LL(codec.unpack_polynomial(p,ctx),x,e,loc))
 assert pickle.load(st)['complete']
oldselected=parent['selected_source_indices'];lookup={j:i for i,j in enumerate(oldselected)};basis=[];piv=[]
for node in parent['DAG']:
 r=oldrows[lookup[node['source']]]*dec(node['unit_normalization']);m=tuple(node['pivot']);assert not(r.coefficient(m)-z1);basis.append(r);piv.append(m)
assert len(basis)==104
with open('work/3216_conditional5_line_degree4_diagnostics.json')as st:diag=json.load(st)
extra_indices=sorted(set(j for r in diag['results']for j in r['selected_source_columns'])-set(oldselected));newrows={}
for j in extra_indices:
 r=LL(allp[j])
 for m,b in zip(piv,basis):
  c=r.coefficient(m)
  if c:r=r-c*b
 newrows[j]=r
print('ALTERNATIVE_LINE_FRAMES_PREPARED','new_sources',len(extra_indices),extra_indices,time.monotonic()-start,flush=True)
for name,value in [('xi2',fmpq(2)),('xi14over13',fmpq(14,13)),('xi_equals_eta',None)]:
 chosen=next(r['selected_source_columns']for r in diag['results']if r['line']==name);needed=sorted(set(chosen)-set(oldselected));sp=list(g)
 if value is None:sp[-1]=g[-2];parameter='xi';parameter_index=12
 else:sp[-2]=ctx.constant(value);parameter='eta';parameter_index=13
 raw=[oldrows[i]for i in parent['active_source_indices']]+[newrows[i]for i in needed];descriptors=[['old_residual',i]for i in parent['active_source_indices']]+[['new_generator',i]for i in needed];pp=[r.p.compose(*sp)for r in raw];keep=[i for i,p in enumerate(pp)if p];pp=[pp[i]for i in keep];descriptors=[descriptors[i]for i in keep];tt=[r.p.compose(*sp)for r in oldrows[parent['selected_count']:]];pc=fmpq_mpoly_ctx.get((parameter,),ordering='lex');pz=pc.constant(0);po=pc.constant(1)
 def coefficients(p):
  d={}
  for m,c in p.to_dict().items():assert not m[25-parameter_index];d.setdefault(m[:12],{})[(int(m[parameter_index]),)]=c
  return {m:pc.from_dict(dd)for m,dd in d.items()}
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
 rows={};initial=[];targets=[];tinitial=[]
 for i,p in enumerate(pp):rows[i],c=primitive(coefficients(p));initial.append(str(c))
 for p in tt:q,c=primitive(coefficients(p));targets.append(q);tinitial.append(str(c))
 Fp=g[-2]*g[-1]*(g[-2]**2-4*g[-1])*(g[-1]-g[-2]+1)*(9*g[-1]-2*g[-2]**2-g[-2]+1);B=Fp.compose(*sp);B=B/B.leading_coefficient();inputs={'line':name,'parameter':parameter,'unit_base_B':str(B),'source_descriptors':descriptors,'source_polynomials':[str(p)for p in pp],'target_polynomials':[str(p)for p in tt],'needed_new_generators':needed,'parent_unit_DAG':parent['DAG'],'parent_selected_source_indices':oldselected,'old_residual_indices':parent['active_source_indices']}
 with gzip.open('work/3220_'+name+'_inputs.json.gz','wt')as st:json.dump(inputs,st)
 active=set(rows);nodes=[];stage=time.monotonic()
 while active:
  counts={m:sum(m in rows[i]for i in active)for m in set(m for i in active for m in rows[i])};best=None
  for i in active:
   for m,p in rows[i].items():
    cost=((len(rows[i])-1)*(counts[m]-1),counts[m],int(p.total_degree()),len(p),i,m)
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
  nodes.append({'source':i,'pivot':list(map(int,m)),'pivot_polynomial':str(pivot),'source_updates':updates,'target_updates':tparts})
 rec={'status':'EXACT_QQ_CONDITIONAL5_LINE_FRAME_FIELD_IDENTITIES_PASS'if all(not r for r in targets)else'LINE_FRAME_TARGET_NONZERO','line':name,'parameter':parameter,'unit_base_B':str(B),'source_row_count':len(pp),'initial_source_contents':initial,'initial_target_contents':tinitial,'initial_selected_source_indices':list(range(len(pp))),'target_indices':[0,1],'steps':len(nodes),'target_membership':[not r for r in targets],'target_terms':[sum(len(p)for p in r.values())for r in targets],'DAG':nodes,'seconds':time.monotonic()-start};Path('work/3220_'+name+'_elimination.json').write_text(json.dumps(rec,indent=2)+'\n');print('ALTERNATIVE_LINE_FRAME_QQ_RESULT',name,len(pp),len(nodes),rec['target_membership'],time.monotonic()-start,flush=True)
