from pathlib import Path
import json,itertools,time,runpy,sys,gc
from flint import fmpq,fmpq_mpoly_ctx,nmod_mat
st=time.monotonic();src=Path('work/4737_generic_source_block_rank_profile.py').read_text().split('prime=1000000007')[0];env={'__file__':str(Path('work/4737_generic_source_block_rank_profile.py').resolve())};exec(compile(src,'fresh_full_source','exec'),env);Q,F,V=env['Q'],env['F'],env['v'];source=[q*V[a]*V[b] for q in Q for a,b in itertools.combinations_with_replacement(range(12),2)]+F;assert len(source)==1665;sd=[a.to_dict() for a in source];del source;gc.collect();reduce_constraints=runpy.run_path('work/4743_exact_binomial_constraint_reduction.py')['reduce_constraints'];p=1000000007;hist=[];print('FRESH_FULL_SOURCE_READY',sum(map(len,sd)),time.monotonic()-st,flush=True)
def mod(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
for degree in range(2):
 pm=[tuple(w.count(j) for j in range(3)) for d in range(degree+1) for w in itertools.combinations_with_replacement(range(3),d)];width=len(pm);rowmap={}
 for j,d in enumerate(sd):
  for ex,c in d.items():
   keyV=sum(int(ex[k])<<(4*k) for k in range(12))
   for m,mon in enumerate(pm):
    key=(keyV,)+tuple(int(ex[12+k])+mon[k] for k in range(3));row=rowmap.setdefault(key,{});index=j*width+m;row[index]=row.get(index,fmpq(0))+c
 rows=list(rowmap.values());del rowmap;gc.collect();print('FULL_SYZYGY_COEFFICIENT_SYSTEM',degree,1665*width,len(rows),sum(map(len,rows)),time.monotonic()-st,flush=True);variables,lift,rows,stats=reduce_constraints(rows,1665*width);rec={'degree':degree,'unknowns':1665*width,'remaining_variables':len(variables),'equations':len(rows),'entries':sum(map(len,rows)),'reduction':stats};print('FULL_SYZYGY_EXACT_BINOMIAL_REDUCTION',rec,time.monotonic()-st,flush=True)
 if len(variables)>2000 or len(rows)*len(variables)>25000000:rec['dense_skipped_resource_guard']=True;hist.append(rec);continue
 M=nmod_mat([[mod(row.get(j,0)) for j in variables] for row in rows],p);R,rank=M.rref();rank=int(rank);piv=[next(j for j in range(len(variables)) if R[i,j]) for i in range(rank)];free=[j for j in range(len(variables)) if j not in piv];values=[2**e[0]*3**e[1]*7**e[2]%p for e in pm];evaluated=[]
 for f in free:
  coefs={variables[f]:1}
  for i,k in enumerate(piv):
   co=-int(R[i,f])%p
   if co:coefs[variables[k]]=co
  v=[0]*1665
  for root,co in coefs.items():
   for j,w in lift[root]:v[j//width]=(v[j//width]+co*mod(w)*values[j%width])%p
  evaluated.append(v)
 rho=int(nmod_mat(evaluated,p).rank()) if evaluated else 0;rec.update(GF_polynomial_kernel_dimension=len(free),GF_evaluated_field_syzygy_rank=rho);hist.append(rec);print('GF_FULL_SOURCE_POLYNOMIAL_SYZYGY_PROFILE',degree,len(free),rho,time.monotonic()-st,flush=True);Path('work/4785_full_source_polynomial_syzygy_profile.json').write_text(json.dumps({'status':'GF_DISCOVERY_PROFILE_ONLY_NO_QQ_SOURCE_UPPER','history':hist,'seconds':time.monotonic()-st},indent=2)+'\n')
Path('work/4785_full_source_polynomial_syzygy_profile.json').write_text(json.dumps({'status':'GF_DISCOVERY_PROFILE_ONLY_NO_QQ_SOURCE_UPPER','history':hist,'seconds':time.monotonic()-st},indent=2)+'\n')
