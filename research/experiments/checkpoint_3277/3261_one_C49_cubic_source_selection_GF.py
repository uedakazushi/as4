from pathlib import Path
prefix=Path('work/3251_exception_point_C49_GF.py').read_text().split('ds=')[0]
exec(compile(prefix,'C49_native_sources_discovery','exec'))
base_sources=[p for ix,p in nn['sources']]+[C*g[j]for C in C49[:16]+[cubics[-1]]for j in range(12)]+Q13
all_sources=base_sources+[C*g[j]for C in C49[16:]for j in range(12)];ds=[specialized(p)for p in all_sources+targets];mons=sorted(set(m for dd in ds for m in dd));where={m:i for i,m in enumerate(mons)};nc=len(base_sources);A=nmod_mat([[ds[j].get(m,0)for j in range(nc)]for m in mons],prime);B=nmod_mat([[ds[len(all_sources)+j].get(m,0)for j in range(5)]for m in mons],prime)
# Project all extra columns and targets onto the complement of the base frame
R,rank=A.rref();cols=[];j=0
for i in range(rank):
 while not R[i,j]:j+=1
 cols.append(j);j+=1
T,r2=A.transpose().rref();assert r2==rank;pr=[];j=0
for i in range(rank):
 while not T[i,j]:j+=1
 pr.append(j);j+=1
extra_ds=ds[nc:];M=nmod_mat([[A[i,j]for j in cols]for i in pr],prime);NB=nmod_mat([[dd.get(mons[i],0)for dd in extra_ds]for i in pr],prime);sol=M.solve(NB);prod=nmod_mat([[A[i,j]for j in cols]for i in range(len(mons))],prime)*sol;res=nmod_mat([[extra_ds[j].get(m,0)-prod[i,j]for j in range(len(extra_ds))]for i,m in enumerate(mons)],prime);active=[i for i in range(len(mons))if any(res[i,j]for j in range(len(extra_ds)))];res=nmod_mat([[res[i,j]for j in range(len(extra_ds))]for i in active],prime);results=[];print('C49_BASE_SOURCE_RANK_AND_RESIDUAL_SHAPE',rank,res.nrows(),res.ncols(),flush=True)
for k in range(33):
 C=nmod_mat([[res[i,12*k+j]for j in range(12)]for i in range(res.nrows())],prime);r=C.rank();flags=[]
 for j in range(5):
  Z=nmod_mat([[C[i,h]for h in range(12)]+[res[i,33*12+j]]for i in range(res.nrows())],prime);flags.append(Z.rank()==r)
 if any(flags):print('SINGLE_C49_BLOCK_TARGET_MEMBERSHIP',k+16,'rank_add',r,'flags',flags,time.monotonic()-start,flush=True)
 results.append({'C49_index':k+16,'rank_add':r,'individual_five_target_membership':flags})
Path('work/3261_one_C49_cubic_source_selection_GF.json').write_text(json.dumps({'status':'GF_SOURCE_SELECTION_NOT_QQ_PROOF','point':point,'base_source_rank':rank,'results':results,'seconds':time.monotonic()-start},indent=2)+'\n')
