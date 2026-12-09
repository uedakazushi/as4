from pathlib import Path
prefix=Path('work/3227_degree12_curve_modular_rank_diagnostics.py').read_text().split('for number,F in enumerate(factors):')[0]
exec(compile(prefix,'original87_projection_rows','exec'))
diagnostics=json.loads(Path('work/3227_degree12_curve_modular_rank_diagnostics.json').read_text())['results'];support=set(m[:12]for i in selected for m in rows[i].monoms());candidates=[i for i in range(ns)if i not in selected and set(m[:12]for m in rows[i].monoms())<=support];mm=sorted(support);where={m:i for i,m in enumerate(mm)};reports=[];print('GLOBAL_FRAME_STRUCTURAL_CANDIDATES',len(candidates),candidates,flush=True)
for d in diagnostics:
 X,Y=d['point'];sp=list(g);sp[-2]=ctx.constant(X);sp[-1]=ctx.constant(Y);values={}
 for i in selected+candidates:
  p=rows[i].compose(*sp);values[i]={m[:12]:mod(c)for m,c in p.to_dict().items()}
 A=nmod_mat(len(mm),len(selected),prime)
 for j,i in enumerate(selected):
  for m,c in values[i].items():A[where[m],j]=c
 R,rank=A.rref();pc=[];j=0
 for i in range(rank):
  while not R[i,j]:j+=1
  pc.append(j);j+=1
 missing=[i for i in range(len(selected))if i not in pc];restores=[]
 for extra in candidates:
  AA=nmod_mat([[A[i,j]for j in range(len(selected))]+[values[extra].get(mm[i],0)]for i in range(len(mm))],prime);RR,rk=AA.rref()
  if rk==49:restores.append(extra)
 rec={'factor_index':d['factor_index'],'point':d['point'],'old_rank':rank,'old_nonpivot_local_indices':missing,'direct_candidate_source_pool_indices':restores};reports.append(rec);print('DIRECT_ALTERNATIVE_GLOBAL_FRAME',rec,time.monotonic()-start,flush=True)
Path('work/3230_degree12_direct_frame_candidates.json').write_text(json.dumps({'status':'GF_POINT_CANDIDATE_SELECTION_NOT_QQ_COVERAGE_PROOF','structural_candidate_indices':candidates,'results':reports,'seconds':time.monotonic()-start},indent=2)+'\n')
