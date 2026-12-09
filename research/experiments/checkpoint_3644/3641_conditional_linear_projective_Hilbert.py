from pathlib import Path
import json,itertools,time
from flint import nmod_mat,ctx as fc
source=Path('work/3637_bootstrap_linear_numeric.py').read_text();exec(compile(source[:source.index('qmons=list')],'fresh_Q15_L3_at_GF_point','exec'));fc.threads=3;out=[]
for degree in [3,4]:
 vm=[sum((v[j]for j in()),zero)]if False else[]
 for ii in itertools.combinations_with_replacement(range(12),degree):
  ex=[0]*12
  for j in ii:ex[j]+=1
  vm.append(tuple(ex))
 where={m:i for i,m in enumerate(vm)};cols=[]
 for pols,dd in [(L,degree-1),(Q,degree-2)]+([(Pf,degree-4)]if degree>=4 else[]):
  for q in pols:
   for ii in itertools.combinations_with_replacement(range(12),dd):
    mul=ctx.constant(1)
    for j in ii:mul*=v[j]
    cols.append(q*mul)
 A=nmod_mat(len(vm),len(cols),p)
 for j,q in enumerate(cols):
  for m,c in q.to_dict().items():A[where[m],j]=int(c)
 r=A.rank();extra=[]
 for ii in itertools.combinations_with_replacement(range(12),degree-1):
  ex=[0]*12;ex[11]=1
  for j in ii:ex[j]+=1
  extra.append(tuple(ex))
 B=nmod_mat(len(vm),len(cols)+len(extra),p)
 for i in range(A.nrows()):
  for j in range(A.ncols()):B[i,j]=A[i,j]
 for j,m in enumerate(extra):B[where[m],len(cols)+j]=1
 rb=B.rank();rep={'degree':degree,'sources':len(cols),'monomials':len(vm),'rank_ideal':r,'quotient_dimension':len(vm)-r,'rank_after_v11':rb,'quotient_after_v11':len(vm)-rb,'seconds_total':time.monotonic()-st};print(rep,flush=True);out.append(rep)
Path('work/3641_conditional_projective_Hilbert_report.json').write_text(json.dumps({'status':'GF_NONZERO_MINOR_DISCOVERY_FOR_GENERIC_CONDITIONAL_BOUND','prime':p,'point':point,'records':out},indent=2)+'\n')
