from pathlib import Path
import json,time,itertools,functools,sys
from flint import nmod_mat,nmod_mpoly,nmod_mpoly_ctx,ctx as flint_context
source=Path('work/3513_first_form_original_Pf_linear_necessity_probe.py').read_text();exec(compile(source[:source.index('targets=[P*vj')],'fresh_original_pf_at_point','exec'));flint_context.threads=4
full=nmod_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'),p,ordering='lex');sub=list(v)+[ctx.constant(c)for c in at];R=[]
for w,j in [(0,0),(3,0),(4,0),(5,0)]:
 d=json.load(open('work/3546_exact_QQ_quadric_weight'+str(w)+'.json'));R.append(nmod_mpoly(d['records'][j]['quadric'],full).compose(*sub))
monoms=[]
for ix in itertools.combinations_with_replacement(range(12),5):
 m=[0]*12
 for j in ix:m[j]+=1
 monoms.append(tuple(m))
where={m:i for i,m in enumerate(monoms)};cubic=[]
for ix in itertools.combinations_with_replacement(range(12),3):
 m=[0]*12
 for j in ix:m[j]+=1
 cubic.append(tuple(m))
A=nmod_mat(len(monoms),5940+len(R)*len(cubic),p)
for i,q in enumerate(pfs):
 for m,c in q.to_dict().items():
  for j in range(12):mm=list(m);mm[j]+=1;A[where[tuple(mm)],12*i+j]=int(c)
for i,q in enumerate(R):
 for m,c in q.to_dict().items():
  for j,mm in enumerate(cubic):A[where[tuple(a+b for a,b in zip(m,mm))],5940+i*len(cubic)+j]=int(c)
print('AUGMENTED_DEGREE5_READY',A.nrows(),A.ncols(),time.monotonic()-st,flush=True);r=A.rank();report={'status':'GF_SPECIALIZATION_RANK_AFTER_FOUR_EXACT_NECESSARY_QUADRICS','prime':p,'parameter_point':at,'shape':[A.nrows(),A.ncols()],'rank':r,'degree5_quotient_dimension':A.nrows()-r,'seconds':time.monotonic()-st};Path('work/3547_augmented_degree5_rank_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
