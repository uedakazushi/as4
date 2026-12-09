from pathlib import Path
import json,itertools,time
from flint import nmod_mpoly_ctx,nmod_mpoly,nmod_mat,ctx as fc
st=time.monotonic();s=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.py').read_text().split("report={'status'")[0].replace('ROOT=Path(__file__).resolve().parents[1]','ROOT=Path.cwd()');exec(compile(s,'freshsixQQ','exec'));p=1009;nc=nmod_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'),p,ordering='lex');ng=nc.gens();R=[nmod_mpoly(str(q),nc).compose(*ng[:12],nc.constant(2),nc.constant(3),nc.constant(7))for q in six];PP=nmod_mpoly(str(P),nc).compose(*ng[:12],nc.constant(2),nc.constant(3),nc.constant(7));fc.threads=2
out=[]
for targetdegree in [1,2]:
 degree=3+targetdegree;mons=[]
 for ix in itertools.combinations_with_replacement(range(12),degree):
  m=[0]*15
  for j in ix:m[j]+=1
  mons.append(tuple(m))
 where={m:i for i,m in enumerate(mons)};mul=list(itertools.combinations_with_replacement(range(12),degree-2));tar=list(itertools.combinations_with_replacement(range(12),targetdegree));ns=len(mul)*6;A=nmod_mat(len(mons),ns+len(tar),p)
 for i,q in enumerate(R):
  for m,c in q.to_dict().items():
   for j,ix in enumerate(mul):
    mm=list(m)
    for a in ix:mm[a]+=1
    A[where[tuple(mm)],i*len(mul)+j]=int(c)
 for j,ix in enumerate(tar):
  for m,c in PP.to_dict().items():
   mm=list(m)
   for a in ix:mm[a]+=1
   A[where[tuple(mm)],ns+j]=int(c)
 RR,rank=A.rref();piv={};c=0
 for i in range(rank):
  while not RR[i,c]:c+=1
  piv[c]=i;c+=1
 srank=sum(j<ns for j in piv);K=[]
 for j in range(len(tar)):
  if ns+j in piv:continue
  row=[0]*len(tar);row[j]=1
  for col,r in piv.items():
   if col>=ns:row[col-ns]=(-int(RR[r,ns+j]))%p
  K.append(row)
 out.append({'target_degree':targetdegree,'shape':[A.nrows(),A.ncols()],'source_rank':srank,'augmented_rank':rank,'kernel_dimension':len(K),'target_kernel':K});print('SIX_QUADRIC_P_COLON',targetdegree,'KERNEL',len(K),'SECONDS',time.monotonic()-st,flush=True)
Path('work/3561_six_quadric_P_colon_report.json').write_text(json.dumps({'status':'GF_POINT_ONLY','prime':p,'point':[2,3,7],'records':out,'seconds':time.monotonic()-st},indent=2)+'\n')
