from pathlib import Path
import itertools,json,time,sys
from flint import nmod_mpoly_ctx,nmod_mat
st0=time.monotonic();degree=int(sys.argv[1])if len(sys.argv)>1 else 4
src=Path('work/4209_xy_one_GF_candidate_geometry.py').read_text().split('for name,chart',1)[0];exec(compile(src,'fresh_xy_one_GF_Macaulay_source','exec'));ctx9=nmod_mpoly_ctx.get(tuple('u'+str(j)for j in range(8))+('zz',),p);uu=list(ctx9.gens()[:8]);zz=ctx9.gens()[8];one=ctx9.constant(1);Z=ctx9.constant(0)
def sub(q):
 dd={}
 for e,c in q.to_dict().items():
  m=tuple(e[:8])+(0,);dd[m]=(dd.get(m,0)+int(c))%p
 return ctx9.from_dict(dd)
polys=[sub(q)for q in Q+Pf]+[zz*sub(P)-1]
def mons_upto(d):
 out=[]
 for k in range(d+1):
  for inds in itertools.combinations_with_replacement(range(9),k):
   e=[0]*9
   for i in inds:e[i]+=1
   out.append(tuple(e))
 return out
mons=mons_upto(degree);mi={m:i for i,m in enumerate(mons)};basis=[(0,0,0,0,0,0,1,1,0)]+[tuple(1 if j==i else 0 for j in range(9))for i in [7,6,5,4,3,0]]+[(0,)*9];assert len(basis)==8
M=nmod_mat(len(mons),0,p);columns=[];meta=[]
# Build sparse columns first and use the dense native nmod matrix only once.
for key,q in enumerate(polys):
 if not q:continue
 qd=q.to_dict();d=max(sum(e)for e in qd)
 for m in mons_upto(degree-d):
  dd={mi[tuple(a+b for a,b in zip(e,m))]:int(c)for e,c in qd.items()};columns.append(dd);meta.append([key,list(m)])

N=len(mons);targets=sorted({tuple(e[j]+int(j==i)for j in range(9))for e in basis for i in range(9)}-set(basis));A=nmod_mat([[col.get(i,0)for col in columns]+[int(mons[i]==b)for b in basis]for i in range(N)],p);rank=A.rank();Aug=nmod_mat([[col.get(i,0)for col in columns]+[int(mons[i]==b)for b in basis]+[int(mons[i]==b)for b in targets]for i in range(N)],p);arank=Aug.rank();r={'status':'GF_BORDER_MEMBERSHIP_PROPOSAL_ONLY','degree':degree,'prime':p,'point':point,'rows':N,'source_columns':len(columns),'basis_exponents':basis,'border_targets':targets,'source_plus_basis_rank':rank,'with_border_rank':arank,'all_border_GF_members':rank==arank,'seconds':time.monotonic()-st0};Path('work/4234_xy_one_GF_border_D'+str(degree)+'.json').write_text(json.dumps(r,indent=2)+'\n');print('GF_XY_ONE_BORDER_MEMBERSHIP',r,flush=True)
