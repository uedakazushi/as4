from pathlib import Path
import json,time,itertools,functools
from flint import nmod_mpoly_ctx,nmod_mat
src=next(Path('work').glob('4044*.py')).read_text();src=src.split('source=[')[0];exec(compile(src,'fresh_global_twoL_GF','exec'));st0=time.monotonic();rawC=CC;rawQ=Q;rawL=L;oldctx=ctx;free=[j for j in range(12)if j not in[0,10]];ctx=nmod_mpoly_ctx.get(tuple('w'+str(j)for j in range(10)),p);w=list(ctx.gens());Z=ctx.constant(0);O=ctx.constant(1)
def linco(poly,k):return int(poly.to_dict().get(tuple(int(j==k)for j in range(12)),0))
sub=[Z]*12
for j,k in enumerate(free):sub[k]=w[j]
sub[0]=-sum((linco(rawL[0],j)*sub[j]for j in range(12)if j!=0),Z)*pow(linco(rawL[0],0),-1,p);sub[10]=-sum((linco(rawL[2],j)*sub[j]for j in range(12)if j!=10),Z)*pow(linco(rawL[2],10),-1,p);assert not rawL[0].compose(*sub)and not rawL[2].compose(*sub)
C=[[q.compose(*sub)for q in row]for row in rawC];Q=[q.compose(*sub)for q in rawQ]
@functools.cache
def pfn(ix):
 if not ix:return O
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pfn(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),Z)
Pf=[pfn(ix)for ix in itertools.combinations(range(12),8)];source=[q*w[i]*w[j]for q in Q for i in range(10)for j in range(i,10)]+Pf
def mons(d,inds):
 out=[]
 for ss in itertools.combinations_with_replacement(inds,d):
  ex=[0]*10
  for i in ss:ex[i]+=1
  out.append(tuple(ex))
 return out
mm=mons(4,range(10));dd=[q.to_dict()for q in source];M=nmod_mat([[int(d.get(m,0))for d in dd]for m in mm],p);rk=M.rank();print('TWO_L_GF_UPPER_M4',len(mm),rk,'QUOT',len(mm)-rk,flush=True)
bsub=w[:];bsub[9]=-w[1];bd=[q.compose(*bsub).to_dict()for q in source];bm=mons(4,range(9));B=nmod_mat([[int(d.get(m,0))for d in bd]for m in bm],p);brk=B.rank();print('TWO_L_GF_BOUNDARY_v2plusv11',len(bm),brk,flush=True)
base=[0]*10;base[1]=1;J=[]
for q in Q:
 row=[]
 for i in range(10):
  if i==1:continue
  value=0
  for ex,c in q.to_dict().items():
   if not ex[i]:continue
   ee=list(ex);ee[i]-=1
   if all(not e or j==1 for j,e in enumerate(ee)):value+=int(c)*int(ex[i])
  row.append(value%p)
 J.append(row)
jr=nmod_mat(J,p).rank();pureC=[[sum(int(c)for ex,c in q.to_dict().items()if ex[1]==1) %p for q in row]for row in C];cr=nmod_mat(pureC,p).rank();print('PURE_V2_GF_C_RANK',cr,'TANGENT_JAC_RANK',jr,'FAT_LENGTH',1+9-jr,flush=True)
r={'scope':'GFproposals only, noQQrankzero proof','point':point,'prime':p,'M4_rows':len(mm),'M4_rank':int(rk),'M4_quotient_bound_proposal':len(mm)-int(rk),'boundary_rows':len(bm),'boundary_rank':int(brk),'pure_v2_C_rank':int(cr),'tangent_Q_Jacobian_rank':int(jr),'first_order_Pzero_fat_length_proposal':1+9-int(jr),'known_AS_and_old_Pzero_and_fat_total_proposal':24+1+9-int(jr),'seconds':time.monotonic()-st0};Path('work/4171_two_L_upper_and_fatpoint_probe.json').write_text(json.dumps(r,indent=2)+'\n');print(r,flush=True)
