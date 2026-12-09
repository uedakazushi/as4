from pathlib import Path
import json,time,itertools,functools,sys
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx,nmod_mpoly,nmod_mpoly_ctx,nmod_mat
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import PAIRS
p=1009;at=tuple(map(int,sys.argv[1:4]))if len(sys.argv)>=4 else(2,3,7);st=time.monotonic();D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));pc=fmpq_mpoly_ctx.get(('x','y','t'),ordering='lex');ctx=nmod_mpoly_ctx.get(tuple('v'+str(j)for j in range(12)),p,ordering='lex');v=ctx.gens();zero=ctx.constant(0)
def ev(s):
 q=fmpq_mpoly(s,pc);return sum(int(c.numerator)*pow(int(c.denominator),-1,p)*pow(at[0],m[0],p)*pow(at[1],m[1],p)*pow(at[2],m[2],p)for m,c in q.to_dict().items())%p
C=[[zero for j in range(12)]for i in range(12)]
for row,(i,j)in enumerate(PAIRS):C[i][j]=sum((ev(c)*v[k]for k,c in enumerate(D['global_kernel_numerator'][row])if c!='0'),zero);C[j][i]=-C[i][j]
@functools.cache
def pf(ix):
 if not ix:return ctx.constant(1)
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
pfs=[pf(ix)for ix in itertools.combinations(range(12),8)];P=pf(tuple(range(6)));targets=[P*vj for vj in v];monoms=sorted(set(m for q in pfs+targets for m in q.monoms()));where={m:i for i,m in enumerate(monoms)};A=nmod_mat(len(monoms),len(pfs)+len(targets),p)
for j,q in enumerate(pfs+targets):
 for m,c in q.to_dict().items():A[where[m],j]=int(c)
r0=nmod_mat([[int(A[i,j])for j in range(495)]for i in range(A.nrows())],p).rank();r1=A.rank();Ls=[sum((ev(c)*v[k]for k,c in enumerate(row)),zero)for row in D['linear_rows']]
for j,L in enumerate(Ls):
 td=(P*L).to_dict()
 B=nmod_mat([[int(A[i,k])for k in range(495)]+[int(td.get(monoms[i],0))]for i in range(A.nrows())],p);print('TARGET_PL_RANK',j,B.rank(),'SOURCE_RANK',r0,flush=True)
report={'status':'GF_ORIGINAL_PF_LINEAR_NECESSITY_DISCOVERY_NOT_QQ_PROOF','prime':p,'parameter_point':at,'quartic_monomials':len(monoms),'source_pf_rank':r0,'rank_with_all_P_linear_targets':r1,'necessary_linear_space_dimension_if_rank_exact':12-(r1-r0),'seconds':time.monotonic()-st};Path('work/3513_original_Pf_linear_probe_'+ '_'.join(map(str,at))+'.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
