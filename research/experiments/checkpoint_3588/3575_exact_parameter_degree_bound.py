from pathlib import Path
import json,itertools,functools,time,sys
from flint import fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,'code');from scalar_quarter_fixed_projection_kernel import PAIRS
st=time.monotonic();D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'),ordering='lex');g=ctx.gens();z=ctx.constant(0);C=[[z for _ in range(12)]for _ in range(12)]
for row,(i,j)in enumerate(PAIRS):C[i][j]=sum((fmpq_mpoly(co,ctx)*g[k]for k,co in enumerate(D['global_kernel_numerator'][row])if co!='0'),z);C[j][i]=-C[i][j]
@functools.cache
def pf(ix):
 if not ix:return ctx.constant(1)
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),z)
P=pf(tuple(range(6)));pdeg=max(sum(m[12:])for m in P.monoms());degrees=[]
for ix in itertools.combinations(range(12),8):q=pf(ix);degrees.append(max((sum(m[12:])for m in q.monoms()),default=-1))
report={'status':'EXACT_QQ_PARAMETER_DEGREE_BOUND','principal_Pf_parameter_degree':pdeg,'all495_Pf_parameter_degrees':list(map(int,degrees)),'max_source_Pf_parameter_degree':int(max(degrees)),'source_coefficient_degree_bound':1,'necessary_quadric_degree_bound_for_THIS_ANSATZ':int(max(degrees)+1-pdeg),'reason':'deg_param(P*Q)=deg_param(P)+deg_param(Q), whereas any sum of sourcePf*v with parameterlinear coefficients has degree at most maxdegPhi+1. Polynomial domain, no cancellation of a product leading homogeneous form. This only bounds identities in this coefficient ansatz, not all necessary equations.','seconds':time.monotonic()-st};Path('work/3575_parameter_degree_bound_report.json').write_text(json.dumps(report,indent=2,default=int)+'\n');print({k:v for k,v in report.items()if not isinstance(v,list)},flush=True)
