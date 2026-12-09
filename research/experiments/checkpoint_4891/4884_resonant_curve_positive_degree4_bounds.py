"""Fresh positive minors at the n7 point of G; no GF-zero rank inference."""
from pathlib import Path
import json,time,itertools,functools
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mpoly_ctx,nmod_mat
st=time.monotonic();prime=1009;n=7;family=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));quad=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'));pc=fmpq_mpoly_ctx.get(('x','y','t'));source=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('x','y','t'));ctx=nmod_mpoly_ctx.get(tuple('w'+str(i)for i in range(9)),prime);W=list(ctx.gens());Z=ctx.constant(0)
def qm(c):return int(c.numerator)*pow(int(c.denominator)%prime,-1,prime)%prime
@functools.cache
def parameter(ss):
 return sum(qm(c)*pow(n,int(a+b),prime)for(a,b,t),c in fmpq_mpoly(ss,pc).to_dict().items()if not t)%prime
L=[[parameter(ss)for ss in row]for row in family['linear_rows']];G=[[0]*3 for i in range(12)];G[0][0]=-pow(2,-1,prime)%prime;G[2][0]=n*pow(2,-1,prime)%prime;G[7][0]=pow(4,-1,prime);G[2][1]=3*pow(2,-1,prime)%prime;G[10][2]=1
assert all(sum(L[i][k]*G[k][j]for k in range(12))%prime==int(i==j)for i in range(3)for j in range(3));free=[0,1,3,4,5,6,8,9,11];B=[[(int(i==k)-sum(G[i][a]*L[a][k]for a in range(3)))%prime for k in free]for i in range(12)];assert nmod_mat(B,prime).rank()==9;assert all(not sum(L[i][j]*B[j][k]for j in range(12))%prime for i in range(3)for k in range(9));V=[sum((co*w for co,w in zip(row,W)if co),Z)for row in B];assert V[11]==W[8]
@functools.cache
def vmon(ex):
 if not any(ex):return ctx.constant(1)
 i=next(i for i,e in enumerate(ex)if e);pre=list(ex);pre[i]-=1;return V[i]*vmon(tuple(pre))
Q=[]
for ss in quad['known_six_quadrics']+[a['quadric']for a in quad['records']]+[quad['reflected_quadric']]:
 q=Z
 for ex,c in fmpq_mpoly(ss,source).to_dict().items():
  if ex[14]:continue
  q+=qm(c)*pow(n,int(ex[12]+ex[13]),prime)*vmon(tuple(map(int,ex[:12])))
 Q.append(q)
assert len(Q)==15;C=[[Z]*12 for i in range(12)]
for row,(i,j)in zip(family['global_kernel_numerator'],itertools.combinations(range(12),2)):
 C[i][j]=sum((parameter(ss)*v for ss,v in zip(row,V)if ss!='0'),Z);C[j][i]=-C[i][j]
@functools.cache
def pf(ix):
 if not ix:return ctx.constant(1)
 return sum(((-1 if k%2==0 else 1)*C[ix[0]][ix[k]]*pf(ix[1:k]+ix[k+1:])for k in range(1,len(ix))),Z)
Pf=[pf(ix)for ix in itertools.combinations(range(12),8)];assert len(Pf)==495
print('FRESH_ORIGINAL_Q15_AND_ALL495_PFAFFIANS_READY',time.monotonic()-st,flush=True)
def row_monomials(count,degree):
 out=[]
 for indices in itertools.combinations_with_replacement(range(count),degree):
  e=[0]*count
  for i in indices:e[i]+=1
  out.append(tuple(e))
 return out
def check(count,quadrics,pfaffians,expected):
 current=quadrics[0].context();variables=list(current.gens());pairs=list(itertools.combinations_with_replacement(range(count),2));columns=[q*variables[i]*variables[j]for q in quadrics for i,j in pairs]+pfaffians;mons=row_monomials(count,4);ids={e:i for i,e in enumerate(mons)};rows=[[0]*len(columns)for m in mons]
 for j,col in enumerate(columns):
  for e,c in col.to_dict().items():rows[ids[tuple(map(int,e))]][j]=int(c)
 M=nmod_mat(rows,prime);R,rank=M.rref();assert rank==expected,(count,rank,expected);cols=[next(j for j in range(len(columns))if R[i,j])for i in range(rank)]
 if rank==len(mons):selected_rows=list(range(rank))
 else:
  T,rr=nmod_mat([[row[j]for j in cols]for row in rows],prime).transpose().rref();assert rr==rank;selected_rows=[next(j for j in range(len(mons))if T[i,j])for i in range(rank)]
 determinant=int(nmod_mat([[rows[i][j]for j in cols]for i in selected_rows],prime).det());assert determinant
 return {'variables':count,'all_degree4_rows':len(mons),'all_source_columns':len(columns),'positive_minor_order':rank,'row_indices':selected_rows,'column_indices':cols,'source_Q_multiple_pair_order':pairs,'determinant':determinant,'GF_profile_rank_is_not_used_as_a_characteristic_zero_upper_bound':True}
full=check(9,Q,Pf,471);print('PASS_POSITIVE_ORIGINAL_FULL471_MINOR',full['determinant'],time.monotonic()-st,flush=True)
bc=nmod_mpoly_ctx.get(tuple('w'+str(i)for i in range(8)),prime)
def boundary(q):return bc.from_dict({tuple(map(int,e[:8])):int(c)for e,c in q.to_dict().items()if not e[8]})
bound=check(8,list(map(boundary,Q)),list(map(boundary,Pf)),330);print('PASS_POSITIVE_ORIGINAL_BOUNDARY330_MINOR',bound['determinant'],time.monotonic()-st,flush=True)
report={'status':'PASS_POSITIVE_ORIGINAL_N7_DEGREE4_471_AND_BOUNDARY330_MINORS_FOR_GENERIC_RESONANT_CURVE_BOUNDS','prime':prime,'coefficient_point':[n,n,0],'point_on_G':8*n**3-n**4-70*n*n+8*n**3+343==0,'full_three_linear_projection_verified':True,'free_indices':free,'full_degree4':full,'boundary_degree4':bound,'generic_resonant_curve_affine_candidate_upper24_from_written_argument':True,'closed_candidate_upper24_at_arbitrary_coefficients_not_proved':True,'seconds':time.monotonic()-st};assert report['point_on_G'];Path('work/4884_resonant_curve_positive_degree4_bounds.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
