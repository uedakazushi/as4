"""Exact normalizer action and complete orbit criterion for the constructed family."""
from pathlib import Path
import hashlib,itertools,json,os,re,shutil,subprocess,sys,time
from flint import fmpq,fmpq_mat,fmpq_mpoly,fmpq_mpoly_ctx
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from scalar_quarter_fixed_projection_kernel import PAIRS
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics'
st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for key in ['parent_input','parent_proof','isomorphism_input','isomorphism_proof']:assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
parent=json.loads((ROOT/inp['parent_input']).read_text());iso=json.loads((ROOT/inp['isomorphism_input']).read_text());D=json.loads((ROOT/iso['family_input']).read_text());ctx=fmpq_mpoly_ctx.get(('x','y','t'),ordering='lex');x,y,t=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1);half=fmpq(1,2);N=[[fmpq_mpoly(c,ctx)for c in row]for row in D['global_kernel_numerator']]
B=[[zero for _ in range(12)]for _ in range(12)]
for source,target,scale in [(0,3,1),(1,1,1),(2,4,-1),(3,0,1),(4,2,-1),(5,5,1),(6,11,-1),(7,10,-1),(8,8,-1),(9,9,-1),(10,7,-1),(11,6,-1)]:B[target][source]=ctx.constant(scale)
B[4][5]=x;B[2][5]=y
# Verify this matrix on the actual sixteen tensor-square components.
frame=[[(1,one*half),(4,one*half)],[(3,one*half),(12,one*half)],[(7,one*half),(13,one*half),(0,-one)],[(11,one*half),(14,one*half)],[(15,one),(2,-one*half),(8,-one*half)],[(5,one),(10,one),(0,x),(2,y*half),(8,y*half),(6,t*half),(9,t*half)]]
for i,j in [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]:frame.append([(4*i+j,one),(4*j+i,-one)])
F=[[zero for _ in range(12)]for _ in range(16)]
for j,row in enumerate(frame):
 for i,c in row:F[i][j]+=c
perm=iso['reflection_generator_permutation']
for i in range(16):
 for j in range(12):assert F[4*perm[i//4]+perm[i%4]][j]==sum((F[i][k].compose(y,x,t)*B[k][j]for k in range(12)),zero)
transformed=[]
for col in range(12):
 C=[[zero for _ in range(12)]for _ in range(12)]
 for row,(i,j)in enumerate(PAIRS):C[i][j]=N[row][col];C[j][i]=-C[i][j]
 CC=[[sum((B[i][k]*C[k][l]*B[j][l]for k in range(12)for l in range(12)if B[i][k]and B[j][l]and C[k][l]),zero)for j in range(12)]for i in range(12)];transformed.append([CC[i][j]for i,j in PAIRS])
T=[[transformed[col][row]for col in range(12)]for row in D['compact_free_rows']];NT=[[c.compose(y,x,t)for c in row]for row in N]
assert all(sum((NT[row][j]*T[j][col]for j in range(12)),zero)==transformed[col][row]for row in range(66)for col in range(12))
assert all(sum((T[i][k].compose(y,x,t)*T[k][j]for k in range(12)),zero)==(one if i==j else zero)for i in range(12)for j in range(12))
fw=[5,1,0,3,2,4,5,2,1,1,0,3];vc=[(fw[PAIRS[i][0]]+fw[PAIRS[i][1]])%6 for i in D['compact_free_rows']]
for row,(i,j)in enumerate(PAIRS):
 for col in range(12):
  for(a,b,c),co in N[row][col].to_dict().items():assert(fw[i]+fw[j]-vc[col]-2*a-4*b-3*c)%6==0
assert(vc[4]-vc[11])%6==0 and(vc[5]-vc[11])%6==1
qc=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'),ordering='lex')
for q,w in zip(D['quadrics'],[2,0]):assert all((b+4*c+4*d+3*e-w)%6==0 for a,b,c,d,e in fmpq_mpoly(q,qc).monoms())
gw=[0,5,2,1];assert all((gw[perm[i]]+gw[i]-1)%6==0 for i in range(4))

assert [[str(c)for c in row]for row in T]==inp['reflection_T']
qc=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'),ordering='lex');g=qc.gens();v=g[:12];xx,yy,tt=g[12:];z=qc.constant(0)
Tv=[sum((fmpq_mpoly(str(c),qc)*v[k]for k,c in enumerate(row)if c),z)for row in T]
orig=[fmpq_mpoly(parent['records'][j]['quadric'],qc)for j in parent['independent_record_indices']];ref=[q.compose(*Tv,yy,xx,tt)for q in orig]
assert [str(q)for q in ref]==inp['all_reflected_quadrics']
assert [str(ref[j])for j in inp['new_reflected_indices']]==inp['new_quadrics']
assert all(q.compose(*Tv,yy,xx,tt)==r for q,r in zip(ref,orig))
assert ref[1]==orig[3] and ref[3]==orig[1]
C=[[z for j in range(6)]for i in range(6)]
for row,(i,j)in enumerate(PAIRS):
 if j<6:C[i][j]=sum((fmpq_mpoly(str(c),qc)*v[k]for k,c in enumerate(N[row])if c),z);C[j][i]=-C[i][j]
@__import__('functools').cache
def pf(ix):
 if not ix:return qc.constant(1)
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),z)
P=pf(tuple(range(6)));assert P and P.compose(*Tv,yy,xx,tt)==P
six=orig+[ref[j]for j in inp['new_reflected_indices']];qmons=list(itertools.combinations_with_replacement(range(12),2));rows=[]
for q in six:
 dic=q.compose(*v,*(qc.constant(a)for a in inp['independence_test_point'])).to_dict();rows.append([dic.get(tuple(int(k==a)+int(k==b)for k in range(12))+(0,0,0),fmpq(0))for a,b in qmons])
assert fmpq_mat(rows).rank()==6
report={'status':'PASS_SIX_ORIGINAL_FIRST_FORM_NECESSARY_QUADRICS_BY_GLOBAL_REFLECTION','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','actual_frame_components':192,'global_kernel_congruence_components':792,'global_involution_components':144,'principal_Pf_invariant_all_coefficients':True,'reflected_quadric_involution_all_coefficients':4,'independence_exact_QQ_rank':6,'P_terms':len(P),'new_quadric_terms':[len(ref[j])for j in inp['new_reflected_indices']],'new_quadric_parameter_degree':[max(sum(m[12:])for m in ref[j].monoms())for j in inp['new_reflected_indices']],'limitations':['Necessity only; ambient exhaustion, AS sufficiency, full closed-parameter classification remain open.','Global AS4 classification, independent audit and novelty remain open.'],'seconds':time.monotonic()-st}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2,default=int)+'\n');print(report,flush=True)
