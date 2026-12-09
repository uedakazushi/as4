"""All-coefficient QQ identities for four necessary first-form quadrics."""
from pathlib import Path
import functools,hashlib,itertools,json,sys,time
from flint import fmpq,fmpq_mat,fmpq_mpoly,fmpq_mpoly_ctx
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from scalar_quarter_fixed_projection_kernel import PAIRS
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_four_necessary_quadrics';st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');d=json.loads(ip.read_text());parent=ROOT/d['family_input'];assert hashlib.sha256(parent.read_bytes()).hexdigest()==d['family_input_sha256'];model=json.loads(parent.read_text())
ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'),ordering='lex');g=ctx.gens();v=g[:12];x,y,t=g[12:];zero=ctx.constant(0);one=ctx.constant(1);N=[[fmpq_mpoly(c,ctx)for c in row]for row in model['global_kernel_numerator']];free=model['compact_free_rows'];assert all(N[free[i]][j]==(one if i==j else zero)for i in range(12)for j in range(12));C=[[zero for _ in range(12)]for _ in range(12)]
for row,(i,j)in enumerate(PAIRS):C[i][j]=sum((N[row][k]*v[k]for k in range(12)),zero);C[j][i]=-C[i][j]
@functools.cache
def pf(ix):
 if not ix:return one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
P=pf(tuple(range(6)));assert P;subsets=list(itertools.combinations(range(12),8));shifts=[one,x,y,t];Q=[];counts=[]
for j,r in enumerate(d['records']):
 q=fmpq_mpoly(r['quadric'],ctx);assert q and all(sum(m[:12])==2 and sum(m[12:])<=2 for m in q.monoms());total=P*q
 for item in r['source_weights']:
  pfid,k=divmod(item['raw_source_key'],12);shift=item['parameter_shift'];assert 0<=pfid<495 and 0<=k<12 and 0<=shift<4;total+=fmpq(item['coefficient'])*shifts[shift]*v[k]*pf(subsets[pfid])
 assert not total,('ORIGINAL_QQ_IDENTITY_FAILURE',j);Q.append(q);counts.append(len(r['source_weights']));print('PASS_ALL_COEFFICIENTS_ORIGINAL_QQ_PF_IDENTITY',j+1,counts[-1],time.monotonic()-st,flush=True)
assert Q[1]==4*Q[0]-3*t*Q[2];indices=d['independent_record_indices'];mons=list(itertools.combinations_with_replacement(range(12),2));keys=[]
for a,b in mons:
 m=[0]*12;m[a]+=1;m[b]+=1;keys.append(tuple(m))
where={m:i for i,m in enumerate(keys)};M=fmpq_mat(78,4)
for j,k in enumerate(indices):
 for m,c in Q[k].to_dict().items():M[where[m[:12]],j]+=c*2**int(m[12])*3**int(m[13])*7**int(m[14])
assert M.rank()==4
report={'status':'PASS_FOUR_ORIGINAL_FIRST_FORM_QUADRATIC_NECESSARY_EQUATIONS_ALL_QQ_IDENTITIES','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':d['scope'],'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','original_rank_condition':'rank(C)<=6 and Pf(C[0:6,0:6]) nonzero','raw_Pfaffian_family_size':495,'identities_verified':5,'source_summand_counts':counts,'all_original_QQ_polynomial_coefficients_zero':True,'all_witness_parameter_degrees_at_most':1,'all_target_quadric_parameter_degrees_at_most':2,'generic_independent_quadrics':4,'independence_exact_QQ_specialization':[2,3,7],'independent_record_indices':indices,'auxiliary_relation_verified':True,'limitations':['Necessary equations only; candidate exhaustion and AS sufficiency are not asserted.','Global AS4 classification, independent audit and novelty remain open.'],'seconds':time.monotonic()-st};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],time.monotonic()-st,flush=True)
