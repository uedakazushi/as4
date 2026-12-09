"""Exact original-Pfaffian identities for eight new necessary quadrics and rank15."""
from pathlib import Path
import json,hashlib,itertools,functools,time,sys
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx,fmpq_mat
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from scalar_quarter_fixed_projection_kernel import PAIRS
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics';st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for key in ['family_input','parent_four_input','parent_six_input','parent_six_proof']:assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
D=json.loads((ROOT/inp['family_input']).read_text());K=json.loads((ROOT/inp['parent_four_input']).read_text());J=json.loads((ROOT/inp['parent_six_input']).read_text());known=[K['records'][j]['quadric']for j in K['independent_record_indices']]+J['new_quadrics'];assert known==inp['known_six_quadrics']
ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'),ordering='lex');g=ctx.gens();v=g[:12];x,y,t=g[12:];zero=ctx.constant(0);C=[[zero for _ in range(12)]for _ in range(12)]
for row,(i,j)in enumerate(PAIRS):C[i][j]=sum((fmpq_mpoly(co,ctx)*v[k]for k,co in enumerate(D['global_kernel_numerator'][row])if co!='0'),zero);C[j][i]=-C[i][j]
@functools.cache
def pf(ix):
 if not ix:return ctx.constant(1)
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
P=pf(tuple(range(6)));pfsets=list(itertools.combinations(range(12),8));allq=[fmpq_mpoly(s,ctx)for s in known];counts=[];terms=[];degrees=[]
for rec in inp['records']:
 q=fmpq_mpoly(rec['quadric'],ctx);assert all(sum(m[:12])==2 for m in q.monoms());total=P*q
 for w in rec['source_weights']:
  raw=w['raw_source_key'];pi,j=divmod(raw,12);a,b,c=w['parameter_monomial'];assert 0<=raw<5940 and min(a,b,c)>=0 and a+b+c<=1;total+=fmpq(w['coefficient'])*x**a*y**b*t**c*v[j]*pf(pfsets[pi])
 assert not total;allq.append(q);counts.append(len(rec['source_weights']));terms.append(len(q));degrees.append(max(sum(m[12:])for m in q.monoms()))
assert len(allq)==14 and sum(counts)==inp['new_identity_source_terms']==3085 and max(degrees)<=4
# One further globally necessary quadric is the reflection of node6.
Tv=[sum((fmpq_mpoly(c,ctx)*v[k]for k,c in enumerate(row)if c!='0'),zero)for row in J['reflection_T']]
ref=allq[inp['reflected_source_index']].compose(*Tv,y,x,t);assert str(ref)==inp['reflected_quadric'];assert ref.compose(*Tv,y,x,t)==allq[inp['reflected_source_index']];allq.append(ref);assert len(allq)==15
qmons=list(itertools.combinations_with_replacement(range(12),2));rows=[]
for q in allq:
 dic=q.compose(*v,*(ctx.constant(a)for a in inp['independence_test_point'])).to_dict();rows.append([dic.get(tuple(int(k==a)+int(k==b)for k in range(12))+(0,0,0),fmpq(0))for a,b in qmons])
assert fmpq_mat(rows).rank()==15
# The parameter-degree cap is an exact bound on this coefficient-linear ansatz.
pdeg=max(sum(m[12:])for m in P.monoms());phidegrees=[max((sum(m[12:])for m in pf(ix).monoms()),default=-1)for ix in pfsets];assert pdeg==inp['principal_Pf_parameter_degree']==2 and max(phidegrees)==inp['full495_parameter_degree_maximum']==7
assert max(phidegrees)+1-pdeg==inp['complete_quadric_degree_bound_for_this_ansatz']==6
report={'status':'PASS_FIFTEEN_ORIGINAL_FIRST_FORM_NECESSARY_QUADRICS_ALL_QQ_AND_REFLECTION','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','new_original_QQ_identities':8,'new_identity_source_counts':counts,'total_new_source_terms':sum(counts),'new_quadric_term_counts':terms,'new_quadric_parameter_degrees':list(map(int,degrees)),'exact_QQ_independence_rank':15,'additional_global_reflection_quadric_terms':len(ref),'reflection_involution':True,'all495_original_Pf_parameter_degree_max':int(max(phidegrees)),'principal_Pf_parameter_degree':int(pdeg),'quadric_degree_cap_for_coefficient_linear_witnesses_only':6,'limitations':['Necessary equations only; no ambient candidate exhaustion, AS sufficiency or full closed-parameter classification.','The degree cap6 concerns coefficient-linear original-Pfaffian witnesses only, not arbitrary necessary equations.','Global AS4 classification, independent audit and novelty remain open.'],'seconds':time.monotonic()-st}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
