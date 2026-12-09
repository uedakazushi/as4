from pathlib import Path
import json,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics';old='scalar_quarter_two_point_balanced_nondeg_form_I_four_necessary_quadrics';iso='scalar_quarter_two_point_balanced_nondeg_form_I_generic_family_isomorphism';R=json.load(open('work/3555_reflected_quadric_report.json'))
d={'schema_version':1,'scope':'For every closed parameter and every vector in the literal global N image, rankC<=6 and P!=0 imply six explicit quadrics. Generic independence only, no ambient exhaustion or AS sufficiency.','parent_input':'research_inputs/'+old+'.json','parent_proof':'research/proofs/'+old.upper()+'.tex','isomorphism_input':'research_inputs/'+iso+'.json','isomorphism_proof':'research/proofs/'+iso.upper()+'.tex','reflection_T':R['reflection_T'],'new_reflected_indices':[0,2],'new_quadrics':[R['reflected'][i]for i in [0,2]],'all_reflected_quadrics':R['reflected'],'independence_test_point':[2,3,7],'generic_independent_count':6}
for k in ['parent_input','parent_proof','isomorphism_input','isomorphism_proof']:d[k+'_sha256']=hashlib.sha256(Path(d[k]).read_bytes()).hexdigest()
Path('research_inputs/'+slug+'.json').write_text(json.dumps(d,indent=2)+'\n')
s=Path('code/verify_'+iso+'.py').read_text().split('# The projective reflection denominator')[0]
s=s.replace("SLUG='"+iso+"'","SLUG='"+slug+"'")
a=s.index("for key in ['family_input'");b=s.index("B=[[zero",a)
s=s[:a]+'''for key in ['parent_input','parent_proof','isomorphism_input','isomorphism_proof']:assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
parent=json.loads((ROOT/inp['parent_input']).read_text());iso=json.loads((ROOT/inp['isomorphism_input']).read_text());D=json.loads((ROOT/iso['family_input']).read_text());ctx=fmpq_mpoly_ctx.get(('x','y','t'),ordering='lex');x,y,t=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1);half=fmpq(1,2);N=[[fmpq_mpoly(c,ctx)for c in row]for row in D['global_kernel_numerator']]
'''+s[b:]
s=s.replace("perm=inp['reflection_generator_permutation']","perm=iso['reflection_generator_permutation']")
s+='''
assert [[str(c)for c in row]for row in T]==inp['reflection_T']
qc=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'),ordering='lex');g=qc.gens();v=g[:12];xx,yy,tt=g[12:];z=qc.constant(0)
Tv=[sum((fmpq_mpoly(str(c),qc)*v[k]for k,c in enumerate(row)if c),z)for row in T]
orig=[fmpq_mpoly(parent['records'][j]['quadric'],qc)for j in parent['independent_record_indices']];ref=[q.compose(*Tv,yy,xx,tt)for q in orig]
assert [str(q)for q in ref]==inp['all_reflected_quadrics']
assert [str(ref[j])for j in inp['new_reflected_indices']]==inp['new_quadrics']
assert all(q.compose(*Tv,yy,xx,tt)==r for q,r in zip(ref,orig))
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
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2,default=int)+'\\n');print(report,flush=True)
'''
Path('code/verify_'+slug+'.py').write_text(s)
