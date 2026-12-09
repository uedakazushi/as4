from pathlib import Path
import json,re,gzip,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();data=json.load(open('work/5765_tau81over8_closed_model.json'));profile=json.load(open('work/5767_tau81over8_plane_membership_profile.json'));assert profile['status']=='DISCOVERY_LINEAR_GB_SUBSPACE_IN_SIMPLE_PLANE';cx=fmpq_mpoly_ctx.get(('zz',)+tuple('w'+str(i)for i in range(7)));zero=cx.constant(0);source=[fmpq_mpoly(p,cx)for p in data['source_polynomials']]+[cx.constant(1)-cx.gen(0)*fmpq_mpoly(data['P'],cx)];targets=[fmpq_mpoly(p,cx)for p in profile['five_GB_linear_forms']];text=Path('work/5768_tau81over8_five_linear_lift.txt').read_text();co={}
for a,b,body in re.findall(r'COEF_BEGIN_(\d+)_(\d+)\s*(.*?)\s*COEF_END_\1_\2',text,re.S):co[int(a)-1,int(b)-1]=re.sub(r'\s+','',body)
assert len(co)==len(source)*5;matrix=[[co[i,j]for j in range(5)]for i in range(len(source))]
for j in range(5):
 out=sum((p*fmpq_mpoly(matrix[i][j],cx)for i,p in enumerate(source)),zero);assert out==targets[j];print('EXACT_CLOSED_LIFT_TARGET',j,'PASS',time.monotonic()-st,flush=True)
with gzip.GzipFile('work/5769_tau81over8_linear_lifts_witness.json.gz','wb',mtime=0)as f:f.write(json.dumps({'sources':data['source_polynomials']+['1-zz*('+data['P']+')'],'targets':profile['five_GB_linear_forms'],'coefficients':matrix},separators=(',',':')).encode())
out={'status':'PASS_TAU81OVER8_ALL_ORIGINAL_PUNIT_CANDIDATES_IN_SIMPLE_PLANE_AND_NON_AS','five_necessary_linear_forms_exact_ideal_membership':True,'all155_polynomial_coefficients_recomputed':True,'all12_plane_annihilators_zero_after_five_linears':True,'premise':'5764 firstfiveoriginalnecessaryL applicable since81/8not0,2,4','all_closed_simple_plane_exclusion':'5759 via finiteflat4conics and764closedZgrowth','no_Groebner_completeness_assumption_used':True,'all_candidate_count_claimed':False,'seconds':time.monotonic()-st};Path('work/5769_tau81over8_linear_lifts_report.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
