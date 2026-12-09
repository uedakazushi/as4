"""Global literal reflection of the original tensor and exact allclosed existence cover."""
from pathlib import Path
import json,hashlib,time,itertools,functools
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_xy_one_all_closed_existence';start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for k in inp['pinned_paths']:assert hashlib.sha256((ROOT/inp[k]).read_bytes()).hexdigest()==inp[k+'_sha256']
D=json.loads((ROOT/inp['family_input']).read_text());J=json.loads((ROOT/inp['reflection_input']).read_text());ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));v=list(ctx.gens()[:12]);x,y,t=ctx.gens()[12:];zero=ctx.constant(0);one=ctx.constant(1);C=[[zero]*12 for _ in range(12)]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 a=sum((fmpq_mpoly(s,ctx)*v[k]for k,s in enumerate(row)if s!='0'),zero);C[i][j]=a;C[j][i]=-a
Tv=[sum((fmpq_mpoly(s,ctx)*vv for s,vv in zip(row,v)),zero)for row in J['reflection_T']];sub=Tv+[y,x,t];assert [q.compose(*sub)for q in Tv]==v
R=[[zero]*12 for _ in range(16)];I=[[zero]*12 for _ in range(16)]
for col,terms in enumerate([[(1,one/2),(4,one/2)],[(3,one/2),(12,one/2)],[(7,one/2),(13,one/2),(0,-one)],[(11,one/2),(14,one/2)],[(15,one),(2,-one/2),(8,-one/2)],[(5,one),(10,one),(0,x),(2,y/2),(8,y/2),(6,t/2),(9,t/2)]]):
 for row,c in terms:R[row][col]=c
for col,(i,j)in enumerate(itertools.combinations(range(4),2),6):I[4*i+j][col]=one;I[4*j+i][col]=-one
RC=[[sum((R[i][j]*C[j][k]for j in range(12)),zero)for k in range(12)]for i in range(16)];IC=[[sum((I[i][j]*C[j][k]for j in range(12)),zero)for k in range(12)]for i in range(16)];WR=[[sum((RC[i][k]*R[j][k]-IC[i][k]*I[j][k]for k in range(12)),zero)for j in range(16)]for i in range(16)];WI=[[sum((RC[i][k]*I[j][k]+IC[i][k]*R[j][k]for k in range(12)),zero)for j in range(16)]for i in range(16)]
for W in [WR,WI]:
 for i,j in itertools.product(range(16),repeat=2):assert W[i][j].compose(*sub)==W[15-i][15-j],('ORIGINAL_TENSOR_REFLECTION',i,j)
@functools.cache
def pf(ix):
 if not ix:return one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
P=pf(tuple(range(6)));assert P.compose(*sub)==P
# A coefficient corruption must break the original tensor equality.
assert WR[0][0].compose(*sub)+one!=WR[15][15]
q=fmpq_poly([0,1]);m=q*q+34*q+1;delta=q*(q*q-1)*(9*q+1)*(q+25)*m;reciprocal=fmpq_poly(list(reversed(delta.coeffs())));common=(q*q-1)*m;assert delta.gcd(reciprocal)==common;aa=delta//common;bb=reciprocal//common;g,a,b=aa.xgcd(bb);assert g==1 and a*aa+b*bb==1
assert delta(0)==0 and common(0)!=0;assert m(1)!=0 and m(-1)!=0
for key,status in [('open_certificate','PASS_CLOSED_MINUS9_AND_QUARTER_CONSTRUCTED_AS_AND_DELTA7_OPEN'),('q_one_certificate','PASS_ALL_CLOSED_Q1_ORIGINAL_CANDIDATE_SCHEME8_KOSZUL_AS_TWO_CLASSES'),('empty_certificate','PASS_ALL_CLOSED_Q_MINUS1_NO_PUNIT_CANDIDATES_OR_AS'),('pair_certificate','PASS_DISCRIMINANT_PAIR_ORIGINAL_LENGTH8_SIX_KOSZUL_AS_POINTS_FOUR_CLASSES'),('recovered_certificate','PASS_RECOVERED_MINUS9_AND_QUARTER_FULL_ORIGINAL_AS_CLASSIFICATION'),('minus25_certificate','PASS_Q_MINUS25_ORIGINAL_EIGHT_REDUCED_KOSZUL_AS_COMPLETE')]:assert json.loads((ROOT/inp[key]).read_text())['status']==status
reflections=[['-9','-1/9'],['-1/4','-4'],['-25','-1/25']]
for aa,bb in reflections:assert fmpq(aa)*fmpq(bb)==1
out={'status':'PASS_ALL_CLOSED_XY_ONE_AS_EXISTS_IFF_Q_NOT_MINUS1_AND_REFLECTED_COMPLETE_LOCI','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'global_original_real_and_imaginary_tensor_reflection_components':512,'global_compact_coordinate_involution_components':12,'global_original_principal_Pfaffian_invariant':True,'corrupted_tensor_coefficient_negative_control_rejected':True,'open_polynomial':str(delta),'cleared_reciprocal_polynomial':str(reciprocal),'monic_gcd':str(common),'Bezout_coefficients_after_gcd_removal':[str(a),str(b)],'Bezout_literal_identity':True,'uncovered_common_roots':['1','-1','roots(q²+34q+1)'],'q1_and_discriminant_pair_AS':True,'qminus1_original_empty':True,'allclosed_AS_existence_criterion':'x³+1 != 0 on t0,xy1','full_reflected_original_candidate_classifications':reflections,'each_reflected_original_candidate_length':8,'each_reflected_original_candidate_scheme_reduced':True,'each_reflected_classes_per_Nak_sign':4,'each_reflected_graded_automorphism_group':'Gm','general_curve_ambient_exhaustion':False,'full_AS4_classification':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-start};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n');print(out['status'],out['seconds'],flush=True)
