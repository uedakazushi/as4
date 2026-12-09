"""Exact reciprocal Bezout cover and allclosed critical-stratum recognition."""
from pathlib import Path
import json,gzip,hashlib,time
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_discriminant_all_closed_three_linear_necessities';st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for key in inp['pinned_paths']:assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
family=json.loads((ROOT/inp['family_input']).read_text());uniform=json.loads((ROOT/inp['uniform_certificate']).read_text());chart=next(row for row in uniform['charts']if row['chart']=='v_zero');assert chart['uniform_kernel_dimension']==12;pc=fmpq_mpoly_ctx.get(('x','y','t'));x,y,t=pc.gens();zero=pc.constant(0);one=pc.constant(1);qxy=fmpq_mpoly_ctx.get(('x','y'));xx,yy=qxy.gens()
for row,prior in zip(family['global_kernel_numerator'],chart['polynomial_kernel']):
 for a,b in zip(row,prior):assert fmpq_mpoly(a,pc).compose(xx,yy,qxy.constant(0))==fmpq_mpoly(b.replace('**','^'),qxy)
assert family['compact_free_rows']==chart['compact_free_rows'];print('PASS_ALLCLOSED_UNIFORM_FULL_CYCLIC_KERNEL_IDENTIFICATION',time.monotonic()-st,flush=True)
reflect=json.loads((ROOT/inp['reflection_input']).read_text());T=[[fmpq_mpoly(s,pc).compose(x,y,zero)for s in row]for row in reflect['reflection_T']];L=[[fmpq_mpoly(s,pc).compose(x,y,zero)for s in row]for row in family['linear_rows']];M=[[zero,zero,2*one],[-x/3,-one,-2*y/3],[one/2,zero,zero]]
for i in range(12):
 for j in range(12):assert sum((T[i][k].compose(y,x,zero)*T[k][j]for k in range(12)),zero)==(one if i==j else zero)
for i in range(3):
 for j in range(12):assert sum((L[i][k].compose(y,x,zero)*T[k][j]for k in range(12)),zero)==sum((M[i][k]*L[k][j]for k in range(3)),zero)
assert -M[0][2]*M[1][1]*M[2][0]==one
plane=json.loads((ROOT/inp['plane_input']).read_text());assert plane['literal_data']==inp['plane_literal'];literal=json.loads(gzip.decompress((ROOT/inp['plane_literal']).read_bytes()));r=fmpq_poly([0,1]);G=(r**3-1)**2*(2*r**3+1)**3*(r**3+2)**3*(r**3+1)**8;G=G/G.leading_coefficient();records=[];denominators=[]
for rec in literal['records']:
 p=fmpq_mpoly(rec['common_denominator'],qxy);dx,dy=map(int,p.degrees());shift=dx+2*dy;D=fmpq_poly([])
 for (a,b),c in p.to_dict().items():D=D+c*(r**3+2)**int(a)*(2*r**3+1)**int(b)*r**(shift-int(a)-2*int(b))
 assert D;valuation=next(j for j,c in enumerate(D.coeffs())if c);D=D//r**valuation;D=D/D.leading_coefficient();assert D.degree()==219;rev=fmpq_poly(list(reversed(D.coeffs())));g,u,v=D.xgcd(rev);assert g==G and u*D+v*rev==g;denominators.append(D);records.append({'target_key':rec['target_key'],'D_degree':219,'gcd_degree':48,'all_Bezout_QQ_coefficients_zero':True});print('PASS_LITERAL_RECIPROCAL_BEZOUT_COVER',rec['target_key'],time.monotonic()-st,flush=True)
assert denominators[0]==denominators[1]==denominators[2]
critical=[]
for q in [fmpq(1),fmpq(-1),fmpq(-2),fmpq(-1,2)]:critical.append({'q':str(q),'x_cube':str((q+2)**3/q),'y_cube':str((2*q+1)**3/q**2),'xy':str((q+2)*(2*q+1)/q)})
assert critical==inp['expected_critical_geometry'];report={'status':'PASS_ALLCLOSED_DISCRIMINANT_ORIGINAL_PUNIT_THREE_LINEAR_NECESSITIES','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'full_closed_kernel_dimension':12,'original_reflection_squared_verified':True,'original_three_linear_reflection_covariance_all36_entries':True,'linear_reflection_matrix_determinant':1,'reciprocal_Bezout_identities':records,'critical_geometry':critical,'all_four_critical_AS_strata_empty_by_pinned_prior_proofs':True,'allclosed_extra_six_linear_necessity_asserted':False,'allclosed_discriminant_AS_classification_complete':False,'full_AS4_classification':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-st};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
