from pathlib import Path
import json,time
from flint import fmpq,fmpq_poly
st=time.monotonic();data=json.load(open('work/4495_discriminant_restricted_necessity.json'));r=fmpq_poly([0,1]);G=(r**3-1)**2*(2*r**3+1)**3*(r**3+2)**3*(r**3+1)**8;G=G/G.leading_coefficient();records=[]
for rec in data['records']:
 D=fmpq_poly(list(map(fmpq,rec['denominator_numerator_coefficients'])));rev=fmpq_poly(list(reversed(D.coeffs())));g,u,v=D.xgcd(rev);assert g==G and u*D+v*rev==g
 records.append({'target_key':rec['target_key'],'D_degree':D.degree(),'gcd_degree':g.degree(),'Bezout_u_degree':u.degree(),'Bezout_v_degree':v.degree(),'all_QQ_coefficients_zero':True});print('PASS_EXACT_RECIPROCAL_COVER',rec['target_key'],g.degree(),time.monotonic()-st,flush=True)
critical=[]
for q in map(fmpq,[1,-1,-2]):
 critical.append({'q':str(q),'x_cubed':str((q+2)**3/q),'y_cubed':str((2*q+1)**3/q**2),'xy':str((q+2)*(2*q+1)/q)})
q=fmpq(-1,2);critical.append({'q':str(q),'x_cubed':str((q+2)**3/q),'y_cubed':str((2*q+1)**3/q**2),'xy':str((q+2)*(2*q+1)/q)})
report={'status':'PASS_ALLCLOSED_DISCRIMINANT_THREE_LINEAR_RECIPROCAL_COVER_WITH_KNOWN_CRITICAL_STRATA','records':records,'gcd_factorization':'(r³−1)²(2r³+1)³(r³+2)³(r³+1)^8 up to QQ unit','critical_strata':critical,'requires_prior_axis_and_qpmone_proofs':True,'seconds':time.monotonic()-st};Path('work/4538_allclosed_discriminant_threeL_cover.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],time.monotonic()-st)
