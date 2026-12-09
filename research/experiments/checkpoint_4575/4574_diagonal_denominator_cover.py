from pathlib import Path
import json,gzip,time
from flint import fmpq,fmpq_poly
st=time.monotonic();old=json.load(open('certificates/scalar_quarter_two_point_balanced_nondeg_form_I_diagonal_t_zero_generic_complete_certificate.json'));new=json.loads(gzip.decompress(Path('work/4565_diagonal_new_literal.json.gz').read_bytes()));n=fmpq_poly([0,1]);critical=n*(n-1)*(n+1)*(n-3);recs=[]
for a,b in zip(old['restricted_old_literal_denominators'],new['records']):
 assert a['target_key']==b['target_key'];D=fmpq_poly([fmpq(c)for c in a['coefficients']]);E=fmpq_poly([fmpq(c)for c in b['common_denominator']]);g,u,v=D.xgcd(E);assert u*D+v*E==g;remaining=g
 while remaining.degree()>0:
  h=remaining.gcd(critical);assert h.degree()>0;remaining=remaining//h
 recs.append({'target_key':a['target_key'],'old_degree':int(D.degree()),'new_degree':int(E.degree()),'gcd_degree':int(g.degree()),'gcd_coefficients':[str(c)for c in g.coeffs()],'Bezout_all_QQ_coefficients_verified':True,'gcd_supported_on':[0,1,-1,3]});print(recs[-1],flush=True)
r={'status':'PASS_EXACT_OLD_NEW_DENOMINATOR_BEZOUT_COVER_OUTSIDE_FOUR_FIXED_VALUES','records':recs,'seconds':time.monotonic()-st};Path('work/4574_diagonal_denominator_cover.json').write_text(json.dumps(r,indent=2)+'\n')
