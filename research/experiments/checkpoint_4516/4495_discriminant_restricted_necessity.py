from pathlib import Path
import sys,json,gzip,time,sympy as S
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,'code');from scalar_quarter_fixed_projection_kernel import Y
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
st=time.monotonic();parent=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_t_zero_plane_generic_complete.json'));lit=json.loads(gzip.decompress(Path(parent['literal_data']).read_bytes()));pc=fmpq_mpoly_ctx.get(('x','y'));r=fmpq_poly([0,1]);X=r**3+2;YY=2*r**3+1;records=[]
for rec in lit['records']:
 p=fmpq_mpoly(rec['common_denominator'],pc);dx,dy=map(int,p.degrees());shift=dx+2*dy;out=fmpq_poly([])
 for (a,b),c in p.to_dict().items():out+=c*X**int(a)*YY**int(b)*r**(shift-int(a)-2*int(b))
 assert out,'RESTRICTED_DENOMINATOR_IDENTICALLY_ZERO'
 v=next(j for j,c in enumerate(out.coeffs())if c);out=out//r**v;out=out/out.leading_coefficient();rev=fmpq_poly(list(reversed(out.coeffs())));g=out.gcd(rev);print('PASS_NONZERO_RESTRICTED_DEN',rec['target_key'],out.degree(),'reciprocalGCD',g.degree(),flush=True);records.append({'target_key':rec['target_key'],'denominator_numerator_coefficients':[str(c)for c in out.coeffs()],'degree':out.degree(),'clearing_power':shift,'removed_r_valuation':v,'reciprocal_gcd_coefficients':[str(c)for c in g.coeffs()]})
a,b,c,d=Y;fr=reconstruct_unit_kernel([a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*b+c*c+5*a*a+S.Rational(17,4)*a*c],(),());assert fr['uniform_constraint_rank']==54
report={'status':'PASS_NONZERO_DISCRIMINANT_NECESSITY_DENOMINATORS_AND_CLOSED_R2_CYCLIC_RANK54','records':records,'r2_point':['5','17/4','0'],'closed_cyclic_constraint_rank':54,'generic_full_kernel_dimension':12,'absence_asserted':False,'seconds':time.monotonic()-st};Path('work/4495_discriminant_restricted_necessity.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
