from pathlib import Path
import json
from flint import fmpq,fmpq_poly
base=Path('work/4057_t_discriminant_original_Pone.py').read_text();cases={'half':('a^2-1/2','1/2'),'two':('a^2-2','2'),'five':('a^2-5','5'),'minus_two':('a^2+2','-2')};norms=json.load(open('work/4045_t_axis_exceptions_u.json'));checks=[]
for label,(minimal,value)in cases.items():
 s=base.replace('(a/2)**','a**').replace('minpoly=a^2-7','minpoly='+minimal).replace('4057_t_discriminant_original_Pone','4093_'+label+'_Pone').replace('EXACT_T_DISCRIMINANT','EXACT_'+label.upper());Path('work/4093_'+label+'_Pone.py').write_text(s);assert all(fmpq_poly([fmpq(c)for c in cs])(fmpq(value))for cs in norms['u_factors'].values());checks.append({'case':label,'u':value,'all16_finite_Koszul_norm_exclusions_are_units':True})
Path('work/4093_rational_fiber_Koszul_norm_checks.json').write_text(json.dumps(checks,indent=2)+'\n');print('PASS_ALL_FOUR_RATIONAL_FIBERS_KOSZUL_NORMS')
