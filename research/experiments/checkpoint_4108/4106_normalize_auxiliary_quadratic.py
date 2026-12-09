from pathlib import Path
import json,time
from flint import fmpq,fmpq_poly
s=Path('work/4042_t_axis_filtration_norm_inventory.py').read_text().split('polys={')[0].replace('work/4040_t_axis_auxiliary_quadratic.json','work/4100_generic_d_chart_point_quadratic.json');exec(compile(s,'exact_auxiliary_quadratic_content','exec'));st=time.monotonic();bq,cq=dec4(aux['b']),dec4(aux['c']);disc=bq*bq-4*cq;cs=[disc.a.a,disc.a.b,disc.b.a,disc.b.b];den=B.polynomial_one
for c in cs:den*=c.den//den.gcd(c.den)
num=B.polynomial_zero
for c in cs:
 num=num.gcd(c.real*(den//c.den));num=num.gcd(c.imag*(den//c.den))
assert num

def up(q):
 dd=q.to_dict();return fmpq_poly([dd.get((j,),fmpq(0))for j in range(int(q.degrees()[0])+1)])
NN,DD=up(num),up(den);common=NN.gcd(DD);NN//=common;DD//=common;powers={}
for sign,poly in [(1,NN),(-1,DD)]:
 for fac,e in poly.factor()[1]:
  fac/=fac[fac.degree()];key=tuple(str(c)for c in fac.coeffs());powers[key]=powers.get(key,0)+sign*e
SN,SD=fmpq_poly([1]),fmpq_poly([1]);factors=[]
for key,e in powers.items():
 fac=fmpq_poly([fmpq(c)for c in key]);power=e//2
 if power>0:SN*=fac**power
 elif power<0:SD*=fac**(-power)
 factors.append({'degree':int(fac.degree()),'disc_valuation':e,'root_rescale_power':power,'factor':str(fac)})
rep={'status':'EXACT_AUXILIARY_QUADRATIC_SCALAR_SQUARE_PART','scope':'q_old_generator = S(n)*q_new_generator; point coefficients must be transformed and all identities reverified','S_numerator_coefficients':[str(c)for c in SN.coeffs()],'S_denominator_coefficients':[str(c)for c in SD.coeffs()],'factors':factors,'seconds':time.monotonic()-st};Path('work/4106_auxiliary_quadratic_square_part.json').write_text(json.dumps(rep,indent=2)+'\n');print('EXACT_SCALAR_ROOT_RESCALE_DEGREES',SN.degree(),SD.degree(),'FACTORS',factors,flush=True)
