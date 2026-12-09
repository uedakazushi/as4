"""Exact finite denominator/radicand inventory for the lifted point cycle."""
from pathlib import Path
src=Path('work/2393_binary_generic_cycle_filtration.py').read_text();exec(compile(src[:src.index('Q=NativeQuadraticFunctionField')],'work/2393_inventory_setup','exec'))
cycle=json.loads(gzip.decompress(Path('work/2396_generic_cycle_cache.json.gz').read_bytes()))
common=B.polynomial_one
for point in cycle['points']:
 for co in point:
  for side in co:
   for bb in side:
    den=dp(bb['den']);common=common*(den//common.gcd(den))
for co in [rho,ell0,ell1,bq,cq]:
 for bb in comps(co):common=common*(bb.den//common.gcd(bb.den))
def symbol(poly):return sum(s.Rational(int(c.numerator),int(c.denominator))*t**int(m[0])for m,c in poly.to_dict().items())
def factors(poly):
 coefficient,ff=s.factor_list(symbol(poly),t);return{'coefficient':str(coefficient),'factors':[{'polynomial':str(q),'exponent':int(e),'degree':int(s.degree(q,t))}for q,e in ff]}
denfact=factors(common);disc=bq*bq-4*cq;baseNorm=disc.norm().norm().norm();assert baseNorm
num=baseNorm.real*baseNorm.real+baseNorm.imag*baseNorm.imag;den=baseNorm.den**2;gcd=num.gcd(den);num=num//gcd;den=den//gcd
record={'status':'EXACT_POINT_TOWER_INVENTORY_ONLY_NOT_FULL_EXCEPTION_CLASSIFICATION','cycle_coordinate_denominator':denfact,'auxiliary_discriminant_norm_over_QQ_t_numerator':factors(num),'auxiliary_discriminant_norm_over_QQ_t_denominator':factors(den),'limitations':['197colon pivotnorms still need separate inventory.','Macaulay/candidate-cover exceptions also need tracking; this is not the final excluded set.']}
Path('work/2398_binary_point_tower_denominators.json').write_text(json.dumps(record,indent=2)+'\n')
for name in ['cycle_coordinate_denominator','auxiliary_discriminant_norm_over_QQ_t_numerator','auxiliary_discriminant_norm_over_QQ_t_denominator']:print(name,[(f['degree'],f['exponent'])for f in record[name]['factors']],flush=True)
