from pathlib import Path
import sys,json,time
import sympy as S
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
st=time.monotonic();zs=S.Symbol('z');B=GaussianMultivariateFunctionField(zs);K=IteratedQuadraticAlgebra(B,2);r=K.generator;z=K(B(zs));delta=3-2*r;alpha=3+2*r;C=(835-592*r)/2116;kappa=(40*r-57)/7;b=(3819-2700*r)/2116;a=(1273-900*r)/2116;u=(z*z-C*kappa)/(z*z-C)
def at(t):return(t-C*kappa)/(t-C)
assert at(b)==delta and at(a)==delta**2 and at(-a)==-delta
assert all(full_norm(s-t)for j,s in enumerate([C,C*kappa,b,a,-a])for t in[C,C*kappa,b,a,-a][:j])
# Projection product s=xy on the normalization, without adjoining h.
xy=alpha*(1+alpha)*u+9+delta*(1+delta)/u
assert not(alpha*(1+alpha)*delta+9+delta*(1+delta)/delta-17)
assert alpha*(1+alpha)*(-delta)+9+delta*(1+delta)/(-delta)==1
assert alpha*(1+alpha)*delta**2+9+delta*(1+delta)/delta**2==17
report={'status':'PASS_EXACT_OTHER_S_PRIMITIVE_DIVISOR_PARAMETER_AND_NON_AS_LOCUS_IDENTIFICATION','P_zero_factors':{'z2_equals_C':'u=infinity, projection infinity','z2_equals_C_times_kappa':'u=0, projection infinity','z2_equals_b':'u=delta, xy=17, no target AS','z2_equals_minus_a':'u=-delta, xy=1, original selected principal P zero'},'extra_V4_zero_factor':'z²=a -> u=delta², xy=17, all target AS excluded by696','AS_points_therefore_have_original_V4_nonzero':True,'no_all_closed_other_s_AS_sufficiency_claim':True,'seconds':time.monotonic()-st};Path('work/4965_other_s_divisor_parameter_geometry_verified.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
